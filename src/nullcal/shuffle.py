"""Composition-preserving shuffles used to build per-variant null backgrounds.

`klet_shuffle(s, k, rng)` is the Euler / Altschul-Erickson (1985) algorithm
generalised to any k: it returns a uniformly random sequence with *exactly* the
same k-let counts as the input, and the same first and last (k-1) letters.

Why exactness matters. If a model's score decomposes as

    S(x) = f(k-let counts of x) + g(x)

then every shuffle carries the same f, so subtracting the mean score over
shuffles cancels f exactly -- not approximately and not only in expectation. A
Markov-chain or resampling shuffle preserves k-let counts only on average and
leaves a residue of f behind.

How it works. Write the sequence as a walk on a graph whose vertices are
(k-1)-mers and whose edges are the k-lets: for k=2 the vertices are the single
letters and ACGT gives the edges A->C, C->G, G->T. Any Eulerian path through
that multigraph spells a sequence with identical k-let counts. The algorithm
samples one uniformly: pick, for every vertex but the last, the outgoing edge to
be used last from it, so that those edges form a tree directed toward the final
vertex (Wilson's random-walk construction); permute each vertex's remaining
edges; then walk, always taking the next unused edge.

The k levels nest. The (k-1)-let counts of a sequence are determined by its
k-let counts together with its final (k-1)-mer, so a k-let-preserving shuffle
also preserves every lower level:

    {trinucleotide-preserving} subset of {dinucleotide-preserving} subset of
    {mononucleotide-preserving}

`decompose.py` uses exactly that nesting to split a score into the part
explained by each level.

`matched_background` builds a null background for a variant at position i: a
window around i is held fixed and the flanks are shuffled, so the k-lets that
span the junctions are preserved too. All levels use the same window, which is
what makes their deltas comparable.

References:
  Altschul SF, Erickson BW. Mol Biol Evol 2(6):526-538 (1985).
  Jiang M, Anderson J, Gillespie J, Mayne M. uShuffle. BMC Bioinformatics 9:192 (2008).
"""
from __future__ import annotations

from collections import Counter

import numpy as np

# Half-width of the window held fixed around a variant. It must be at least
# KMAX-1 so that every k-let touching the variant is inside the fixed window for
# every level used, which is what lets the levels be compared.
KMAX = 3
FIXED_HALF_WIDTH = KMAX - 1

KIND_K = {"mono": 1, "di": 2, "tri": 3}

# The order backgrounds are laid out in along the background axis of D. It must
# match decompose.level_slices().
LEVELS_ORDER = ("mono", "di", "tri")


def klet_counts(s: str, k: int) -> Counter:
    """Counts of every length-k substring, overlapping."""
    if k < 1:
        raise ValueError("k must be at least 1")
    if len(s) < k:
        return Counter()
    return Counter(s[i:i + k] for i in range(len(s) - k + 1))


def dinuc_counts(s: str) -> Counter:
    return klet_counts(s, 2)


def mono_shuffle(s: str, rng: np.random.Generator) -> str:
    a = np.array(list(s))
    rng.shuffle(a)
    return "".join(a)


def klet_shuffle(s: str, k: int, rng: np.random.Generator) -> str:
    """Uniformly random rearrangement of `s` with identical k-let counts.

    The first and last (k-1) letters are fixed, because an Eulerian path is
    forced to start at the first (k-1)-mer and end at the last one.
    """
    if k < 1:
        raise ValueError("k must be at least 1")
    if k == 1:
        return mono_shuffle(s, rng)
    n = len(s)
    if n <= k:
        return s

    # vertices are (k-1)-mers; edge i joins s[i:i+k-1] -> s[i+1:i+k]
    edges: dict[str, list[str]] = {}
    for i in range(n - k + 1):
        edges.setdefault(s[i:i + k - 1], []).append(s[i + 1:i + k])
    first, last = s[:k - 1], s[n - k + 1:]

    # random spanning arborescence directed towards `last` (Wilson-style walk)
    in_tree = {last: True}
    last_edge: dict[str, str] = {}
    for u in list(edges):
        cur = u
        path_next: dict[str, str] = {}
        while not in_tree.get(cur, False):
            nxt = edges[cur][rng.integers(len(edges[cur]))]
            path_next[cur] = nxt
            cur = nxt
        cur = u
        while not in_tree.get(cur, False):
            last_edge[cur] = path_next[cur]
            in_tree[cur] = True
            cur = path_next[cur]

    # permute each vertex's remaining edges, then append its chosen last edge
    order: dict[str, list[str]] = {}
    for u, vs in edges.items():
        vs = list(vs)
        if u in last_edge:
            vs.remove(last_edge[u])
            rng.shuffle(vs)
            vs.append(last_edge[u])
        else:
            rng.shuffle(vs)
        order[u] = vs

    ptr = {u: 0 for u in order}
    out = [first]
    cur = first
    for _ in range(n - k + 1):
        nxt = order[cur][ptr[cur]]
        ptr[cur] += 1
        out.append(nxt[-1])
        cur = nxt
    return "".join(out)


def dinuc_shuffle(s: str, rng: np.random.Generator) -> str:
    """Back-compatible name for the k=2 case."""
    return klet_shuffle(s, 2, rng)


def matched_background(seq: str, i: int, rng: np.random.Generator, kind: str = "di",
                       half_width: int | None = None) -> str:
    """Null background for position i, with the window around i held fixed.

    `kind` selects the level that is preserved: "mono", "di" or "tri". The fixed
    window is the same at every level (half-width FIXED_HALF_WIDTH), so the
    deltas computed against the three levels are directly comparable and the
    decomposition in decompose.py is exact.

    At the di and tri levels the two flanks are shuffled separately, so each one
    keeps its own first and last (k-1) letters and the k-lets spanning the
    junctions with the fixed window are preserved. At the mono level the flanks
    are shuffled jointly, which preserves the base composition and nothing else.

    `half_width` overrides FIXED_HALF_WIDTH. A model whose tokeniser groups
    several bases into one token needs the whole token containing i to survive
    the shuffle, or the candidate tokens compared at i would differ from the
    reference by more than the variant. Such a model asks for a wider window
    through `scorer.required_half_width`. The window must be the same across
    the three levels within a run, or the decomposition stops being exact; it
    does not have to be the same across models, but it must be reported.
    """
    if kind not in KIND_K:
        raise ValueError(f"kind must be one of {sorted(KIND_K)}")
    k = KIND_K[kind]
    w = FIXED_HALF_WIDTH if half_width is None else int(half_width)
    if w < FIXED_HALF_WIDTH:
        raise ValueError(
            f"half_width must be at least {FIXED_HALF_WIDTH} so that every k-let "
            f"touching the variant stays inside the fixed window; got {w}")
    lo, hi = max(i - w, 0), min(i + w + 1, len(seq))
    left, mid, right = seq[:lo], seq[lo:hi], seq[hi:]
    if k == 1:
        flank = mono_shuffle(left + right, rng)
        return flank[:len(left)] + mid + flank[len(left):]
    return klet_shuffle(left, k, rng) + mid + klet_shuffle(right, k, rng)
