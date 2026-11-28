#!/usr/bin/env python3
"""
k-let preserving sequence shuffling (Euler / Altschul-Erickson algorithm).

This is the mathematical core of NullCal-gLM. `shuffle(seq, k)` returns a uniformly
random rearrangement of `seq` whose k-let counts are EXACTLY those of `seq`:

    k = 1  mononucleotide counts preserved (an ordinary permutation)
    k = 2  dinucleotide counts preserved   (the one the method uses)
    k = 3  trinucleotide counts preserved  (a stricter ablation)

Why exactness matters. If the model's score decomposes as

    S(x) = f(k-let counts of x) + g(x)

then every shuffle has the same f, so subtracting the mean score over shuffles cancels
f exactly -- not approximately, and not only in expectation. A Markov-chain or
resampling shuffle preserves k-let counts only on average and would leave a residue
of f behind, which is why the Euler algorithm is used here.

How it works (k = 2 case). Write the sequence as a walk on a graph whose vertices are
the single letters A, C, G, T and whose edges are the dinucleotides: ACGT gives edges
A->C, C->G, G->T. Any Eulerian path through that multigraph spells a sequence with
identical dinucleotide counts. The algorithm samples such a path uniformly:

  1. Keep the first and last letters fixed (they are forced: the walk starts and ends
     at those vertices).
  2. For every vertex except the final one, pick one outgoing edge uniformly at random
     to be used LAST from that vertex. Accept the choice only if those chosen edges
     form a tree directed toward the final vertex (an arborescence); otherwise redraw.
     This is the condition that guarantees the walk never strands itself.
  3. Permute each vertex's remaining outgoing edges uniformly, then append its chosen
     last edge.
  4. Walk from the first vertex, always taking the next unused edge.

For k > 2 the same procedure runs on a graph whose vertices are (k-1)-mers.

References:
  Altschul SF, Erickson BW. Mol Biol Evol 2(6):526-538 (1985).
  Jiang M, Anderson J, Gillespie J, Mayne M. uShuffle. BMC Bioinformatics 9:192 (2008).

Run `python scripts/shuffle.py` to execute the self-tests.
"""
from __future__ import annotations

import random
from collections import Counter, defaultdict
from typing import Iterable, List, Optional


class ShuffleError(ValueError):
    pass


def klet_counts(seq: str, k: int) -> Counter:
    """Counts of every length-k substring (overlapping)."""
    if k < 1:
        raise ShuffleError("k must be at least 1")
    if len(seq) < k:
        return Counter()
    return Counter(seq[i:i + k] for i in range(len(seq) - k + 1))


def _forms_arborescence(last_edge: dict, root: str) -> bool:
    """True if following last_edge from every vertex reaches `root` without cycling."""
    for v in last_edge:
        seen = {v}
        cur = v
        while cur != root:
            nxt = last_edge.get(cur)
            if nxt is None or nxt in seen:
                return False
            seen.add(nxt)
            cur = nxt
    return True


def shuffle(seq: str, k: int = 2, rng: Optional[random.Random] = None,
            max_tries: int = 1000) -> str:
    """Return a uniformly random rearrangement of `seq` with identical k-let counts.

    The first and last characters are always preserved; for k >= 2 that is forced by
    the Eulerian-path construction, not an extra constraint imposed here.
    """
    rng = rng or random
    n = len(seq)
    if k < 1:
        raise ShuffleError("k must be at least 1")
    if k == 1:
        letters = list(seq)
        rng.shuffle(letters)
        return "".join(letters)
    if n <= k:
        return seq

    # vertices are (k-1)-mers; edge i joins seq[i:i+k-1] -> seq[i+1:i+k]
    m = k - 1
    verts = [seq[i:i + m] for i in range(n - m + 1)]
    out: dict = defaultdict(list)
    for i in range(len(verts) - 1):
        out[verts[i]].append(verts[i + 1])

    first, last = verts[0], verts[-1]
    if len(out) == 1 or all(len(v) <= 1 for v in out.values()):
        return seq  # nothing can be rearranged

    for _ in range(max_tries):
        # step 2: choose a last edge per vertex (the final vertex is exempt)
        last_edge = {}
        for v, dests in out.items():
            if v == last:
                continue
            last_edge[v] = rng.choice(dests)
        if not _forms_arborescence(last_edge, last):
            continue

        # step 3: permute the rest, then append the chosen last edge
        order: dict = {}
        for v, dests in out.items():
            rest = list(dests)
            if v in last_edge:
                rest.remove(last_edge[v])
            rng.shuffle(rest)
            if v in last_edge:
                rest.append(last_edge[v])
            order[v] = rest

        # step 4: walk
        idx = defaultdict(int)
        walk = [first]
        cur = first
        for _ in range(len(verts) - 1):
            dests = order.get(cur)
            if dests is None or idx[cur] >= len(dests):
                break
            nxt = dests[idx[cur]]
            idx[cur] += 1
            walk.append(nxt)
            cur = nxt
        if len(walk) != len(verts):
            continue  # stranded; redraw (should be rare)

        result = walk[0] + "".join(v[-1] for v in walk[1:])
        if len(result) != n:
            continue
        return result

    raise ShuffleError(
        f"could not build an Eulerian path in {max_tries} tries (len={n}, k={k})")


def shuffle_many(seq: str, n_shuffles: int, k: int = 2,
                 rng: Optional[random.Random] = None,
                 distinct: bool = False) -> List[str]:
    """`n_shuffles` shuffles of `seq`.

    distinct=False (default) draws independently, so repeats are possible and the
    sample stays uniform -- this is what the null average wants. distinct=True
    removes duplicates, which biases the sample; use it only for inspection.
    """
    rng = rng or random
    outs = [shuffle(seq, k=k, rng=rng) for _ in range(n_shuffles)]
    if distinct:
        seen, uniq = set(), []
        for s in outs:
            if s not in seen:
                seen.add(s)
                uniq.append(s)
        return uniq
    return outs


def check_preserved(original: str, shuffled: str, k: int) -> bool:
    """Exact check that the shuffle preserved what it promised."""
    return (len(original) == len(shuffled)
            and klet_counts(original, k) == klet_counts(shuffled, k)
            and Counter(original) == Counter(shuffled))


# --------------------------------------------------------------------------- tests
def _test_counts_preserved():
    rng = random.Random(0)
    for k in (1, 2, 3):
        for n in (20, 60, 200, 500):
            seq = "".join(rng.choice("ACGT") for _ in range(n))
            for _ in range(40):
                s = shuffle(seq, k=k, rng=rng)
                assert check_preserved(seq, s, k), (k, n)
                if k >= 2:
                    # k-let preservation implies every shorter k-let too
                    for j in range(1, k):
                        assert klet_counts(seq, j) == klet_counts(s, j), (k, j)
    print("counts preserved (k = 1, 2, 3): ok")


def _test_endpoints_fixed():
    rng = random.Random(1)
    for k in (2, 3):
        for _ in range(200):
            seq = "".join(rng.choice("ACGT") for _ in range(100))
            s = shuffle(seq, k=k, rng=rng)
            assert s[:k - 1] == seq[:k - 1] and s[-(k - 1):] == seq[-(k - 1):]
    print("first and last letters fixed for k >= 2: ok")


def _test_uniformity():
    """Enumerate every valid rearrangement of a short sequence and compare frequencies.

    With a chi-square style spread check: a biased sampler (for example one that forgets
    the arborescence condition) shows up as a missing or heavily over-sampled path.
    """
    from itertools import permutations
    seq = "ACAGATACG"   # chosen because it admits 12 distinct valid rearrangements
    k = 2
    target = klet_counts(seq, k)
    valid = {"".join(p) for p in permutations(seq)
             if klet_counts("".join(p), k) == target}
    rng = random.Random(2)
    draws = 20000
    seen = Counter(shuffle(seq, k=k, rng=rng) for _ in range(draws))
    assert set(seen) <= valid, "sampler produced an invalid sequence"
    assert set(seen) == valid, f"sampler never produced {len(valid) - len(seen)} valid paths"
    expected = draws / len(valid)
    chi2 = sum((c - expected) ** 2 / expected for c in seen.values())
    df = len(valid) - 1
    # a correct uniform sampler keeps chi2 near df; allow a wide band for one seed
    assert chi2 < df + 6 * (2 * df) ** 0.5, f"chi2={chi2:.1f} df={df}: not uniform"
    print(f"uniform over all {len(valid)} valid paths (chi2={chi2:.1f}, df={df}): ok")


def _test_edge_cases():
    rng = random.Random(3)
    assert shuffle("", k=2) == ""
    assert shuffle("A", k=2) == "A"
    assert shuffle("AT", k=2) == "AT"
    assert shuffle("AAAAAA", k=2, rng=rng) == "AAAAAA"   # only one Eulerian path
    assert check_preserved("ATATATAT", shuffle("ATATATAT", k=2, rng=rng), 2)
    long_seq = "".join(rng.choice("ACGT") for _ in range(5000))
    assert check_preserved(long_seq, shuffle(long_seq, k=2, rng=rng), 2)
    print("edge cases (empty, single, homopolymer, 5 kb): ok")


def _test_actually_shuffles():
    """A correct shuffle should usually differ from the original."""
    rng = random.Random(4)
    seq = "".join(rng.choice("ACGT") for _ in range(200))
    outs = shuffle_many(seq, 100, k=2, rng=rng)
    same = sum(s == seq for s in outs)
    assert same <= 1, f"{same}/100 shuffles returned the original"
    assert len(set(outs)) > 90, "shuffles are not varied"
    print("shuffles differ from the original and from each other: ok")


def _test_determinism():
    seq = "".join(random.Random(5).choice("ACGT") for _ in range(300))
    a = shuffle_many(seq, 20, k=2, rng=random.Random(2026))
    b = shuffle_many(seq, 20, k=2, rng=random.Random(2026))
    assert a == b, "same seed gave different shuffles"
    print("same seed reproduces the same shuffles: ok")


if __name__ == "__main__":
    _test_counts_preserved()
    _test_endpoints_fixed()
    _test_uniformity()
    _test_edge_cases()
    _test_actually_shuffles()
    _test_determinism()
    print("\nall self-tests passed")
