"""NullCal: per-variant, composition-matched null calibration of zero-shot gLM
variant scores, with strand symmetrisation, a nested k-level decomposition and
null-separation abstention.

For an element of length L and each position i we build backgrounds

  b_0            the reference sequence
  b_1..K         mononucleotide-preserving shuffles, window around i fixed
  b_K+1..2K      dinucleotide-preserving shuffles, same window fixed
  b_2K+1..3K     trinucleotide-preserving shuffles, same window fixed

and compute, on both strands, Delta(b, a) = score(b with alt a at i) - score(b).
The result tensor D has shape [L, 1+3K, 2 strands, 3 alts]; alts are the three
non-reference bases in A,C,G,T order.

The three levels use the same fixed window and nest (see shuffle.py), so their
means can be differenced to attribute the score to a level -- that is
Proposal 4, implemented in decompose.py.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from .data import revcomp
from .decompose import PART_COLUMNS, check_sums, decompose, level_stats
from .shuffle import LEVELS_ORDER, matched_background

BASES = "ACGT"
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}


def alts_of(ref: str) -> list[str]:
    return [b for b in BASES if b != ref]


def backgrounds(seq: str, i: int, K: int, rng: np.random.Generator,
                half_width: int | None = None) -> list[str]:
    """Reference first, then K shuffles at each level in LEVELS_ORDER."""
    out = [seq]
    for kind in LEVELS_ORDER:
        out += [matched_background(seq, i, rng, kind, half_width) for _ in range(K)]
    return out


def element_deltas(scorer, seq: str, K: int, seed: int = 0, positions=None,
                   half_width: int | None = None) -> np.ndarray:
    """`half_width` defaults to the scorer's own requirement, so a k-mer
    tokenised model automatically gets a window wide enough to keep the token
    containing the variant intact."""
    rng = np.random.default_rng(seed)
    L = len(seq)
    if half_width is None:
        half_width = getattr(scorer, "required_half_width", None)
    positions = range(L) if positions is None else positions
    D = np.full((L, 1 + 3 * K, 2, 3), np.nan, np.float32)
    for i in positions:
        bgs = backgrounds(seq, i, K, rng, half_width)
        ref = seq[i]
        alts = alts_of(ref)
        if scorer.kind == "causal":
            batch = []
            for b in bgs:
                variants = [b] + [b[:i] + a + b[i + 1:] for a in alts]
                batch += variants + [revcomp(v) for v in variants]
            lp = scorer.seq_logprob(batch).reshape(len(bgs), 2, 4)  # [bg, strand, ref+3alts]
            D[i] = lp[:, :, 1:] - lp[:, :, :1]
        else:
            fwd = scorer.masked_logprobs(bgs, [i] * len(bgs))                     # [bg, 4]
            rc = scorer.masked_logprobs([revcomp(b) for b in bgs], [L - 1 - i] * len(bgs))
            r, rr = BASES.index(ref), BASES.index(COMP[ref])
            for k, a in enumerate(alts):
                D[i, :, 0, k] = fwd[:, BASES.index(a)] - fwd[:, r]
                D[i, :, 1, k] = rc[:, BASES.index(COMP[a])] - rc[:, rr]
    return D


def variant_scores(snv: pd.DataFrame, D: np.ndarray, K: int, seed: int = 0) -> pd.DataFrame:
    """Turn one element's D tensor into the pre-registered score columns."""
    rng = np.random.default_rng(seed)
    g = snv.copy()
    ai = np.array([alts_of(r).index(a) for r, a in zip(g.Ref, g.Alt)])
    ii = g.i.to_numpy()
    sym = D.mean(axis=2)                           # strand-averaged [L, bg, 3]
    stats = level_stats(sym, K)
    (m_mo, s_mo), (m_di, s_di), (m_tr, s_tr) = stats["mono"], stats["di"], stats["tri"]

    g["raw"] = D[ii, 0, 0, ai]
    g["raw_rc"] = D[ii, 0, 1, ai]
    g["strand"] = sym[ii, 0, ai]

    # the pre-registered primary correction stays the dinucleotide level
    g["nullcal_diff"] = g.strand - m_di[ii, ai]
    g["nullcal"] = g.nullcal_diff / s_di[ii, ai]
    g["mono_null"] = (g.strand - m_mo[ii, ai]) / s_mo[ii, ai]
    g["tri_null"] = (g.strand - m_tr[ii, ai]) / s_tr[ii, ai]

    # random-shift control: matched to same element & same (Ref -> Alt) class
    # (preserving element GC and gc_change), but evaluated at another site j != i
    # so local [i-w, i+w] context and junction dinucleotides do not match.
    seq_ref = {int(i): r for i, r in zip(g.i, g.Ref)}
    by_base = {b: [i for i, r in seq_ref.items() if r == b] for b in BASES}
    jj = np.array([rng.choice([j for j in by_base[r] if j != i] or [i]) for i, r in zip(ii, g.Ref)])
    g["random_shift"] = (g.strand - m_di[jj, ai]) / s_di[jj, ai]

    g["null_mean"] = m_di[ii, ai]
    g["null_sd"] = s_di[ii, ai]
    g["null_sd_tri"] = s_tr[ii, ai]

    # Proposal 4: split the observed delta across the nested levels
    parts = decompose(g.strand.to_numpy(), m_mo[ii, ai], m_di[ii, ai], m_tr[ii, ai])
    check_sums(g.strand.to_numpy(), parts)
    for c in PART_COLUMNS:
        g[c] = parts[c]
    return g


def window_variant_score(scorer, seq: str, pos: int, alt: str, K: int,
                         seed: int = 0, half_width: int | None = None) -> dict[str, float]:
    """Score a single SNP centered at `pos` in a sequence window using NullCal."""
    ref = seq[pos]
    D = element_deltas(scorer, seq, K, seed=seed, positions=[pos], half_width=half_width)
    D_pos = D[pos: pos + 1]
    sym = D_pos.mean(axis=2)
    stats = level_stats(sym, K)
    (m_mo, s_mo), (m_di, s_di), (m_tr, s_tr) = stats["mono"], stats["di"], stats["tri"]
    ai = alts_of(ref).index(alt)

    raw = float(D_pos[0, 0, 0, ai])
    raw_rc = float(D_pos[0, 0, 1, ai])
    strand = float(sym[0, 0, ai])
    nullcal_diff = strand - float(m_di[0, ai])
    nullcal = nullcal_diff / float(s_di[0, ai])
    mono_null = (strand - float(m_mo[0, ai])) / float(s_mo[0, ai])
    tri_null = (strand - float(m_tr[0, ai])) / float(s_tr[0, ai])

    parts = decompose(
        np.array([strand]),
        np.array([m_mo[0, ai]]),
        np.array([m_di[0, ai]]),
        np.array([m_tr[0, ai]]),
    )
    check_sums(np.array([strand]), parts)
    out = {
        "raw": raw,
        "raw_rc": raw_rc,
        "strand": strand,
        "nullcal_diff": nullcal_diff,
        "nullcal": nullcal,
        "mono_null": mono_null,
        "tri_null": tri_null,
        "null_mean": float(m_di[0, ai]),
        "null_sd": float(s_di[0, ai]),
        "null_sd_tri": float(s_tr[0, ai]),
    }
    for c in PART_COLUMNS:
        out[c] = float(parts[c][0])
    return out
