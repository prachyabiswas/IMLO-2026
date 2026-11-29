"""Composition-only variant scores (no language model).

These say how far one can get by knowing nothing but nucleotide composition.
If a gLM's zero-shot score behaves like these, it is acting as a composition
counter rather than reading regulatory grammar.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

IDX = {c: k for k, c in enumerate("ACGT")}


def _markov_tables(seq: str, order: int, pseudo: float = 1.0) -> dict[str, np.ndarray]:
    counts: dict[str, np.ndarray] = {}
    for k in range(order, len(seq)):
        ctx = seq[k - order:k]
        counts.setdefault(ctx, np.full(4, pseudo))[IDX[seq[k]]] += 1
    return {c: np.log(v / v.sum()) for c, v in counts.items()}


def _local_ll(s: str, lo: int, hi: int, order: int, tab: dict, default: float) -> float:
    tot = 0.0
    for k in range(max(lo, order), min(hi, len(s))):
        row = tab.get(s[k - order:k])
        tot += row[IDX[s[k]]] if row is not None else default
    return tot


def markov_delta(seq: str, i: int, alt: str, order: int) -> float:
    """log p(alt seq) - log p(ref seq) under an order-k Markov chain fitted on
    the element itself with a +-10 bp window around i held out."""
    held = seq[:max(i - 10, 0)] + "N" * (min(i + 11, len(seq)) - max(i - 10, 0)) + seq[i + 11:]
    tab = _markov_tables(held.replace("N", ""), order) if order > 0 else None
    if order == 0:
        bg = held.replace("N", "")
        f = np.array([bg.count(c) + 1.0 for c in "ACGT"]); f = np.log(f / f.sum())
        return float(f[IDX[alt]] - f[IDX[seq[i]]])
    alt_s = seq[:i] + alt + seq[i + 1:]
    lo, hi = i, i + order + 1
    default = np.log(0.25)
    return _local_ll(alt_s, lo, hi, order, tab, default) - _local_ll(seq, lo, hi, order, tab, default)


def cpg_change(seq: str, i: int, alt: str) -> int:
    """+1 if the substitution creates a CpG, -1 if it destroys one, 0 otherwise."""
    def n_cpg(s):
        return sum(s[k:k + 2] == "CG" for k in range(max(i - 1, 0), min(i + 1, len(s) - 1)))
    alt_s = seq[:i] + alt + seq[i + 1:]
    return n_cpg(alt_s) - n_cpg(seq)


def composition_scores(snv: pd.DataFrame, seqs: dict[str, str]) -> pd.DataFrame:
    out = snv.copy()
    out["comp_gc"] = out.gc_change.abs().astype(float)
    out["comp_cpg"] = [abs(cpg_change(seqs[e], i, a)) for e, i, a in zip(out.Element, out.i, out.Alt)]
    for k in (0, 1, 2):
        out[f"comp_markov{k}"] = [markov_delta(seqs[e], i, a, k) for e, i, a in zip(out.Element, out.i, out.Alt)]
    return out
