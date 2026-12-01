"""Window sensitivity sweep (`w`): how fixed-window width affects `part_order`.

In NullCal, `matched_background(seq, i, rng, kind, half_width=w)` holds `[i-w, i+w]`
fixed around the variant. As `w` widens past a model's effective context radius,
more local motif structure stays intact inside the shuffles, pulling `m3` toward
`Delta` and shrinking `part_order = Delta - m3`.
"""
from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

from .evaluate import decomposition_shares, per_element
from .nullcal import element_deltas, variant_scores


class LocalContextMockScorer:
    """CPU mock scorer sensitive to exact sequence motifs within +/-`radius` bp.

    Scores: -gc_weight * GC(seq) + context_weight * sum(known local 4-mers
    centered within a sliding window, weighted by motif presence). Because it
    reads order up to `radius` bases away, sweeping `half_width` w from 2 up
    past `radius` demonstrates `part_order` collapsing toward zero.
    """

    kind = "causal"

    def __init__(self, radius: int = 6, gc_weight: float = 0.2, context_weight: float = 2.0):
        self.radius = radius
        self.gc_weight = gc_weight
        self.context_weight = context_weight
        # Non-trinucleotide 5-mer / 6-mer patterns so part_order > 0 at w=2
        self.patterns = ("TATAA", "CCAAT", "GGGCG", "CACGT", "AGATA", "CTGAC")

    def seq_logprob(self, seqs: list[str]) -> np.ndarray:
        out = np.empty(len(seqs), dtype=float)
        for idx, s in enumerate(seqs):
            gc = s.count("G") + s.count("C")
            # Long-range / local spacing pairs separated by `radius` bp
            hits = sum(s.count(p) for p in self.patterns)
            pairs = sum(
                1 for j in range(len(s) - self.radius)
                if s[j] == "C" and s[j + self.radius] == "G"
            )
            out[idx] = -self.gc_weight * gc + self.context_weight * (hits + 0.5 * pairs)
        return out


def run_window_sweep(
    scorer: Any,
    seqs: dict[str, str],
    snv_df: pd.DataFrame,
    elements: tuple[str, ...] = ("HBB", "HBG1", "TERT-HEK"),
    widths: tuple[int, ...] = (2, 5, 10, 20, 40),
    K: int = 16,
    seed: int = 2026,
) -> pd.DataFrame:
    """Measure k-level decomposition shares and AUROC across fixed-window widths `w`."""
    rows: list[dict[str, Any]] = []
    min_w = getattr(scorer, "required_half_width", 2)

    for w in widths:
        if w < min_w:
            continue
        parts = []
        for idx, el in enumerate(elements):
            seq = seqs[el]
            g = snv_df[snv_df.Element == el].reset_index(drop=True)
            D = element_deltas(scorer, seq, K=K, seed=seed + idx, half_width=w)
            parts.append(variant_scores(g, D, K=K, seed=seed + idx))
        df = pd.concat(parts, ignore_index=True)

        shares = decomposition_shares(df).set_index("stratum")
        pe_raw = per_element(df, "raw")["auroc"].median()
        pe_nc = per_element(df, "nullcal")["auroc"].median()

        for st, sh in shares.iterrows():
            rows.append({
                "half_width": int(w),
                "stratum": st,
                "n_elements": int(sh["n_elements"]),
                "K": int(K),
                "part_mono": float(sh["part_mono"]),
                "part_di": float(sh["part_di"]),
                "part_tri": float(sh["part_tri"]),
                "part_order": float(sh["part_order"]),
                "median_auroc_raw": float(pe_raw) if st == "all" else np.nan,
                "median_auroc_nullcal": float(pe_nc) if st == "all" else np.nan,
            })
    return pd.DataFrame(rows)
