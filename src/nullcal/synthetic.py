"""Synthetic regulatory-logic probe suite scoring and evaluation.

Scores the 2,210 sequences in `data/synthetic_suite.csv` across all 5 probe tasks
(at_titration, motif_vs_scrambled, position_scan, spacing, strand_flip) using
whole-sequence k-let shuffles (k = 1, 2, 3) and nested decomposition.
"""
from __future__ import annotations

import zlib
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr, wilcoxon

from .data import revcomp
from .decompose import PART_COLUMNS, check_sums, decompose
from .evaluate import benjamini_hochberg
from .shuffle import LEVELS_ORDER, klet_shuffle

SYNTH_MOTIFS = {
    "TATA": "TATAAAAG",
    "CCAAT": "GGCCAATCG",
    "GCbox": "GGGGCGGGGC",
    "Inr": "TCAGTCT",
    "Ebox": "CACGTG",
}


class MotifCompositionMockScorer:
    """CPU mock scorer with both a GC shortcut and genuine motif recognition.

    Scores: -gc_weight * GC(seq) + motif_weight * count(regulatory motifs).
    Used to verify the NullCal safety property on the synthetic suite: calibration
    must eliminate the AT-titration composition bias while preserving intact vs.
    scrambled motif separation in `part_order`.
    """

    kind = "causal"

    def __init__(self, gc_weight: float = 1.0, motif_weight: float = 5.0):
        self.gc_weight = gc_weight
        self.motif_weight = motif_weight

    def seq_logprob(self, seqs: list[str]) -> np.ndarray:
        out = np.empty(len(seqs), dtype=float)
        motifs = tuple(v for k, v in SYNTH_MOTIFS.items() if k != "Ebox")
        for idx, s in enumerate(seqs):
            gc = s.count("G") + s.count("C")
            hits = sum(s.count(m) + s.count(revcomp(m)) for m in motifs)
            out[idx] = -self.gc_weight * gc + self.motif_weight * hits
        return out


def _score_sequences(
    scorer: Any,
    seqs: list[str],
    pll_stride: int = 1,
    chunk_seqs: int = 500,
) -> np.ndarray:
    """Whole-sequence log-probability (causal) or pseudo-log-likelihood (masked)."""
    if scorer.kind == "causal":
        return np.asarray(scorer.seq_logprob(seqs), dtype=float)

    # Masked LM pseudo-log-likelihood over positions 0, pll_stride, ...
    # Process in chunks of sequences so memory stays bounded and logs update.
    BASES = "ACGT"
    L = len(seqs[0])
    positions = list(range(0, L, pll_stride))
    chunks: list[np.ndarray] = []
    for start in range(0, len(seqs), chunk_seqs):
        sub_seqs = seqs[start : start + chunk_seqs]
        batch_seqs, batch_pos, targets = [], [], []
        for s in sub_seqs:
            for p in positions:
                batch_seqs.append(s)
                batch_pos.append(p)
                targets.append(BASES.index(s[p]))
        lp = scorer.masked_logprobs(batch_seqs, batch_pos)  # [sub * n_pos, 4]
        sel = lp[np.arange(len(targets)), targets].reshape(len(sub_seqs), len(positions))
        chunks.append(sel.sum(axis=1) * (L / len(positions)))
    return np.concatenate(chunks)


def score_synthetic_suite(
    df: pd.DataFrame,
    scorer: Any,
    K: int = 8,
    seed: int = 2026,
    pll_stride: int = 4,
    skip_rc: bool | None = None,
) -> pd.DataFrame:
    """Score every sequence in `synthetic_suite.csv` with raw, strand-averaged,
    and k-level NullCal scores (k = 1, 2, 3) plus exact decomposition parts.

    When `skip_rc` is True (default for scorers with `rc_equivariant=True`),
    `lp_rc` is copied from `lp_fwd` instead of re-scoring reverse complements.
    """
    if skip_rc is None:
        skip_rc = bool(getattr(scorer, "rc_equivariant", False))

    seqs = df["sequence"].tolist()
    n = len(seqs)

    # Collect [seq, rc(seq)] and K shuffles per level per sequence.
    # Seeding per sequence guarantees deterministic scores and exact identity
    # on palindromic controls (e.g. Ebox forward == reverse_complement).
    n_bgs = 1 + 3 * K
    all_fwd: list[str] = []
    all_rc: list[str] = []
    for s in seqs:
        seq_rng = np.random.default_rng((seed + zlib.crc32(s.encode("ascii"))) & 0xFFFFFFFF)
        bgs = [s]
        for k in (1, 2, 3):
            bgs.extend(klet_shuffle(s, k, seq_rng) for _ in range(K))
        all_fwd.extend(bgs)
        if not skip_rc:
            all_rc.extend(revcomp(b) for b in bgs)

    lp_fwd = _score_sequences(scorer, all_fwd, pll_stride=pll_stride).reshape(n, n_bgs)
    if skip_rc:
        lp_rc = lp_fwd
    else:
        lp_rc = _score_sequences(scorer, all_rc, pll_stride=pll_stride).reshape(n, n_bgs)
    sym = 0.5 * (lp_fwd + lp_rc)

    m_mono = sym[:, 1 : 1 + K].mean(axis=1)
    s_mono = sym[:, 1 : 1 + K].std(axis=1, ddof=1)
    m_di = sym[:, 1 + K : 1 + 2 * K].mean(axis=1)
    s_di = sym[:, 1 + K : 1 + 2 * K].std(axis=1, ddof=1)
    m_tri = sym[:, 1 + 2 * K : 1 + 3 * K].mean(axis=1)
    s_tri = sym[:, 1 + 2 * K : 1 + 3 * K].std(axis=1, ddof=1)

    out = df.drop(columns=["sequence"]).copy()
    out["raw"] = lp_fwd[:, 0]
    out["raw_rc"] = lp_rc[:, 0]
    out["strand"] = sym[:, 0]

    out["mono_null_diff"] = out["strand"] - m_mono
    out["nullcal_diff"] = out["strand"] - m_di
    out["tri_null_diff"] = out["strand"] - m_tri

    eps = 1e-12
    out["mono_null"] = np.where(s_mono > eps, out["mono_null_diff"] / s_mono, 0.0)
    out["nullcal"] = np.where(s_di > eps, out["nullcal_diff"] / s_di, 0.0)
    out["tri_null"] = np.where(s_tri > eps, out["tri_null_diff"] / s_tri, 0.0)

    parts = decompose(out["strand"].to_numpy(), m_mono, m_di, m_tri)
    check_sums(out["strand"].to_numpy(), parts)
    for col in PART_COLUMNS:
        out[col] = parts[col]
    return out


def _safe_corr(x: np.ndarray, y: np.ndarray, fn) -> tuple[float, float]:
    if np.std(x) < 1e-12 or np.std(y) < 1e-12:
        return 0.0, 1.0
    res = fn(x, y)
    return float(res.statistic), float(res.pvalue)


def _safe_wilcoxon(diff: np.ndarray) -> float:
    d = np.asarray(diff, dtype=float)
    d = d[np.isfinite(d)]
    if len(d) < 2 or np.all(np.abs(d) < 1e-12):
        return 1.0
    return float(wilcoxon(d, alternative="two-sided").pvalue)


def evaluate_synthetic_suite(
    scored: pd.DataFrame,
    scores: tuple[str, ...] = ("raw", "strand", "mono_null_diff", "nullcal_diff", "tri_null_diff"),
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Evaluate all 5 synthetic probe tasks with Benjamini-Hochberg FDR control."""
    rows: list[dict[str, Any]] = []

    # 1. AT titration: correlation with AT fraction (target: high raw |r|, low nullcal |r|)
    at_df = scored[scored["task"] == "at_titration"]
    for sc in scores:
        r, p_r = _safe_corr(at_df["at_target"].to_numpy(), at_df[sc].to_numpy(), pearsonr)
        rho, p_rho = _safe_corr(at_df["at_target"].to_numpy(), at_df[sc].to_numpy(), spearmanr)
        rows.append({
            "task": "at_titration",
            "subset": "all",
            "score": sc,
            "metric": "pearson_r_vs_at",
            "value": r,
            "aux_value": rho,
            "pval": p_r,
            "n_pairs": len(at_df),
        })

    # 2. Motif vs scrambled: paired difference per motif
    mvs = scored[scored["task"] == "motif_vs_scrambled"]
    if not mvs.empty:
        piv = mvs.pivot(index=["motif", "pair_id"], columns="variant", values=list(scores))
        for sc in scores:
            for motif in sorted(mvs["motif"].unique()):
                sub = piv[sc].loc[motif]
                diff = (sub["motif"] - sub["scrambled"]).to_numpy(dtype=float)
                win_rate = float((diff > 0).mean())
                rows.append({
                    "task": "motif_vs_scrambled",
                    "subset": motif,
                    "score": sc,
                    "metric": "mean_diff_motif_minus_scrambled",
                    "value": float(diff.mean()),
                    "aux_value": win_rate,
                    "pval": _safe_wilcoxon(diff),
                    "n_pairs": len(diff),
                })

    # 3. Position scan: sensitivity across motif positions 10..170
    pos_df = scored[scored["task"] == "position_scan"]
    for sc in scores:
        for motif in sorted(pos_df["motif"].unique()):
            sub = pos_df[pos_df["motif"] == motif]
            by_pos = sub.groupby("position")[sc].mean()
            r, p = _safe_corr(sub["position"].to_numpy(), sub[sc].to_numpy(), spearmanr)
            rows.append({
                "task": "position_scan",
                "subset": motif,
                "score": sc,
                "metric": "range_across_positions",
                "value": float(by_pos.max() - by_pos.min()),
                "aux_value": r,
                "pval": p,
                "n_pairs": len(sub),
            })

    # 4. Spacing: TATA-Inr distance (16..46 bp)
    sp_df = scored[scored["task"] == "spacing"]
    for sc in scores:
        r, p = _safe_corr(sp_df["spacing_bp"].to_numpy(), sp_df[sc].to_numpy(), spearmanr)
        # Canonical promoter spacing (24..34 bp) vs flanks
        canon = sp_df[sp_df["spacing_bp"].between(24, 34)][sc].mean()
        other = sp_df[~sp_df["spacing_bp"].between(24, 34)][sc].mean()
        rows.append({
            "task": "spacing",
            "subset": "TATA+Inr",
            "score": sc,
            "metric": "canonical_minus_flank",
            "value": float(canon - other),
            "aux_value": r,
            "pval": p,
            "n_pairs": len(sp_df),
        })

    # 5. Strand flip: forward vs RC consistency + Ebox palindrome sanity check
    sf_df = scored[scored["task"] == "strand_flip"]
    if not sf_df.empty:
        piv_sf = sf_df.pivot(index=["motif", "pair_id"], columns="variant", values=list(scores))
        for sc in scores:
            for motif in sorted(sf_df["motif"].unique()):
                sub = piv_sf[sc].loc[motif]
                diff = (sub["forward"] - sub["reverse_complement"]).to_numpy(dtype=float)
                r, p = _safe_corr(sub["forward"].to_numpy(), sub["reverse_complement"].to_numpy(), spearmanr)
                rows.append({
                    "task": "strand_flip",
                    "subset": motif,
                    "score": sc,
                    "metric": "mean_abs_fwd_minus_rc",
                    "value": float(np.abs(diff).mean()),
                    "aux_value": r,
                    "pval": _safe_wilcoxon(diff),
                    "n_pairs": len(diff),
                })

    summary = pd.DataFrame(rows)
    if not summary.empty:
        summary["qval_bh"] = benjamini_hochberg(summary["pval"].to_numpy(dtype=float))

    # Compact report dictionary
    at_raw = summary[(summary.task == "at_titration") & (summary.score == "raw")]["value"].iloc[0]
    at_nc = summary[(summary.task == "at_titration") & (summary.score == "nullcal_diff")]["value"].iloc[0]
    mvs_nc = summary[(summary.task == "motif_vs_scrambled") & (summary.score == "nullcal_diff")]
    ebox_max_diff = summary[(summary.task == "strand_flip") & (summary.subset == "Ebox")]["value"].max()

    pos_hits = mvs_nc[(mvs_nc["qval_bh"] < 0.05) & (mvs_nc["value"] > 0)]
    inv_hits = mvs_nc[(mvs_nc["qval_bh"] < 0.05) & (mvs_nc["value"] < 0)]

    report = {
        "n_sequences": int(len(scored)),
        "at_titration_pearson_raw": round(float(at_raw), 4),
        "at_titration_pearson_nullcal": round(float(at_nc), 4),
        "p3_synthetic_at_titration_pass": bool(abs(at_nc) < 0.15),
        "motif_vs_scrambled_q05_hits_nullcal": int(len(pos_hits)),
        "motif_vs_scrambled_positive_motifs": pos_hits["subset"].tolist(),
        "motif_vs_scrambled_inverted_q05_hits_nullcal": int(len(inv_hits)),
        "motif_vs_scrambled_inverted_motifs": inv_hits["subset"].tolist(),
        "motif_vs_scrambled_total_motifs": int(len(mvs_nc)),
        "ebox_palindrome_max_abs_diff": round(float(ebox_max_diff), 8),
        "median_part_order_share_mvs": round(
            float(
                (
                    scored[scored.task == "motif_vs_scrambled"]["part_order"].abs()
                    / (
                        scored[scored.task == "motif_vs_scrambled"][list(PART_COLUMNS)]
                        .abs()
                        .sum(axis=1)
                        + 1e-12
                    )
                ).median()
            ),
            4,
        ),
    }
    return summary, report
