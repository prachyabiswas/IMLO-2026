"""Proposal 3: measured GPU compute costs, scaling estimates, and clinical decision rule.

All runtime anchors come from the recorded Kaggle Tesla T4 scoring runs
(21 primary regulatory elements, 9,831 positions, lengths 187-601 bp,
29,404 primary SNVs, K = 32 across 3 nested shuffle levels):
  - HyenaDNA (float32, causal, 2 strands): 16,055 s (4.46 h)
  - Caduceus-PS (float16, masked RC-equivariant): 22,212 s (6.17 h)
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import pandas as pd


@dataclass(frozen=True)
class MeasuredRun:
    model: str
    readout: str
    precision: str
    wall_seconds: float
    n_snv: int
    K: int
    n_levels: int
    sparse_multiplier: float  # per-SNV cost factor when scoring 1 alt/locus vs 3 alts/locus


MEASURED_RUNS: dict[str, MeasuredRun] = {
    "hyena": MeasuredRun(
        model="HyenaDNA",
        readout="causal",
        precision="float32",
        wall_seconds=16055.0,
        n_snv=29404,
        K=32,
        n_levels=3,
        sparse_multiplier=1.5,   # (ref+1alt)/(ref+3alt) * 3 = 2/4 * 3 = 1.5x per SNV
    ),
    "caduceus_ps": MeasuredRun(
        model="Caduceus-PS",
        readout="masked_rc_equivariant",
        precision="float16",
        wall_seconds=22212.0,    # 6.17 h recorded in paper/PAPER.md §4
        n_snv=29404,
        K=32,
        n_levels=3,
        sparse_multiplier=3.0,   # 1 masked pass yields all 3 alts at a locus -> 3.0x when sparse
    ),
}

# Reference on-demand single-T4 cloud GPU rate (USD/hour, clearly labelled estimate)
DEFAULT_T4_USD_PER_HOUR = 0.35


def gpu_seconds_per_1k(
    run: MeasuredRun,
    K: int,
    n_levels: int = 1,
    sparse: bool = False,
) -> float:
    """Scale measured wall-clock seconds to GPU-seconds per 1,000 variants.

    For K = 0 (raw + RC strand), n_backgrounds = 1 regardless of n_levels.
    For K > 0, n_backgrounds = 1 + n_levels * K.
    """
    if K < 0 or n_levels < 1:
        raise ValueError("K must be >= 0 and n_levels >= 1")
    measured_bgs = 1 + run.n_levels * run.K
    target_bgs = 1 if K == 0 else (1 + n_levels * K)
    sec_per_1k_saturated = (run.wall_seconds / run.n_snv) * 1000.0 * (target_bgs / measured_bgs)
    return sec_per_1k_saturated * (run.sparse_multiplier if sparse else 1.0)


def selective_gating_fraction(
    gc_changing_frac: float = 19609 / 29404,
    borderline_frac: float = 5018 / 19609,
    K_screen: int = 8,
    K_refine: int = 32,
    n_levels: int = 1,
) -> float:
    """Expected fraction of full K_refine NullCal compute used by two-stage gating:
      1. K=0 screen on all variants (always paid).
      2. K=K_screen (e.g. K=8) only on GC-changing variants (66.7% of SNVs).
      3. K=K_refine (e.g. K=32) only on borderline candidates near |z|=1.0
         (0.7 <= |z| <= 1.3; measured 5,018 / 19,609 = 25.59% on HyenaDNA).
    Returns fraction relative to running (1 + n_levels * K_refine) on 100% of variants.
    """
    full_bgs = 1 + n_levels * K_refine
    expected_bgs = (
        1.0
        + gc_changing_frac * (n_levels * K_screen)
        + gc_changing_frac * borderline_frac * (n_levels * max(0, K_refine - K_screen))
    )
    return expected_bgs / full_bgs


def build_cost_table(
    usd_per_hour: float = DEFAULT_T4_USD_PER_HOUR,
    gc_changing_frac: float = 19609 / 29404,
) -> pd.DataFrame:
    """Build cost comparison table across regimes and clinical workloads."""
    configs = [
        ("K=0 raw (+RC)", 0, 1, False),
        ("K=8 NullCal (di)", 8, 1, False),
        ("K=20 NullCal (di)", 20, 1, False),
        ("K=32 NullCal (di)", 32, 1, False),
        ("K=32 Full 3-level decomp", 32, 3, False),
        ("Selective 2-stage gate (di)", 32, 1, True),
    ]
    workloads = [
        ("MPRA 21 elements (29,404 SNVs, saturated)", 29404, False),
        ("Targeted panel (1,000 SNVs, sparse)", 1000, True),
        ("Clinical WES triage (50,000 SNVs, sparse)", 50000, True),
    ]
    gate_frac = selective_gating_fraction(gc_changing_frac=gc_changing_frac)
    rows: list[dict[str, Any]] = []

    for model_key, run in MEASURED_RUNS.items():
        for cfg_name, K, n_levels, is_gated in configs:
            for wl_name, n_var, sparse in workloads:
                sec_1k = gpu_seconds_per_1k(run, K=K, n_levels=n_levels, sparse=sparse)
                if is_gated:
                    sec_1k *= gate_frac
                total_sec = sec_1k * (n_var / 1000.0)
                total_hr = total_sec / 3600.0
                rows.append({
                    "model_key": model_key,
                    "model": run.model,
                    "config": cfg_name,
                    "K": K,
                    "n_levels": n_levels,
                    "gated": is_gated,
                    "workload": wl_name,
                    "n_variants": n_var,
                    "sparse": sparse,
                    "gpu_sec_per_1k": round(sec_1k, 2),
                    "total_gpu_sec": round(total_sec, 1),
                    "total_gpu_hours": round(total_hr, 3),
                    "est_cloud_usd_t4": round(total_hr * usd_per_hour, 2),
                })
    return pd.DataFrame(rows)


def decision_rule_summary() -> dict[str, Any]:
    """Structured clinical/triage decision rule and known failure modes."""
    return {
        "primary_deployment_recommendation": (
            "Do NOT deploy zero-shot HyenaDNA (AUROC 0.495) or Caduceus-PS (AUROC 0.492) "
            "alone for clinical variant classification: both perform near chance, below the "
            "single-feature GC-change baseline (0.536) and far below the replicate ceiling (0.958)."
        ),
        "conditional_triage_rule": {
            "step_1_pre_filter": (
                "Compute raw + RC delta (K=0; ~5.6-7.8 s / 1k saturated SNVs). Separate GC-preserving "
                "(33.3% of SNVs) from GC-changing (66.7% of SNVs) variants; GC-changing variants carry "
                "most of the mononucleotide+dinucleotide shortcut (65.6% HyenaDNA, 66.9% Caduceus-PS)."
            ),
            "step_2_selective_nullcal": (
                "Run K=8 dinucleotide NullCal (~19% null-mean noise/signal) on GC-changing variants, "
                "and escalate to K=32 (~9% noise/signal) only for borderline calls near |z|=1.0 "
                "(0.7 <= |z| <= 1.3; measured 25.6% on HyenaDNA), reducing calibration GPU cost by "
                "68.4% vs universal K=32."
            ),
            "step_3_abstention_gate": (
                "Abstain whenever |z_nullcal| < 1.0. Measured on Caduceus-PS, abstention keeps 52.9% "
                "coverage while doubling precision in the top-10% calls from 0.1000 (raw) to "
                "0.2029 (+10.3 percentage points, passing pre-registered P7; HyenaDNA keeps 43.4% "
                "coverage, 0.0870 to 0.1429)."
            ),
        },
        "failure_modes_requiring_human_review": [
            {
                "mode": "Degenerate / unpretrained LM head (Caduceus-Ph)",
                "symptom": "100% NaN in fp16; in fp32, part_di == 0.0 and mono_null == random_shift == nullcal to 16 digits.",
                "mitigation": "Require med_sd > 0 in 00_smoke_test.py and non-finite rate < 5% in 04_evaluate.py.",
            },
            {
                "mode": "Causal position-0 blindness (i = 0)",
                "symptom": "61 variants at element index 0 have zero forward-strand signal in causal models.",
                "mitigation": "Exclude i=0 from primary metrics or score reverse strand only (Amendment A3).",
            },
            {
                "mode": "Strand asymmetry",
                "symptom": "Forward vs RC delta Spearman < 0.9 on non-equivariant models (HyenaDNA probe r=0.69; Caduceus-Ph rho=-0.397).",
                "mitigation": "Average forward and reverse-complement deltas or use RC-equivariant models (Caduceus-PS).",
            },
            {
                "mode": "Fixed-window context leakage",
                "symptom": "Wide fixed windows (+/-w) around the variant retain local motifs inside shuffles, pulling m3 toward Delta.",
                "mitigation": "Report required_half_width alongside part_order and sweep w across elements.",
            },
            {
                "mode": "Low-barcode MPRA noise & assembly mismatch",
                "symptom": "Variants with <10 barcodes (505 SNVs, 1.7%) or GRCh38 lift-over inversion (MSMB 591 vs 593 bp).",
                "mitigation": "Enforce barcode >= 10 filter (A2) and verify reference match = 1.000 across builds.",
            },
        ],
    }
