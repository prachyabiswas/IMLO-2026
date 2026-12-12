"""Phase 1 (CPU): run expanded diagnostics on saved per-variant score tables.

Produces:
  - results/phase1_diagnostics_<model>.json
  - results/phase1_decomposition_variance_<model>.tsv
  - results/phase1_abstention_ablation_<model>.tsv
  - results/phase1_by_regulatory_class_<model>.tsv

Usage:
  python scripts/13_phase1_local_audit.py
  python scripts/13_phase1_local_audit.py --models hyena caduceus_ps
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from nullcal.evaluate import (  # noqa: E402
    abstention_comparison, decomposition_diagnostics, per_element,
    regulatory_class_summary, summarize_by_gc, weighted_element_summary,
)


def audit_model(model: str, res_dir: Path) -> dict | None:
    path = res_dir / f"scores_{model}.tsv.gz"
    if not path.exists():
        print(f"SKIP {model}: {path.relative_to(ROOT)} not present locally.")
        return None

    df = pd.read_csv(path, sep="\t", compression="gzip")
    scores = ["raw", "strand", "mono_null", "random_shift", "nullcal_diff", "nullcal", "tri_null"]
    scores = [s for s in scores if s in df.columns]

    # 1. Variance (R^2) & sign-cancellation diagnostics
    dd = decomposition_diagnostics(df)
    dd.to_csv(res_dir / f"phase1_decomposition_variance_{model}.tsv", sep="\t", index=False)

    # 2. Mean subtraction (nullcal_diff) vs std scaling (nullcal = diff / s_di)
    ab = abstention_comparison(df)
    ab.to_csv(res_dir / f"phase1_abstention_ablation_{model}.tsv", sep="\t", index=False)

    # 3. Promoter vs enhancer & cell-line stratification
    rc = regulatory_class_summary(df)
    rc.to_csv(res_dir / f"phase1_by_regulatory_class_{model}.tsv", sep="\t", index=False)

    # 4. AUPRC, signed effect concordance & sample-weighted summaries across scores
    summ_gc = summarize_by_gc(df, scores, ref="raw")
    weighted = {}
    signed_med = {}
    auprc_med = {}
    for s in scores:
        pe = per_element(df, s)
        weighted[s] = {k: round(v, 4) for k, v in weighted_element_summary(pe).items()}
        auprc_med[s] = round(float(pe["auprc"].median()), 4)
        signed_med[s] = {
            "spearman_signed_median": round(float(pe["spearman_signed"].median()), 4),
            "pearson_signed_median": round(float(pe["pearson_signed"].median()), 4),
            "spearman_signed_q05_elements": int((pe["spearman_signed_qval"] < 0.05).sum()),
        }

    reg_summary = {}
    for rt, g in rc.groupby("reg_type"):
        reg_summary[rt] = {
            "n_elements": int(len(g)),
            "median_part_order_l1": round(float(g["part_order"].median()), 4),
            "median_cov_share_order": round(float(g["cov_share_part_order"].median()), 4),
            "median_seq_r2_order": round(float(g["seq_r2_part_order"].median()), 4),
            "median_auroc_raw": round(float(g["auroc_raw"].median()), 4),
            "median_auroc_nullcal": round(float(g["auroc_nullcal"].median()), 4),
            "median_auprc_raw": round(float(g["auprc_raw"].median()), 4),
            "median_auprc_nullcal": round(float(g["auprc_nullcal"].median()), 4),
        }

    # Verify nullcal_diff vs nullcal in gc strata too
    diff_rows = summ_gc[summ_gc["score"].isin(["nullcal_diff", "nullcal"])][
        ["stratum", "score", "auroc", "d_auroc", "d_lo", "d_hi", "p_vs_ref", "q_vs_ref"]
    ].to_dict(orient="records")

    payload = {
        "model": model,
        "n_snv": int(len(df)),
        "auprc_median": auprc_med,
        "weighted_summary": weighted,
        "signed_concordance": signed_med,
        "nullcal_diff_vs_nullcal_by_gc": diff_rows,
        "by_regulatory_class": reg_summary,
    }
    with open(res_dir / f"phase1_diagnostics_{model}.json", "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)

    print(f"\n=== Phase 1 Diagnostics [{model}] ({len(df)} SNVs) ===")
    print("\n[A] Variance & cancellation decomposition:")
    print(dd.round(4).to_string(index=False))
    print("\n[B] Abstention ablation (bias subtraction vs 1/s_di scaling):")
    print(ab.round(4).to_string(index=False))
    print("\n[C] NullCal_diff vs NullCal AUROC by GC stratum:")
    print(pd.DataFrame(diff_rows).round(4).to_string(index=False))
    print("\n[D] Promoter vs Enhancer summary:")
    print(pd.DataFrame(reg_summary).T.round(4).to_string())
    print("\n[E] Weighted AUROC/AUPRC & Signed concordance:")
    for s in scores:
        print(f"  {s:13s}  med_auprc={auprc_med[s]:.4f}  w_auroc={weighted[s]['w_auroc']:.4f}  "
              f"w_auprc={weighted[s]['w_auprc']:.4f}  signed_rho={signed_med[s]['spearman_signed_median']:+.4f} "
              f"(q<0.05: {signed_med[s]['spearman_signed_q05_elements']})")
    return payload


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--models", nargs="*", default=["hyena", "caduceus_ps"])
    args = ap.parse_args()
    res_dir = ROOT / "results"
    for m in args.models:
        audit_model(m, res_dir)


if __name__ == "__main__":
    main()
