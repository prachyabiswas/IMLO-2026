"""Step 7 (CPU): Proposal 3 compute-cost figures, cloud estimates, and decision rule.

Reads the recorded Kaggle T4 wall-clock timings in `nullcal.cost` and emits:
  - results/cost_and_decision_rule.tsv
  - results/cost_and_decision_rule.json

Usage: python scripts/07_cost_and_decision_rule.py
"""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from nullcal.cost import (  # noqa: E402
    DEFAULT_T4_USD_PER_HOUR, build_cost_table, decision_rule_summary,
    selective_gating_fraction,
)


def main() -> None:
    res = ROOT / "results"
    res.mkdir(exist_ok=True)

    df = build_cost_table(usd_per_hour=DEFAULT_T4_USD_PER_HOUR)
    df.to_csv(res / "cost_and_decision_rule.tsv", sep="\t", index=False)

    gate_frac = selective_gating_fraction()
    payload = {
        "t4_usd_per_hour_estimate": DEFAULT_T4_USD_PER_HOUR,
        "selective_gating_cost_fraction_vs_K32": round(gate_frac, 4),
        "selective_gating_savings_pct": round((1.0 - gate_frac) * 100.0, 1),
        "decision_rule": decision_rule_summary(),
        "cost_table_rows": df.to_dict(orient="records"),
    }
    with open(res / "cost_and_decision_rule.json", "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)

    print("Proposal 3 — GPU-seconds per 1,000 variants & estimated T4 cloud cost ($0.35/hr est.):")
    sub = df[df["workload"] == "MPRA 21 elements (29,404 SNVs, saturated)"]
    print(sub[["model", "config", "gpu_sec_per_1k", "total_gpu_hours", "est_cloud_usd_t4"]].to_string(index=False))
    print("\nExtrapolated clinical workloads (sparse 1 alt/locus):")
    sparse = df[df["sparse"] & df["config"].isin([
        "K=0 raw (+RC)", "K=8 NullCal (di)", "K=32 NullCal (di)", "Selective 2-stage gate (di)"
    ])]
    print(sparse[["model", "workload", "config", "gpu_sec_per_1k", "total_gpu_hours", "est_cloud_usd_t4"]].to_string(index=False))
    print(f"\nSelective two-stage gate uses {gate_frac:.1%} of universal K=32 di-NullCal GPU time "
          f"({(1 - gate_frac):.1%} savings).")


if __name__ == "__main__":
    main()
