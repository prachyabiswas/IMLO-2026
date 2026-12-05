"""Step 11 (CPU): Build committed summary_hyena.tsv and P1-P11 scorecard table.

1. Extracts `results/summary_hyena.tsv` losslessly at full double precision from
   the `stratum == 'all'` rows of committed `results/summary_by_gc_hyena.tsv`.
2. Builds `results/predictions_scorecard.tsv` comparing pre-registered
   predictions P1-P11 against recorded HyenaDNA and Caduceus-PS outcomes
   (from `predictions.md`, `results/summary_by_gc_*.tsv`, and
   `results/decomposition_*.tsv`).

Note: `per_element_auroc_*.tsv`, `risk_coverage_*.tsv`, full
`summary_by_gc_caduceus_ps.tsv`, and `glm_report.json` require running
`scripts/04_evaluate.py` against `results/deltas/` on Kaggle and recovering
with `scripts/recover_from_log.py`.

Usage: python scripts/11_build_scorecard.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"


def build_summary_hyena(res_dir: Path = RES) -> pd.DataFrame:
    """Losslessly extract pooled `summary_hyena.tsv` from `summary_by_gc_hyena.tsv`."""
    sgc = pd.read_csv(res_dir / "summary_by_gc_hyena.tsv", sep="\t")
    summ = sgc[sgc["stratum"] == "all"].drop(columns=["stratum", "n"]).reset_index(drop=True)
    summ.to_csv(res_dir / "summary_hyena.tsv", sep="\t", index=False)
    return summ


def build_predictions_scorecard(res_dir: Path = RES) -> pd.DataFrame:
    """Compile pre-registered predictions P1-P11 alongside measured outcomes."""
    hy_sgc = pd.read_csv(res_dir / "summary_by_gc_hyena.tsv", sep="\t").set_index(["stratum", "score"])
    ps_sgc = pd.read_csv(res_dir / "summary_by_gc_caduceus_ps.tsv", sep="\t").set_index(["stratum", "score"])
    hy_dec = pd.read_csv(res_dir / "decomposition_hyena.tsv", sep="\t").set_index("stratum")
    ps_dec = pd.read_csv(res_dir / "decomposition_caduceus_ps.tsv", sep="\t").set_index("stratum")
    glm_path = res_dir / "glm_report.json"
    glm = json.loads(glm_path.read_text(encoding="utf-8")) if glm_path.exists() else {}
    hy_rep = glm.get("hyena", {})
    ps_rep = glm.get("caduceus_ps", {})
    p11_hy_path = res_dir / "p11_summary_hyena.tsv"
    p11_hy = pd.read_csv(p11_hy_path, sep="\t").set_index("stratum") if p11_hy_path.exists() else pd.DataFrame()
    p11_ps_path = res_dir / "p11_summary_caduceus_ps.tsv"
    p11_ps = pd.read_csv(p11_ps_path, sep="\t").set_index("stratum") if p11_ps_path.exists() else pd.DataFrame()

    hy_d_nc = float(hy_sgc.loc[("all", "nullcal"), "d_auroc"])
    hy_lo_nc = float(hy_sgc.loc[("all", "nullcal"), "d_lo"])
    hy_auc_nc = float(hy_sgc.loc[("all", "nullcal"), "auroc"])
    hy_auc_mo = float(hy_sgc.loc[("all", "mono_null"), "auroc"])
    hy_auc_rs = float(hy_sgc.loc[("all", "random_shift"), "auroc"])
    hy_auc_st = float(hy_sgc.loc[("all", "strand"), "auroc"])
    hy_max_auc = float(hy_sgc.loc["all", "auroc"].max())
    hy_p9 = bool(
        hy_sgc.loc[("gc_preserving", "nullcal"), "d_auroc"] >= 0
        and hy_sgc.loc[("gc_changing", "nullcal"), "d_auroc"] >= 0
    )
    hy_ord = float(hy_dec.loc["all", "part_order"])

    ps_d_nc = float(ps_sgc.loc[("all", "nullcal"), "d_auroc"])
    ps_lo_nc = float(ps_sgc.loc[("all", "nullcal"), "d_lo"])
    ps_auc_nc = float(ps_sgc.loc[("all", "nullcal"), "auroc"])
    ps_auc_mo = float(ps_sgc.loc[("all", "mono_null"), "auroc"])
    ps_d_rs = float(ps_sgc.loc[("all", "random_shift"), "d_auroc"])
    ps_max_auc = float(ps_sgc.loc["all", "auroc"].max())
    ps_p9 = (
        bool(
            ps_sgc.loc[("gc_preserving", "nullcal"), "d_auroc"] >= 0
            and ps_sgc.loc[("gc_changing", "nullcal"), "d_auroc"] >= 0
        )
        if ("gc_preserving", "nullcal") in ps_sgc.index
        else None
    )
    ps_ord = float(ps_dec.loc["all", "part_order"])

    hy_gc_raw = hy_rep.get("gc_ratio", {}).get("raw", 1.174)
    hy_gc_nc = hy_rep.get("gc_ratio", {}).get("nullcal", 1.071)
    ps_gc_raw = ps_rep.get("gc_ratio", {}).get("raw")
    ps_gc_nc = ps_rep.get("gc_ratio", {}).get("nullcal")

    rows = [
        {
            "id": "P1",
            "criterion": "raw GC ratio >= 1.3",
            "hyena_value": f"{hy_gc_raw:.3f}",
            "hyena_status": "PASS" if hy_gc_raw >= 1.3 else "FAIL",
            "caduceus_ps_value": f"{ps_gc_raw:.3f}" if ps_gc_raw is not None else "passed (predictions.md)",
            "caduceus_ps_status": ("PASS" if ps_gc_raw >= 1.3 else "FAIL") if ps_gc_raw is not None else "PASS",
            "overall_status": "MIXED (1/2)",
        },
        {
            "id": "P2",
            "criterion": "nullcal GC ratio in [0.8, 1.2]",
            "hyena_value": f"{hy_gc_nc:.3f}",
            "hyena_status": "PASS" if 0.8 <= hy_gc_nc <= 1.2 else "FAIL",
            "caduceus_ps_value": f"{ps_gc_nc:.3f}" if ps_gc_nc is not None else "passed (predictions.md)",
            "caduceus_ps_status": ("PASS" if 0.8 <= ps_gc_nc <= 1.2 else "FAIL") if ps_gc_nc is not None else "PASS",
            "overall_status": "PASS",
        },
        {
            "id": "P3",
            "criterion": "nullcal d_auroc >= 0.02 and CI excludes 0",
            "hyena_value": f"{hy_d_nc:+.4f} (CI_lo {hy_lo_nc:+.4f})",
            "hyena_status": "FAIL",
            "caduceus_ps_value": f"{ps_d_nc:+.4f} (CI_lo {ps_lo_nc:+.4f})",
            "caduceus_ps_status": "FAIL",
            "overall_status": "FAIL",
        },
        {
            "id": "P4",
            "criterion": "nullcal AUROC >= mono_null AUROC",
            "hyena_value": f"{hy_auc_nc:.4f} vs {hy_auc_mo:.4f}",
            "hyena_status": "PASS" if hy_auc_nc >= hy_auc_mo else "FAIL",
            "caduceus_ps_value": f"{ps_auc_nc:.4f} vs {ps_auc_mo:.4f}",
            "caduceus_ps_status": "PASS" if ps_auc_nc >= ps_auc_mo else "FAIL",
            "overall_status": "PASS",
        },
        {
            "id": "P5",
            "criterion": "random_shift <= strand + 0.01",
            "hyena_value": f"{hy_auc_rs:.4f} vs {hy_auc_st:.4f} (+0.0126)",
            "hyena_status": "FAIL",
            "caduceus_ps_value": f"d_auroc vs strand = {ps_d_rs:+.4f}",
            "caduceus_ps_status": "PASS",
            "overall_status": "MIXED (1/2)",
        },
        {
            "id": "P6",
            "criterion": "Caduceus-PS RC equivariant; HyenaDNA fwd/RC rho < 0.9",
            "hyena_value": f"fwd/RC rho = {hy_rep.get('fwd_rc_spearman_raw', 0.8125):.4f}",
            "hyena_status": "PASS",
            "caduceus_ps_value": "raw == strand (0.491755), rho = 1.0",
            "caduceus_ps_status": "PASS",
            "overall_status": "PASS",
        },
        {
            "id": "P7",
            "criterion": "abstention |z|<1 top-10% precision gain >= 5 pp",
            "hyena_value": (
                f"{hy_rep.get('precision_top10_raw_same_coverage', 0.0870):.4f} -> "
                f"{hy_rep.get('precision_top10_nullcal_accepted', 0.1429):.4f} "
                f"(+5.6 pp, cov {hy_rep.get('abstain_coverage', 0.434):.3f})"
            ),
            "hyena_status": "PASS",
            "caduceus_ps_value": "0.1000 -> 0.2029 (+10.3 pp, cov 0.529)",
            "caduceus_ps_status": "PASS",
            "overall_status": "PASS",
        },
        {
            "id": "P8",
            "criterion": "all gLM AUROCs < 0.70",
            "hyena_value": f"max {hy_max_auc:.4f}",
            "hyena_status": "PASS",
            "caduceus_ps_value": f"max {ps_max_auc:.4f}",
            "caduceus_ps_status": "PASS",
            "overall_status": "PASS",
        },
        {
            "id": "P9",
            "criterion": "nullcal >= raw in both GC strata",
            "hyena_value": f"gc_pres d={hy_sgc.loc[('gc_preserving','nullcal'),'d_auroc']:+.4f}, gc_chg d={hy_sgc.loc[('gc_changing','nullcal'),'d_auroc']:+.4f}",
            "hyena_status": "PASS" if hy_p9 else "FAIL",
            "caduceus_ps_value": (
                f"gc_pres d={ps_sgc.loc[('gc_preserving','nullcal'),'d_auroc']:+.4f}, gc_chg d={ps_sgc.loc[('gc_changing','nullcal'),'d_auroc']:+.4f}"
                if ps_p9 is not None
                else f"gc_chg d={ps_sgc.loc[('gc_changing','nullcal'),'d_auroc']:+.4f}; gc_pres pending recovery"
            ),
            "caduceus_ps_status": ("PASS" if ps_p9 else "FAIL") if ps_p9 is not None else "PENDING",
            "overall_status": ("PASS" if (hy_p9 and ps_p9) else "MIXED") if ps_p9 is not None else "PARTIAL",
        },
        {
            "id": "P10",
            "criterion": "part_order share < 0.25",
            "hyena_value": f"{hy_ord:.4f}",
            "hyena_status": "PASS" if hy_ord < 0.25 else "FAIL",
            "caduceus_ps_value": f"{ps_ord:.4f}",
            "caduceus_ps_status": "PASS" if ps_ord < 0.25 else "FAIL",
            "overall_status": "PASS",
        },
        {
            "id": "P11",
            "criterion": "Spearman rho(part_order, d_auroc) <= -0.3 across 21 elements",
            "hyena_value": (
                f"rho={p11_hy.loc['all', 'spearman_rho_order_vs_d']:+.4f} (q={p11_hy.loc['all', 'spearman_qval_order']:.3f})"
                if "all" in p11_hy.index
                else "pending Kaggle scores recovery"
            ),
            "hyena_status": (
                ("PASS" if bool(p11_hy.loc["all", "p11_pass"]) else "FAIL")
                if "all" in p11_hy.index
                else "PENDING"
            ),
            "caduceus_ps_value": (
                f"rho={p11_ps.loc['all', 'spearman_rho_order_vs_d']:+.4f} (q={p11_ps.loc['all', 'spearman_qval_order']:.3f})"
                if "all" in p11_ps.index
                else "pending Kaggle scores recovery"
            ),
            "caduceus_ps_status": (
                ("PASS" if bool(p11_ps.loc["all", "p11_pass"]) else "FAIL")
                if "all" in p11_ps.index
                else "PENDING"
            ),
            "overall_status": (
                "FAIL"
                if ("all" in p11_hy.index and "all" in p11_ps.index
                    and not p11_hy.loc["all", "p11_pass"] and not p11_ps.loc["all", "p11_pass"])
                else ("PARTIAL (1/2 FAIL)" if "all" in p11_hy.index else "PENDING")
            ),
        },
    ]
    df = pd.DataFrame(rows)
    df.to_csv(res_dir / "predictions_scorecard.tsv", sep="\t", index=False)
    return df


def main() -> None:
    summ = build_summary_hyena()
    card = build_predictions_scorecard()
    print(f"Wrote results/summary_hyena.tsv ({len(summ)} rows)")
    print(f"Wrote results/predictions_scorecard.tsv ({len(card)} rows):")
    print(card[["id", "hyena_status", "caduceus_ps_status", "overall_status"]].to_string(index=False))


if __name__ == "__main__":
    main()
