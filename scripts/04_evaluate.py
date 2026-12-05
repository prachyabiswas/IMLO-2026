"""Step 4 (CPU): turn D tensors into scores, test predictions P1-P8, write tables.

Usage: python scripts/04_evaluate.py            (all models with saved deltas)
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from nullcal.data import PRIMARY_ELEMENTS  # noqa: E402
from nullcal.decompose import PART_COLUMNS  # noqa: E402
from nullcal.evaluate import (  # noqa: E402
    bootstrap_median, decomposition_shares, fdr_table, gc_ratio,
    p11_composition_vs_gain, per_element, precision_at_top, risk_coverage,
    summarize, summarize_by_gc,
)
from nullcal.nullcal import variant_scores  # noqa: E402

res = ROOT / "results"
snv = pd.read_csv(ROOT / "data" / "variants.tsv", sep="\t")
SCORES = ["raw", "strand", "mono_null", "random_shift", "nullcal", "tri_null"]
report = {}

for mdir in sorted((res / "deltas").glob("*")):
    model = mdir.name
    parts = []
    for el in PRIMARY_ELEMENTS:
        f = mdir / f"{el}.npz"
        if not f.exists():
            continue
        z = np.load(f)
        g = snv[snv.Element == el].reset_index(drop=True)
        parts.append(variant_scores(g, z["D"], int(z["K"])))
    if not parts:
        continue
    df = pd.concat(parts, ignore_index=True)
    df.to_csv(res / f"scores_{model}.tsv.gz", sep="\t", index=False)
    n_el = df.Element.nunique()

    # Non-finite scores are a scoring failure. Report the rate loudly before
    # any metric, because a metric computed on the surviving rows of a run that
    # mostly produced NaN would look publishable and mean nothing.
    bad = {s: float((~np.isfinite(df[s].to_numpy(float))).mean()) for s in SCORES}
    worst = max(bad.values())
    print(f"\n--- {model}: non-finite score rate per column ---")
    print("  " + "  ".join(f"{s}={bad[s]:.4f}" for s in SCORES))
    if worst > 0:
        n_any = int((~np.isfinite(df[SCORES].to_numpy(float))).any(axis=1).sum())
        print(f"  {n_any} of {len(df)} variants have at least one non-finite score "
              f"({n_any / len(df):.2%}); worst column {worst:.2%}.")
    if worst > 0.05:
        print(f"  WARNING: more than 5% non-finite. Treat {model}'s numbers as "
              f"provisional and check the dtype used for scoring before quoting them.")

    summ = summarize(df, SCORES, ref="raw")
    summ.to_csv(res / f"summary_{model}.tsv", sep="\t", index=False)
    pe = {s: per_element(df, s).set_index("Element").auroc for s in SCORES}
    pd.DataFrame(pe).to_csv(res / f"per_element_auroc_{model}.tsv", sep="\t")

    # primary comparison: within GC strata, so the 19.5/26.1 functional-rate
    # difference cannot flatter whichever score happens to track GC
    summ_gc = summarize_by_gc(df, SCORES, ref="raw")
    summ_gc.to_csv(res / f"summary_by_gc_{model}.tsv", sep="\t", index=False)
    G = summ_gc.set_index(["stratum", "score"])

    # Benjamini-Hochberg FDR across elements, scores, and GC strata
    fdr = fdr_table(df, SCORES, ref="raw")
    fdr.to_csv(res / f"fdr_{model}.tsv", sep="\t", index=False)
    F = fdr.set_index(["stratum", "score"])

    # Pre-registered P11: does composition share predict where calibration helps?
    p11_el, p11_sum = p11_composition_vs_gain(df)
    p11_el.to_csv(res / f"p11_elements_{model}.tsv", sep="\t", index=False)
    p11_sum.to_csv(res / f"p11_summary_{model}.tsv", sep="\t", index=False)
    P11 = p11_sum.set_index("stratum") if not p11_sum.empty else pd.DataFrame()

    # Proposal 4: how far up the k-hierarchy the score is explained
    shares = decomposition_shares(df)
    shares.to_csv(res / f"decomposition_{model}.tsv", sep="\t", index=False)
    sh_all = shares.set_index("stratum").loc["all"]

    ratios = {s: gc_ratio(df, s) for s in ["raw", "strand", "mono_null", "nullcal"]}
    fr = spearmanr(df.raw, df.raw_rc).statistic
    sym_gap = float(np.median(np.abs(df.raw - df.strand)) / (np.median(np.abs(df.raw)) + 1e-12))

    # abstention: |z| < 1  vs raw at the same coverage
    acc = df.nullcal.abs().to_numpy() >= 1.0
    cov = acc.mean()
    acc_raw = np.zeros(len(df), bool)
    for _, g in df.groupby("Element"):
        thr = g.raw.abs().quantile(1 - cov)
        acc_raw[g.index] = g.raw.abs().to_numpy() >= thr
    p_nc = precision_at_top(df, "nullcal", acc)
    p_raw_cov = precision_at_top(df, "raw", acc_raw)
    p_raw_all = precision_at_top(df, "raw")
    rc_nc = risk_coverage(df, "nullcal", "nullcal"); rc_nc["score"] = "nullcal"
    rc_raw = risk_coverage(df, "raw", "raw"); rc_raw["score"] = "raw"
    pd.concat([rc_nc, rc_raw]).to_csv(res / f"risk_coverage_{model}.tsv", sep="\t", index=False)

    S = summ.set_index("score")
    report[model] = {
        "n_elements": n_el, "n_snv": len(df),
        "auroc": S.auroc.round(4).to_dict(),
        "auroc_ci": {k: [round(S.auroc_lo[k], 4), round(S.auroc_hi[k], 4)] for k in SCORES},
        "d_auroc_vs_raw": S.d_auroc.round(4).to_dict(),
        "d_auroc_ci": {k: [round(S.d_lo[k], 4), round(S.d_hi[k], 4)] for k in SCORES},
        "auroc_by_gc": {st: {s: round(float(G.auroc[st, s]), 4) for s in SCORES}
                        for st in summ_gc.stratum.unique()},
        "d_auroc_by_gc": {st: {s: round(float(G.d_auroc[st, s]), 4) for s in SCORES}
                          for st in summ_gc.stratum.unique()},
        "fdr_q_vs_ref": {st: {s: (None if pd.isna(F.q_vs_ref[st, s]) else round(float(F.q_vs_ref[st, s]), 4))
                              for s in SCORES if (st, s) in F.index}
                         for st in fdr.stratum.unique()},
        "fdr_auroc_elements_q05": {st: {s: int(F.n_auroc_fdr_global[st, s])
                                        for s in SCORES if (st, s) in F.index}
                                   for st in fdr.stratum.unique()},
        "decomposition_shares": {c: round(float(sh_all[c]), 4) for c in PART_COLUMNS},
        "gc_ratio": {k: round(v, 3) for k, v in ratios.items()},
        "fwd_rc_spearman_raw": round(float(fr), 4), "strand_sym_rel_gap": round(sym_gap, 5),
        "abstain_coverage": round(float(cov), 3),
        "precision_top10_nullcal_accepted": round(p_nc, 4),
        "precision_top10_raw_same_coverage": round(p_raw_cov, 4),
        "precision_top10_raw_all": round(p_raw_all, 4),
        "predictions": {
            "P1_raw_gc_ratio_ge_1.3": ratios["raw"] >= 1.3,
            "P2_nullcal_gc_ratio_0.8_1.2": 0.8 <= ratios["nullcal"] <= 1.2,
            "P3_d_auroc_ge_0.02": S.d_auroc["nullcal"] >= 0.02,
            "P3_ci_excludes_0": S.d_lo["nullcal"] > 0,
            "P4_nullcal_ge_mono": S.auroc["nullcal"] >= S.auroc["mono_null"],
            "P5_random_shift_not_gt_strand+0.01": (
                bootstrap_median(
                    (per_element(df, "random_shift").set_index("Element").auroc
                     - per_element(df, "strand").set_index("Element").auroc).to_numpy()
                )[0] <= 0.01
            ),
            "P6_strand_control": (sym_gap <= 1e-3) if model == "caduceus_ps" else (fr < 0.9),
            "P7_precision_gain_ge_5pp": (p_nc - p_raw_cov) >= 0.05,
            "P8_all_auroc_lt_0.70": bool((S.auroc < 0.70).all()),
            # P9 is the confound-free form of P3: the comparison must not be
            # carried by the GC/label association, so it has to hold inside
            # both strata, not only pooled.
            "P9_nullcal_ge_raw_in_both_gc_strata": bool(
                all(G.d_auroc[st, "nullcal"] >= 0
                    for st in ("gc_preserving", "gc_changing")
                    if (st, "nullcal") in G.index)),
            # P10 (Proposal 4): most of a gLM's variant signal is explained at
            # or below the trinucleotide level.
            "P10_part_order_share_lt_0.25": bool(sh_all["part_order"] < 0.25),
            # P11 (2026-12-01): composition share predicts d_auroc across 21 elements
            "P11_rho_order_vs_d_auroc": (
                None if ("all" not in P11.index or pd.isna(P11.loc["all", "spearman_rho_order_vs_d"]))
                else round(float(P11.loc["all", "spearman_rho_order_vs_d"]), 4)
            ),
            "P11_order_vs_d_auroc_le_neg0.3": bool("all" in P11.index and P11.loc["all", "p11_pass"]),
        },
    }
    print(f"\n=== {model}: {n_el} elements, {len(df)} SNVs")
    print(summ.round(3).to_string(index=False))
    print("\nby GC stratum:")
    print(summ_gc.round(3).to_string(index=False))
    print("\nk-level decomposition (share of total |score|):")
    print(shares.round(3).to_string(index=False))
    print("\nBenjamini-Hochberg FDR summary:")
    print(fdr.round(4).to_string(index=False))
    print("GC ratio:", report[model]["gc_ratio"], " fwd/RC rho:", round(fr, 3))
    print(f"abstain |z|<1: coverage {cov:.2f}; precision@10% nullcal {p_nc:.3f} vs raw(same cov) {p_raw_cov:.3f}")

if not report:
    # No model has saved deltas yet. Writing an empty glm_report.json would put
    # a file in results/ that looks like a gLM result and is not one.
    print("No deltas found under results/deltas/. Nothing evaluated, nothing written.")
    raise SystemExit(0)

json.dump(report, open(res / "glm_report.json", "w"), indent=2, default=bool)

# Echo every small result file verbatim to stdout. On a hosted runner the
# output directory is awkward to retrieve byte-for-byte, and a rounded table in
# the log is not the file. Printing them means the run's own log is a faithful
# copy, so the repository can be updated from it without transcription.
print("\n" + "=" * 72)
print("VERBATIM RESULT FILES (copy between the BEGIN/END markers)")
print("=" * 72)
for f in sorted(res.glob("*")):
    if not f.is_file() or f.suffix not in {".tsv", ".csv", ".json"}:
        continue
    if f.stat().st_size > 64_000:
        print(f"\n--- SKIPPED {f.name} ({f.stat().st_size} bytes, too large to echo) ---")
        continue
    print(f"\n--- BEGIN {f.name} ---")
    print(f.read_text().rstrip("\n"))
    print(f"--- END {f.name} ---")
