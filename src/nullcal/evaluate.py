"""Per-element metrics, element-level bootstrap, BH FDR, and abstention curves."""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, pearsonr, spearmanr, wilcoxon
from sklearn.metrics import average_precision_score, roc_auc_score


def benjamini_hochberg(pvals) -> np.ndarray:
    """Benjamini-Hochberg step-up FDR adjustment (q-values), preserving NaNs."""
    p = np.asarray(pvals, dtype=float)
    q = np.full(p.shape, np.nan, dtype=float)
    ok = np.isfinite(p)
    m = int(ok.sum())
    if m == 0:
        return q
    pf = np.clip(p[ok], 0.0, 1.0)
    order = np.argsort(pf, kind="mergesort")
    ranked = pf[order]
    ranks = np.arange(1, m + 1, dtype=float)
    adj = ranked * m / ranks
    # enforce monotonicity from largest p-value down to smallest
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    qf = np.empty(m, dtype=float)
    qf[order] = adj
    q[ok] = qf
    return q


def _wilcoxon_pval(diff: np.ndarray) -> float:
    d = np.asarray(diff, dtype=float)
    d = d[np.isfinite(d)]
    if len(d) < 2:
        return np.nan
    if np.all(d == 0):
        return 1.0
    return float(wilcoxon(d, alternative="two-sided").pvalue)


def _tiebreak(x: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    return x + rng.uniform(0, 1e-9, size=len(x))


def per_element(df: pd.DataFrame, score: str, seed: int = 0) -> pd.DataFrame:
    """Per-element AUROC/AUPRC (ranking by |score|), unsigned and signed
    correlations with MPRA effect, two-sided p-values, and BH-adjusted q-values."""
    rng = np.random.default_rng(seed)
    rows = []
    for e, g in df.groupby("Element"):
        raw = g[score].to_numpy(float)
        # A non-finite score is a scoring failure, not a weak prediction. It is
        # excluded from the metric and counted, because the count is the thing
        # that says whether the model's numbers can be used at all: a handful
        # of dropped variants is noise, a large fraction invalidates the run.
        ok = np.isfinite(raw)
        s = _tiebreak(np.abs(raw), rng)
        lab = g.functional.to_numpy()
        m = (lab >= 0) & ok
        n_pos = int((lab[m] == 1).sum())
        n_neg = int((lab[m] == 0).sum())
        if n_pos > 0 and n_neg > 0:
            auc = float(roc_auc_score(lab[m], s[m]))
            auprc = float(average_precision_score(lab[m], s[m]))
            auprc_base = float(lab[m].mean())
            auc_p = float(mannwhitneyu(s[m][lab[m] == 1], s[m][lab[m] == 0],
                                       alternative="two-sided").pvalue)
        else:
            auc, auprc, auprc_base, auc_p = np.nan, np.nan, np.nan, np.nan
        eff_signed = g.effect.to_numpy(float)
        eff = np.abs(eff_signed)
        f = ok & np.isfinite(eff)
        if f.sum() > 2 and np.std(s[f]) > 0 and np.std(eff[f]) > 0:
            sp = spearmanr(s[f], eff[f])
            rho, sp_p = float(sp.statistic), float(sp.pvalue)
            pr = pearsonr(s[f], eff[f])
            pr_abs = float(pr.statistic)
        else:
            rho, sp_p, pr_abs = np.nan, np.nan, np.nan
        if f.sum() > 2 and np.std(raw[f]) > 0 and np.std(eff_signed[f]) > 0:
            sp_s = spearmanr(raw[f], eff_signed[f])
            rho_signed, sp_signed_p = float(sp_s.statistic), float(sp_s.pvalue)
            pr_s = pearsonr(raw[f], eff_signed[f])
            pr_signed = float(pr_s.statistic)
        else:
            rho_signed, sp_signed_p, pr_signed = np.nan, np.nan, np.nan
        rows.append({
            "Element": e, "auroc": auc, "auroc_pval": auc_p,
            "auprc": auprc, "auprc_baseline": auprc_base,
            "spearman_abs": rho, "spearman_pval": sp_p,
            "pearson_abs": pr_abs,
            "spearman_signed": rho_signed, "spearman_signed_pval": sp_signed_p,
            "pearson_signed": pr_signed,
            "n": len(g), "n_func": int((lab == 1).sum()),
            "n_func_eval": n_pos, "n_nonfunc_eval": n_neg,
            "n_bad": int((~ok).sum()), "frac_bad": float((~ok).mean()),
        })
    out = pd.DataFrame(rows)
    if not out.empty:
        out["auroc_qval"] = benjamini_hochberg(out["auroc_pval"].to_numpy(float))
        out["spearman_qval"] = benjamini_hochberg(out["spearman_pval"].to_numpy(float))
        out["spearman_signed_qval"] = benjamini_hochberg(out["spearman_signed_pval"].to_numpy(float))
    return out


def weighted_element_summary(pe: pd.DataFrame) -> dict[str, float]:
    """Effective-sample-size weighted summary across elements (n_pos * n_neg / (n_pos + n_neg)).

    Prevents elements with very few positives (e.g. FOXE1 with 5 positives) from
    carrying the same weight as deeply sampled loci (e.g. SORT1 with 754 positives).
    """
    m = pe["auroc"].notna() & (pe["n_func_eval"] > 0) & (pe["n_nonfunc_eval"] > 0)
    if not m.any():
        return {"w_auroc": float("nan"), "w_auprc": float("nan"), "w_auprc_baseline": float("nan")}
    sub = pe[m]
    w = (sub["n_func_eval"] * sub["n_nonfunc_eval"]) / (sub["n_func_eval"] + sub["n_nonfunc_eval"])
    w = w.to_numpy(float)
    w_norm = w / w.sum()
    return {
        "w_auroc": float(np.sum(w_norm * sub["auroc"].to_numpy(float))),
        "w_auprc": float(np.sum(w_norm * sub["auprc"].to_numpy(float))),
        "w_auprc_baseline": float(np.sum(w_norm * sub["auprc_baseline"].to_numpy(float))),
    }


def bootstrap_median(x: np.ndarray, n_boot: int = 2000, seed: int = 0) -> tuple[float, float, float]:
    x = np.asarray(x, float); x = x[~np.isnan(x)]
    rng = np.random.default_rng(seed)
    b = np.median(rng.choice(x, size=(n_boot, len(x)), replace=True), axis=1)
    return float(np.median(x)), float(np.quantile(b, 0.025)), float(np.quantile(b, 0.975))


def summarize(df: pd.DataFrame, scores: list[str], ref: str | None = None) -> pd.DataFrame:
    """Median per-element AUROC / Spearman with 95% element-bootstrap CI.
    If `ref` is given, also the paired median difference, Wilcoxon p-value,
    and BH-adjusted q-value vs `ref`."""
    rows = []
    base = per_element(df, ref).set_index("Element") if ref else None
    for sc in scores:
        pe = per_element(df, sc).set_index("Element")
        a = bootstrap_median(pe.auroc); r = bootstrap_median(pe.spearman_abs)
        row = {"score": sc, "auroc": a[0], "auroc_lo": a[1], "auroc_hi": a[2],
               "spearman": r[0], "spearman_lo": r[1], "spearman_hi": r[2]}
        if base is not None:
            diff = (pe.auroc - base.auroc).to_numpy()
            d = bootstrap_median(diff)
            p_val = np.nan if sc == ref else _wilcoxon_pval(diff)
            row.update({"d_auroc": d[0], "d_lo": d[1], "d_hi": d[2],
                        "wins": int(((pe.auroc - base.auroc) > 0).sum()),
                        "p_vs_ref": p_val})
        rows.append(row)
    out = pd.DataFrame(rows)
    if base is not None and not out.empty:
        out["q_vs_ref"] = benjamini_hochberg(out["p_vs_ref"].to_numpy(float))
    return out


GC_STRATA = ("all", "gc_preserving", "gc_changing")


def gc_stratum(df: pd.DataFrame, name: str) -> pd.DataFrame:
    """One GC stratum of the variant table.

    In this dataset GC-changing substitutions are functional more often than
    GC-preserving ones (26.1% against 19.5%, the same direction in 28 of 29
    experiments). A pooled AUROC therefore rewards any score that tracks GC,
    which is exactly the shortcut NullCal removes: the corrected score loses
    that free signal and looks worse for a reason that has nothing to do with
    whether the correction works.

    Comparing within a stratum removes the confound, because every variant in
    the comparison moves GC the same way. It is also the comparison that
    survives a null result: if the corrected scores match composition inside
    each stratum, that is a measurement about the model, not a failed method.
    """
    if name == "all":
        return df
    if name == "gc_preserving":
        return df[df.gc_change == 0]
    if name == "gc_changing":
        return df[df.gc_change != 0]
    raise ValueError(f"stratum must be one of {GC_STRATA}")


def summarize_by_gc(df: pd.DataFrame, scores: list[str], ref: str | None = None,
                    strata: tuple[str, ...] = GC_STRATA) -> pd.DataFrame:
    """`summarize` run inside each GC stratum, stacked with a `stratum` column.

    The pre-registered primary comparison is the two single-stratum rows; the
    pooled row is kept for reference and is not the headline. When `ref` is
    provided, `q_vs_ref` is BH-adjusted across the full (stratum, score) family.
    """
    out = []
    for st in strata:
        d = gc_stratum(df, st).reset_index(drop=True)
        if d.empty or d.Element.nunique() < 2:
            continue
        s = summarize(d, scores, ref=ref)
        s.insert(0, "stratum", st)
        s.insert(1, "n", len(d))
        out.append(s)
    res = pd.concat(out, ignore_index=True) if out else pd.DataFrame()
    if not res.empty and "p_vs_ref" in res.columns:
        res["q_vs_ref"] = benjamini_hochberg(res["p_vs_ref"].to_numpy(float))
    return res


def fdr_table(df: pd.DataFrame, scores: list[str], ref: str | None = None,
              strata: tuple[str, ...] = GC_STRATA, alpha: float = 0.05) -> pd.DataFrame:
    """Benjamini-Hochberg FDR summary across elements, scores, and GC strata.

    Reports per-(stratum, score) counts of elements passing raw p < alpha,
    within-score BH FDR (21 elements), and global BH FDR across all
    (stratum, score, element) tests. If `ref` is given, includes paired
    Wilcoxon p-values and BH-adjusted q-values vs `ref`.
    """
    records = []
    pe_frames = []
    for st in strata:
        d = gc_stratum(df, st).reset_index(drop=True)
        if d.empty or d.Element.nunique() < 2:
            continue
        base = per_element(d, ref).set_index("Element") if ref else None
        for sc in scores:
            pe = per_element(d, sc)
            pe["stratum"] = st
            pe["score"] = sc
            pe_frames.append(pe)
            row = {
                "stratum": st,
                "score": sc,
                "n_elements": int(pe["auroc"].notna().sum()),
                "n_auroc_p_lt_05": int((pe["auroc_pval"] < alpha).sum()),
                "n_auroc_fdr_within": int((pe["auroc_qval"] < alpha).sum()),
                "n_spearman_p_lt_05": int((pe["spearman_pval"] < alpha).sum()),
                "n_spearman_fdr_within": int((pe["spearman_qval"] < alpha).sum()),
            }
            if base is not None:
                pe_idx = pe.set_index("Element")
                row["p_vs_ref"] = np.nan if sc == ref else _wilcoxon_pval((pe_idx.auroc - base.auroc).to_numpy())
            records.append(row)

    out = pd.DataFrame(records)
    if out.empty:
        return out

    all_pe = pd.concat(pe_frames, ignore_index=True)
    all_pe["auroc_qval_global"] = benjamini_hochberg(all_pe["auroc_pval"].to_numpy(float))
    all_pe["spearman_qval_global"] = benjamini_hochberg(all_pe["spearman_pval"].to_numpy(float))
    glob = all_pe.groupby(["stratum", "score"], sort=False).agg(
        n_auroc_fdr_global=("auroc_qval_global", lambda s: int((s < alpha).sum())),
        n_spearman_fdr_global=("spearman_qval_global", lambda s: int((s < alpha).sum())),
    ).reset_index()
    out = out.merge(glob, on=["stratum", "score"], how="left")

    if "p_vs_ref" in out.columns:
        out["q_vs_ref"] = benjamini_hochberg(out["p_vs_ref"].to_numpy(float))
    return out


def decomposition_shares(df: pd.DataFrame) -> pd.DataFrame:
    """Median over elements of each k-level's share of the total absolute score.

    A pure composition counter puts its whole score in part_mono and part_di. A
    model that has learned positional grammar puts a visible share in
    part_order. One row per GC stratum.
    """
    from .decompose import PART_COLUMNS, explained_fraction

    rows = []
    for st in GC_STRATA:
        d = gc_stratum(df, st)
        if d.empty:
            continue
        per = [explained_fraction({c: g[c].to_numpy() for c in PART_COLUMNS})
               for _, g in d.groupby("Element")]
        row = {"stratum": st, "n_elements": len(per)}
        for c in PART_COLUMNS:
            # an element whose scores are all exactly zero has no shares to
            # report (a pure composition model on GC-preserving variants)
            vals = [p[c] for p in per if not np.isnan(p[c])]
            row[c] = float(np.median(vals)) if vals else float("nan")
        rows.append(row)
    return pd.DataFrame(rows)


def gc_ratio(df: pd.DataFrame, score: str) -> float:
    """Median over elements of median|score| on GC-changing / GC-preserving SNVs."""
    r = []
    for _, g in df.groupby("Element"):
        a = g.loc[g.gc_change != 0, score].abs().median()
        b = g.loc[g.gc_change == 0, score].abs().median()
        if b > 0:
            r.append(a / b)
    return float(np.median(r))


def precision_at_top(df: pd.DataFrame, score: str, accept: np.ndarray | None = None,
                     frac: float = 0.10) -> float:
    """Within each element: among accepted variants with a definite label, the
    fraction of the top `frac` by |score| that are functional. Median over elements."""
    vals = []
    acc = np.ones(len(df), bool) if accept is None else accept
    d = df.assign(_acc=acc)
    for _, g in d.groupby("Element"):
        g = g[(g._acc) & (g.functional >= 0)]
        if len(g) < 20:
            continue
        k = max(1, int(round(frac * len(g))))
        top = g.reindex(g[score].abs().sort_values(ascending=False).index[:k])
        vals.append(top.functional.mean())
    return float(np.median(vals))


def risk_coverage(df: pd.DataFrame, score: str, conf: str, grid=None) -> pd.DataFrame:
    """Abstain on the least-confident variants (by |conf|) and track precision@10%."""
    df = df.reset_index(drop=True)
    grid = grid if grid is not None else np.linspace(0, 0.8, 9)
    out = []
    for q in grid:
        acc = np.ones(len(df), bool)
        for e, g in df.groupby("Element"):
            thr = g[conf].abs().quantile(q)
            acc[g.index] = g[conf].abs().to_numpy() >= thr if q > 0 else True
        out.append({"abstain_frac": q, "coverage": acc.mean(),
                    "precision_top10": precision_at_top(df, score, acc)})
    return pd.DataFrame(out)


def p11_composition_vs_gain(
    df: pd.DataFrame,
    score: str = "nullcal",
    ref: str = "raw",
    strata: tuple[str, ...] = GC_STRATA,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Pre-registered P11: test across elements whether per-element composition
    share (1 - part_order) predicts where calibration helps (d_auroc = score - ref).

    Returns (per_element_df, summary_df). P11 expects Spearman rho(part_order, d_auroc)
    <= -0.3 across the 21 elements (equivalently rho(comp_share, d_auroc) >= +0.3).
    """
    from .decompose import PART_COLUMNS, explained_fraction

    el_rows = []
    sum_rows = []
    for st in strata:
        d = gc_stratum(df, st).reset_index(drop=True)
        if d.empty or d.Element.nunique() < 2:
            continue
        pe_sc = per_element(d, score).set_index("Element")
        pe_rf = per_element(d, ref).set_index("Element")
        cur_rows = []
        for el, g in d.groupby("Element"):
            ef = explained_fraction({c: g[c].to_numpy() for c in PART_COLUMNS})
            comp_share = ef["part_mono"] + ef["part_di"] + ef["part_tri"]
            auc_sc = float(pe_sc.loc[el, "auroc"])
            auc_rf = float(pe_rf.loc[el, "auroc"])
            row = {
                "stratum": st,
                "Element": el,
                "n": len(g),
                "auroc_ref": auc_rf,
                "auroc_score": auc_sc,
                "d_auroc": auc_sc - auc_rf,
                "part_mono": ef["part_mono"],
                "part_di": ef["part_di"],
                "part_tri": ef["part_tri"],
                "part_order": ef["part_order"],
                "composition_share": comp_share,
            }
            cur_rows.append(row)
            el_rows.append(row)

        edf = pd.DataFrame(cur_rows).dropna(subset=["d_auroc", "part_order", "composition_share"])
        if len(edf) >= 3 and edf["part_order"].std() > 0 and edf["d_auroc"].std() > 0:
            sp_ord = spearmanr(edf["part_order"], edf["d_auroc"])
            sp_cmp = spearmanr(edf["composition_share"], edf["d_auroc"])
            rho_ord, p_ord = float(sp_ord.statistic), float(sp_ord.pvalue)
            rho_cmp, p_cmp = float(sp_cmp.statistic), float(sp_cmp.pvalue)
        else:
            rho_ord, p_ord, rho_cmp, p_cmp = np.nan, np.nan, np.nan, np.nan

        sum_rows.append({
            "stratum": st,
            "n_elements": int(len(edf)),
            "spearman_rho_order_vs_d": rho_ord,
            "spearman_pval_order": p_ord,
            "spearman_rho_comp_vs_d": rho_cmp,
            "spearman_pval_comp": p_cmp,
            "p11_pass": bool(np.isfinite(rho_ord) and rho_ord <= -0.3),
        })

    el_df = pd.DataFrame(el_rows)
    sum_df = pd.DataFrame(sum_rows)
    if not sum_df.empty:
        sum_df["spearman_qval_order"] = benjamini_hochberg(sum_df["spearman_pval_order"].to_numpy(float))
        sum_df["spearman_qval_comp"] = benjamini_hochberg(sum_df["spearman_pval_comp"].to_numpy(float))
    return el_df, sum_df


def decomposition_diagnostics(df: pd.DataFrame) -> pd.DataFrame:
    """Median across elements of covariance shares, sequential R^2, and sign cancellation."""
    from .decompose import PART_COLUMNS, variance_decomposition

    rows = []
    for st in GC_STRATA:
        d = gc_stratum(df, st)
        if d.empty:
            continue
        per = [variance_decomposition({c: g[c].to_numpy() for c in PART_COLUMNS})
               for _, g in d.groupby("Element")]
        row: dict[str, float | str | int] = {"stratum": st, "n_elements": len(per)}
        for k in per[0]:
            vals = [p[k] for p in per if not np.isnan(p[k])]
            row[k] = float(np.median(vals)) if vals else float("nan")
        rows.append(row)
    return pd.DataFrame(rows)


def abstention_comparison(df: pd.DataFrame) -> pd.DataFrame:
    """Isolate mean subtraction (nullcal_diff) from local shuffle std scaling (nullcal = diff / s_di).

    Evaluates nullcal, nullcal_diff, and raw at the coverage induced by |nullcal| >= 1.0
    (and at full coverage) on top-10% precision and AUROC.
    """
    if not {"raw", "nullcal", "nullcal_diff"}.issubset(df.columns):
        raise ValueError("df must contain raw, nullcal, and nullcal_diff columns")
    df = df.reset_index(drop=True)
    acc_z = df["nullcal"].abs().to_numpy() >= 1.0
    cov = float(acc_z.mean())

    def _match_mask(col: str) -> np.ndarray:
        mask = np.zeros(len(df), dtype=bool)
        for _, g in df.groupby("Element"):
            thr = g[col].abs().quantile(1.0 - cov)
            mask[g.index] = g[col].abs().to_numpy() >= thr
        return mask

    rows = []
    for score_col, mask_name, acc in [
        ("raw", "full", np.ones(len(df), dtype=bool)),
        ("nullcal_diff", "full", np.ones(len(df), dtype=bool)),
        ("nullcal", "full", np.ones(len(df), dtype=bool)),
        ("raw", "matched_by_|raw|", _match_mask("raw")),
        ("nullcal_diff", "matched_by_|nullcal_diff|", _match_mask("nullcal_diff")),
        ("nullcal_diff", "matched_by_|z|>=1", acc_z),
        ("nullcal", "matched_by_|z|>=1", acc_z),
    ]:
        pe = per_element(df[acc].copy(), score_col)
        rows.append({
            "score": score_col,
            "selection": mask_name,
            "coverage": float(acc.mean()),
            "precision_top10": precision_at_top(df, score_col, acc),
            "median_auroc": float(pe["auroc"].median()),
            "median_auprc": float(pe["auprc"].median()),
        })
    return pd.DataFrame(rows)


def regulatory_class_summary(df: pd.DataFrame) -> pd.DataFrame:
    """Stratify decomposition shares and AUROC by regulatory class (promoter vs enhancer)."""
    from .data import ELEMENT_METADATA
    from .decompose import PART_COLUMNS, explained_fraction, variance_decomposition

    rows = []
    pe_raw = per_element(df, "raw").set_index("Element")
    pe_nc = per_element(df, "nullcal").set_index("Element") if "nullcal" in df.columns else None
    for el, g in df.groupby("Element"):
        reg_type, _, _, _, cell_line = ELEMENT_METADATA.get(el, ("unknown", "", 0, 0, "unknown"))
        ef = explained_fraction({c: g[c].to_numpy() for c in PART_COLUMNS})
        vd = variance_decomposition({c: g[c].to_numpy() for c in PART_COLUMNS})
        rows.append({
            "Element": el,
            "reg_type": reg_type,
            "cell_line": cell_line,
            "n": len(g),
            "part_mono": ef["part_mono"],
            "part_di": ef["part_di"],
            "part_tri": ef["part_tri"],
            "part_order": ef["part_order"],
            "cov_share_part_order": vd["cov_share_part_order"],
            "seq_r2_part_order": vd["seq_r2_part_order"],
            "cancellation_ratio": vd["cancellation_ratio"],
            "auroc_raw": float(pe_raw.loc[el, "auroc"]),
            "auprc_raw": float(pe_raw.loc[el, "auprc"]),
            "auroc_nullcal": float(pe_nc.loc[el, "auroc"]) if pe_nc is not None else float("nan"),
            "auprc_nullcal": float(pe_nc.loc[el, "auprc"]) if pe_nc is not None else float("nan"),
        })
    return pd.DataFrame(rows)
