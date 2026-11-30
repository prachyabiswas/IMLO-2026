"""Per-element metrics, element-level bootstrap, and abstention curves."""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score


def _tiebreak(x: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    return x + rng.uniform(0, 1e-9, size=len(x))


def per_element(df: pd.DataFrame, score: str, seed: int = 0) -> pd.DataFrame:
    """AUROC (functional vs non-functional, ranking by |score|) and Spearman of
    |score| with |effect|, one row per element."""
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
        auc = roc_auc_score(lab[m], s[m]) if 0 < lab[m].sum() < m.sum() else np.nan
        eff = g.effect.abs().to_numpy(float)
        f = ok & np.isfinite(eff)
        rho = spearmanr(s[f], eff[f]).statistic if f.sum() > 2 else np.nan
        rows.append({"Element": e, "auroc": auc, "spearman_abs": rho, "n": len(g),
                     "n_func": int((lab == 1).sum()),
                     "n_bad": int((~ok).sum()), "frac_bad": float((~ok).mean())})
    return pd.DataFrame(rows)


def bootstrap_median(x: np.ndarray, n_boot: int = 2000, seed: int = 0) -> tuple[float, float, float]:
    x = np.asarray(x, float); x = x[~np.isnan(x)]
    rng = np.random.default_rng(seed)
    b = np.median(rng.choice(x, size=(n_boot, len(x)), replace=True), axis=1)
    return float(np.median(x)), float(np.quantile(b, 0.025)), float(np.quantile(b, 0.975))


def summarize(df: pd.DataFrame, scores: list[str], ref: str | None = None) -> pd.DataFrame:
    """Median per-element AUROC / Spearman with 95% element-bootstrap CI.
    If `ref` is given, also the paired median difference vs `ref`."""
    rows = []
    base = per_element(df, ref).set_index("Element") if ref else None
    for sc in scores:
        pe = per_element(df, sc).set_index("Element")
        a = bootstrap_median(pe.auroc); r = bootstrap_median(pe.spearman_abs)
        row = {"score": sc, "auroc": a[0], "auroc_lo": a[1], "auroc_hi": a[2],
               "spearman": r[0], "spearman_lo": r[1], "spearman_hi": r[2]}
        if base is not None:
            d = bootstrap_median((pe.auroc - base.auroc).to_numpy())
            row.update({"d_auroc": d[0], "d_lo": d[1], "d_hi": d[2],
                        "wins": int(((pe.auroc - base.auroc) > 0).sum())})
        rows.append(row)
    return pd.DataFrame(rows)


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
    pooled row is kept for reference and is not the headline.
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
    return pd.concat(out, ignore_index=True)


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
