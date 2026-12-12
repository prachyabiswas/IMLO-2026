"""Nested k-level decomposition of a variant score (Proposal 4).

Subtracting a dinucleotide-matched null tells you how much of a score survives
composition. It does not tell you *which* level of sequence statistics the rest
of the score came from. The nesting of the preserving sets does:

    {trinucleotide-preserving} subset of {dinucleotide-preserving}
                               subset of {mononucleotide-preserving}

Let Delta be the observed strand-averaged score change for a variant, and let
m1, m2, m3 be the mean score change over backgrounds that preserve
mononucleotide, dinucleotide and trinucleotide counts respectively. Writing

    Delta = m1 + (m2 - m1) + (m3 - m2) + (Delta - m3)

splits the score into four parts that sum back to Delta exactly:

    part_mono   m1            explained by base composition alone
    part_di     m2 - m1       added by dinucleotide structure
    part_tri    m3 - m2       added by trinucleotide structure
    part_order  Delta - m3    true positional information, beyond 3-mers

Each term is a difference of means over nested background sets, so each is
attributable to one level and the identity is arithmetic, not approximate.
`check_sums` asserts it on real output, and a unit test asserts it on the mock
scorer.

The claim this supports is stronger than "we subtracted a known control". It is
"we measured how far up the k-hierarchy a genomic language model's variant
scores are explained", which is a statement about what the model has learned.
"""
from __future__ import annotations

import numpy as np

LEVELS = ("mono", "di", "tri")
PART_COLUMNS = ("part_mono", "part_di", "part_tri", "part_order")


def level_slices(K: int) -> dict[str, slice]:
    """Where each level's backgrounds sit in the background axis of D.

    Layout is [reference, mono x K, di x K, tri x K].
    """
    return {
        "mono": slice(1, 1 + K),
        "di": slice(1 + K, 1 + 2 * K),
        "tri": slice(1 + 2 * K, 1 + 3 * K),
    }


def level_stats(sym: np.ndarray, K: int) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """Mean and sample standard deviation of the score change at each level.

    `sym` is the strand-averaged delta tensor, shape [L, 1+3K, 3].
    Returns {level: (mean, sd)} with each array shaped [L, 3].
    """
    out = {}
    for name, sl in level_slices(K).items():
        block = sym[:, sl]
        out[name] = (block.mean(1), block.std(1, ddof=1) + 1e-6)
    return out


def decompose(delta: np.ndarray, m1: np.ndarray, m2: np.ndarray,
              m3: np.ndarray) -> dict[str, np.ndarray]:
    """The four nested parts. They sum to `delta` by construction."""
    return {
        "part_mono": m1,
        "part_di": m2 - m1,
        "part_tri": m3 - m2,
        "part_order": delta - m3,
    }


def check_sums(delta: np.ndarray, parts: dict[str, np.ndarray],
               atol: float = 1e-5) -> None:
    """Raise if the parts do not reconstruct the observed delta."""
    total = sum(parts[c] for c in PART_COLUMNS)
    bad = np.abs(total - delta) > atol
    if bad.any():
        worst = np.nanmax(np.abs(total - delta))
        raise AssertionError(
            f"k-level decomposition does not sum to the observed delta for "
            f"{int(bad.sum())} of {bad.size} values (max error {worst:.3e})")


def explained_fraction(parts: dict[str, np.ndarray]) -> dict[str, float]:
    """Share of the total absolute score carried by each level.

    A model that is a pure composition counter puts everything in part_mono and
    part_di; a model that has learned positional grammar puts a visible share in
    part_order. This is the headline number of the decomposition figure.
    """
    mags = {c: float(np.nansum(np.abs(parts[c]))) for c in PART_COLUMNS}
    total = sum(mags.values())
    if total == 0:
        return {c: float("nan") for c in PART_COLUMNS}
    return {c: mags[c] / total for c in PART_COLUMNS}


def _ols_r2(y: np.ndarray, cols: list[np.ndarray]) -> float:
    """Centered OLS R^2 of `y` on `cols`, clipping numerical noise to [0, 1]."""
    yc = y - y.mean()
    tss = float(np.dot(yc, yc))
    if tss <= 0.0:
        return float("nan")
    X = np.column_stack([c - c.mean() for c in cols])
    beta, *_ = np.linalg.lstsq(X, yc, rcond=None)
    res = yc - X @ beta
    rss = float(np.dot(res, res))
    return float(np.clip(1.0 - rss / tss, 0.0, 1.0))


def variance_decomposition(parts: dict[str, np.ndarray]) -> dict[str, float]:
    """Exact variance (covariance share), nested sequential R^2, and sign-cancellation stats.

    Because Delta = sum_c part_c:
      - `cov_share_<c> = Cov(Delta, part_c) / Var(Delta)` sums to 1.0 identically
        (negative values flag destructive suppression across levels).
      - `seq_r2_<c>` splits Var(Delta) via nested OLS on cumulative sums
        m1, (m1, m2), (m1, m2, m3), giving non-negative shares summing to 1.0.
      - `cancellation_ratio = sum_c |part_c| / |Delta|` (>= 1.0; > 1 indicates
        cross-level sign cancellation).
      - `oppose_mono_order_frac`: fraction of variants with part_mono * part_order < 0.
    """
    raw_cols = {c: np.asarray(parts[c], dtype=float) for c in PART_COLUMNS}
    delta = sum(raw_cols[c] for c in PART_COLUMNS)
    ok = np.isfinite(delta)
    for arr in raw_cols.values():
        ok &= np.isfinite(arr)

    keys = (
        [f"cov_share_{c}" for c in PART_COLUMNS]
        + [f"seq_r2_{c}" for c in PART_COLUMNS]
        + ["cancellation_ratio", "oppose_mono_order_frac"]
    )
    if int(ok.sum()) < 3:
        return {k: float("nan") for k in keys}

    y = delta[ok]
    xs = {c: raw_cols[c][ok] for c in PART_COLUMNS}
    yc = y - y.mean()
    var_y = float(np.dot(yc, yc)) / len(y)
    if var_y <= 1e-24:
        return {k: float("nan") for k in keys}

    out: dict[str, float] = {}
    for c in PART_COLUMNS:
        xc = xs[c] - xs[c].mean()
        out[f"cov_share_{c}"] = float(np.dot(yc, xc) / (len(y) * var_y))

    m1 = xs["part_mono"]
    m2 = m1 + xs["part_di"]
    m3 = m2 + xs["part_tri"]
    r2_1 = _ols_r2(y, [m1])
    r2_2 = max(r2_1, _ols_r2(y, [m1, m2]))
    r2_3 = max(r2_2, _ols_r2(y, [m1, m2, m3]))
    out["seq_r2_part_mono"] = r2_1
    out["seq_r2_part_di"] = max(0.0, r2_2 - r2_1)
    out["seq_r2_part_tri"] = max(0.0, r2_3 - r2_2)
    out["seq_r2_part_order"] = max(0.0, 1.0 - r2_3)

    abs_delta_sum = float(np.abs(y).sum())
    l1_parts_sum = sum(float(np.abs(xs[c]).sum()) for c in PART_COLUMNS)
    out["cancellation_ratio"] = float(l1_parts_sum / abs_delta_sum) if abs_delta_sum > 0 else float("nan")
    out["oppose_mono_order_frac"] = float(np.mean((xs["part_mono"] * xs["part_order"]) < 0.0))
    return out
