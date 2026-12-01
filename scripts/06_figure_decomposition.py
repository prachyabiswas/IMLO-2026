"""Headline figure: the k-level decomposition of the gLM variant score.

Runs from committed data only -- results/decomposition_*.tsv -- so it needs no
scoring run and no glm_report.json. This is the figure the paper leads with.

The four shares are MEDIANS across the 21 elements of each level's share of the
total absolute score. Medians of ratios do not have to sum to one, and these do
not (see results/PROVENANCE.md). The bars are therefore drawn to their true
sum and stop short of 1.0; the shortfall is real and is annotated, not hidden.

Usage: python scripts/06_figure_decomposition.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
RES, FIG = ROOT / "results", ROOT / "figures"
FIG.mkdir(exist_ok=True)

INK, INK2 = "#191919", "#666666"
# One ramp for the three composition levels, a contrasting hue for the remainder.
LEVEL_COLORS = {
    "part_mono": "#c6dbf0",
    "part_di": "#7fb3de",
    "part_tri": "#3b7fc4",
    "part_order": "#f47230",
}
LEVEL_LABELS = {
    "part_mono": "Mononucleotide",
    "part_di": "+ Dinucleotide",
    "part_tri": "+ Trinucleotide",
    "part_order": "Order and position",
}
LEVELS = ["part_mono", "part_di", "part_tri", "part_order"]

MODELS = [("hyena", "HyenaDNA"), ("caduceus_ps", "Caduceus-PS")]
STRATA = [("all", "All SNVs"), ("gc_preserving", "GC-preserving"), ("gc_changing", "GC-changing")]

plt.rcParams.update({
    "font.family": "serif", "font.serif": ["Times New Roman", "DejaVu Serif"],
    "font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
    "ytick.color": INK2, "savefig.dpi": 300, "savefig.bbox": "tight",
})


def load() -> dict[str, pd.DataFrame]:
    out = {}
    for key, _ in MODELS:
        path = RES / f"decomposition_{key}.tsv"
        if path.exists():
            out[key] = pd.read_csv(path, sep="\t").set_index("stratum")
    if not out:
        raise SystemExit("no decomposition_*.tsv in results/ -- nothing to draw")
    return out


def main() -> None:
    data = load()
    models = [(k, n) for k, n in MODELS if k in data]

    width = 0.34
    fig, ax = plt.subplots(figsize=(6.6, 3.6))
    x = np.arange(len(STRATA), dtype=float)

    for mi, (key, name) in enumerate(models):
        df = data[key]
        offset = (mi - (len(models) - 1) / 2) * width
        bottoms = np.zeros(len(STRATA))
        for level in LEVELS:
            vals = np.array([df.loc[s, level] for s, _ in STRATA], dtype=float)
            ax.bar(x + offset, vals, width - 0.03, bottom=bottoms,
                   color=LEVEL_COLORS[level], edgecolor="white", linewidth=0.6,
                   label=LEVEL_LABELS[level] if mi == 0 else None)
            bottoms += vals
        # The order share is the number the paper argues about: label it in place.
        for xi, (s, _) in enumerate(STRATA):
            order = float(df.loc[s, "part_order"])
            total = float(sum(df.loc[s, lv] for lv in LEVELS))
            ax.text(x[xi] + offset, total - order / 2, f"{order:.3f}",
                    ha="center", va="center", fontsize=8.5, color="white", weight="bold")
            ax.text(x[xi] + offset, 0.02, name, ha="center", va="bottom",
                    fontsize=8, color=INK, rotation=90)

    ax.axhline(1.0, color=INK2, lw=1, ls=":")
    ax.text(-0.42, 1.012, "medians of per-element ratios; they need not sum to 1",
            ha="left", va="bottom", fontsize=7.5, color=INK2, style="italic")
    ax.set_xticks(x, [label for _, label in STRATA])
    ax.set_ylabel("Median per-element share of $|$score$|$")
    ax.set_ylim(0, 1.09)
    ax.legend(frameon=False, fontsize=8.5, ncol=4, loc="lower center",
              bbox_to_anchor=(0.5, -0.26), columnspacing=1.2, handlelength=1.2)
    out = FIG / "fig1_decomposition.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"wrote {out.relative_to(ROOT)}")

    # A second panel the paper needs: the renormalised order share, which is the
    # quantity that is comparable across models because it divides out the
    # median-shortfall above.
    fig, ax = plt.subplots(figsize=(4.0, 2.9))
    for mi, (key, name) in enumerate(models):
        df = data[key]
        vals = []
        for s, _ in STRATA:
            order = float(df.loc[s, "part_order"])
            total = float(sum(df.loc[s, lv] for lv in LEVELS))
            vals.append(order / total)
        offset = (mi - (len(models) - 1) / 2) * width
        ax.bar(x + offset, vals, width - 0.03,
               color=LEVEL_COLORS["part_order"] if mi == 0 else LEVEL_COLORS["part_tri"],
               label=name)
        for xi, v in zip(x + offset, vals):
            ax.text(xi, v + 0.006, f"{v:.3f}", ha="center", fontsize=8, color=INK)
    ax.set_xticks(x, [label for _, label in STRATA])
    ax.set_ylabel("Order share, renormalised")
    ax.set_ylim(0, max(0.33, ax.get_ylim()[1]))
    ax.legend(frameon=False, fontsize=8.5)
    out = FIG / "fig2_order_share.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"wrote {out.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
