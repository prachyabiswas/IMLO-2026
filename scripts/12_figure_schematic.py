"""Draw the NullCal method & nested k-level decomposition schematic (fig0_method_schematic.png).

Matches the style of `scripts/06_figure_decomposition.py`: serif font, 300 dpi,
same colour ramp, no chart junk. Depends on nothing external.

Usage: python scripts/12_figure_schematic.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "figures"
FIG.mkdir(exist_ok=True)

INK, INK2 = "#191919", "#666666"
MONO_C = "#c6dbf0"
DI_C = "#7fb3de"
TRI_C = "#3b7fc4"
ORDER_C = "#f47230"
WIN_C = "#e8f2fc"
BG_BOX = "#f8f9fa"

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "DejaVu Serif"],
    "font.size": 9.5,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
})


def _box(ax, x, y, w, h, fc="white", ec=INK2, lw=1.0, ls="-", r=0.02):
    p = FancyBboxPatch(
        (x, y), w, h,
        boxstyle=f"round,pad=0,rounding_size={r}",
        facecolor=fc, edgecolor=ec, linewidth=lw, linestyle=ls,
    )
    ax.add_patch(p)
    return p


def _arrow(ax, x0, y0, x1, y1, color=INK2):
    ax.annotate(
        "", xy=(x1, y1), xytext=(x0, y0),
        arrowprops=dict(arrowstyle="-|>,head_length=0.45,head_width=0.28",
                        color=color, lw=1.1),
    )


def draw_panel_a(ax) -> None:
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    ax.text(0.0, 0.97, "A. Composition cancellation via matched Euler shuffles",
            fontsize=10.5, fontweight="bold", color=INK, va="top")

    # 1. Observed sequence box
    _box(ax, 0.02, 0.71, 0.96, 0.19, fc=BG_BOX, ec="#cccccc", r=0.02)
    ax.text(0.05, 0.865, r"Observed sequence $x$ ($\mathrm{ref} \rightarrow \mathrm{alt}$ at site $i$)",
            fontsize=8.6, fontweight="bold", color=INK, va="center")
    # Sequence bar with fixed window [i-w, i+w]
    _box(ax, 0.085, 0.75, 0.30, 0.065, fc=DI_C, ec=INK, lw=0.8, r=0.01)
    _box(ax, 0.385, 0.75, 0.23, 0.065, fc=ORDER_C, ec=INK, lw=0.9, r=0.01)
    _box(ax, 0.615, 0.75, 0.335, 0.065, fc=DI_C, ec=INK, lw=0.8, r=0.01)
    ax.text(0.235, 0.782, "flank (shuffled)", ha="center", va="center", fontsize=7.5, color=INK)
    ax.text(0.50, 0.782, r"$[i{-}w,\;i{+}w]$ fixed", ha="center", va="center", fontsize=7.5,
            color="white", fontweight="bold")
    ax.text(0.782, 0.782, "flank (shuffled)", ha="center", va="center", fontsize=7.5, color=INK)

    # Arrow down to shuffles
    _arrow(ax, 0.50, 0.70, 0.50, 0.625)
    ax.text(0.52, 0.665, r"$K$ Euler-walk shuffles preserving $k$-let counts",
            fontsize=7.9, color=INK2, va="center", style="italic")

    # 2. Background ensemble box
    _box(ax, 0.02, 0.39, 0.96, 0.225, fc=BG_BOX, ec="#cccccc", r=0.02)
    ax.text(0.05, 0.58, r"Null ensemble $b_1 \ldots b_K$ (same $k$-let counts, shuffled flanks)",
            fontsize=8.1, fontweight="bold", color=INK, va="center")
    for idx, yy in enumerate((0.505, 0.455, 0.405)):
        _box(ax, 0.085, yy, 0.30, 0.036, fc=MONO_C, ec=INK2, lw=0.6, r=0.008)
        _box(ax, 0.385, yy, 0.23, 0.036, fc=ORDER_C, ec=INK2, lw=0.6, r=0.008)
        _box(ax, 0.615, yy, 0.335, 0.036, fc=MONO_C, ec=INK2, lw=0.6, r=0.008)
        lbl = f"$b_{idx + 1}$" if idx < 2 else r"$b_K$"
        ax.text(0.072, yy + 0.018, lbl, ha="right", va="center", fontsize=7.4, color=INK2)
    ax.text(0.50, 0.473, "fixed", ha="center", va="center", fontsize=7.0, color="white", fontweight="bold")

    # Arrow down to subtraction
    _arrow(ax, 0.50, 0.38, 0.50, 0.305)
    ax.text(0.52, 0.343, r"subtract null mean $m_k = \frac{1}{K}\sum_r \Delta(b_r)$",
            fontsize=7.8, color=INK2, va="center", style="italic")

    # 3. Cancellation equation / bars
    _box(ax, 0.02, 0.04, 0.96, 0.255, fc="white", ec=INK, lw=1.0, r=0.02)
    ax.text(0.045, 0.255, "Observed:", fontsize=8.4, color=INK, va="center", fontweight="bold")
    _box(ax, 0.21, 0.23, 0.44, 0.048, fc=TRI_C, ec=INK, lw=0.7, r=0.008)
    _box(ax, 0.655, 0.23, 0.25, 0.048, fc=ORDER_C, ec=INK, lw=0.7, r=0.008)
    ax.text(0.43, 0.254, r"$f$($k$-let counts)", ha="center", va="center", fontsize=7.8, color="white")
    ax.text(0.78, 0.254, r"$g(\mathrm{order})$", ha="center", va="center", fontsize=7.8, color="white", fontweight="bold")

    ax.text(0.045, 0.168, "Null mean:", fontsize=8.4, color=INK2, va="center", fontweight="bold")
    _box(ax, 0.21, 0.143, 0.44, 0.048, fc=TRI_C, ec=INK, lw=0.7, ls="--", r=0.008)
    ax.text(0.43, 0.167, r"$f$($k$-let counts) [cancels]", ha="center", va="center", fontsize=7.8, color="white")

    ax.plot([0.045, 0.95], [0.118, 0.118], color=INK2, lw=0.8)
    ax.text(0.045, 0.078, "NullCal:", fontsize=8.6, color=ORDER_C, va="center", fontweight="bold")
    _box(ax, 0.21, 0.054, 0.24, 0.048, fc=ORDER_C, ec=INK, lw=0.8, r=0.008)
    ax.text(0.33, 0.078, r"$g(\mathrm{order})$ residual", ha="center", va="center", fontsize=7.6,
            color="white", fontweight="bold")
    ax.text(0.468, 0.078, r"$z = (\Delta - m_{\mathrm{di}})/\mathrm{sd}_{\mathrm{di}}$  ($|z|<1$ abstain)",
            ha="left", va="center", fontsize=7.3, color=INK)


def draw_panel_b(ax) -> None:
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    ax.text(0.0, 0.97, r"B. Nested $k$-level decomposition (exact per-variant identity)",
            fontsize=10.5, fontweight="bold", color=INK, va="top")

    # Nesting callout
    _box(ax, 0.02, 0.74, 0.96, 0.16, fc=WIN_C, ec=TRI_C, lw=0.9, r=0.02)
    ax.text(0.50, 0.85, r"Preserving sets nest:   $S_{\mathrm{tri}} \subset S_{\mathrm{di}} \subset S_{\mathrm{mono}}$",
            ha="center", va="center", fontsize=8.8, fontweight="bold", color=INK)
    ax.text(0.50, 0.785, r"$m_1 = \mathbb{E}[\Delta \mid k{=}1] \qquad m_2 = \mathbb{E}[\Delta \mid k{=}2] \qquad m_3 = \mathbb{E}[\Delta \mid k{=}3]$",
            ha="center", va="center", fontsize=8.2, color=INK2)

    # Stacked exact identity column on left + annotations on right
    col_x, col_w = 0.08, 0.20
    segments = [
        (0.08, 0.22, MONO_C, INK, "part_mono", r"$\mathrm{part\_mono} = m_1$",
         r"$k{=}1$: base counts (A, C, G, T / GC content)"),
        (0.30, 0.18, DI_C, INK, "part_di", r"$\mathrm{part\_di} = m_2 - m_1$",
         r"$k{=}2$: dinucleotide bias (CpG, stacking)"),
        (0.48, 0.10, TRI_C, "white", "part_tri", r"$\mathrm{part\_tri} = m_3 - m_2$",
         r"$k{=}3$: trinucleotide / codon-like structure"),
        (0.58, 0.12, ORDER_C, "white", "part_order", r"$\mathrm{part\_order} = \Delta - m_3$",
         r"$k > 3$: genuine positional grammar (residual)"),
    ]
    for y0, h, fc, tc, box_lbl, eq_lbl, desc in segments:
        _box(ax, col_x, y0, col_w, h, fc=fc, ec="white", lw=1.0, r=0.01)
        ax.text(col_x + col_w / 2, y0 + h / 2, box_lbl,
                ha="center", va="center", fontsize=8.2, color=tc, fontweight="bold")
        _arrow(ax, col_x + col_w + 0.01, y0 + h / 2, col_x + col_w + 0.06, y0 + h / 2, color=INK2)
        ax.text(col_x + col_w + 0.075, y0 + h / 2 + 0.015, eq_lbl,
                ha="left", va="center", fontsize=8.3, fontweight="bold", color=INK)
        ax.text(col_x + col_w + 0.075, y0 + h / 2 - 0.022, desc,
                ha="left", va="center", fontsize=7.8, color=INK2)

    # Total bracket on far left
    ax.plot([0.05, 0.065, 0.065, 0.05], [0.08, 0.08, 0.70, 0.70], color=INK, lw=1.1)
    ax.text(0.032, 0.39, r"Observed  $\Delta$", rotation=90, ha="center", va="center",
            fontsize=9.0, fontweight="bold", color=INK)

    # Bottom exact identity footer
    _box(ax, 0.02, 0.01, 0.96, 0.05, fc=BG_BOX, ec="#cccccc", r=0.012)
    ax.text(0.50, 0.035, r"Identity (no fit):   $\Delta = \mathrm{part\_mono} + \mathrm{part\_di} + \mathrm{part\_tri} + \mathrm{part\_order}$",
            ha="center", va="center", fontsize=8.0, fontweight="bold", color=INK)


def main() -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.3),
                                   gridspec_kw={"wspace": 0.08})
    draw_panel_a(ax1)
    draw_panel_b(ax2)
    out = FIG / "fig0_method_schematic.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"wrote {out.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
