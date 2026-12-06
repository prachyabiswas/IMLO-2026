"""Step 5 (CPU): report figures. Draws whatever results exist; gLM figures are
skipped until scripts/04_evaluate.py has produced glm_report.json.

Usage: python scripts/05_figures.py
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from nullcal.data import ORIENTATION_PAIR  # noqa: E402

RES, FIG = ROOT / "results", ROOT / "figures"
FIG.mkdir(exist_ok=True)
BLUE, ORANGE, AQUA, GRAY, INK, INK2 = "#257de0", "#f47230", "#00b894", "#9c9c9c", "#191919", "#666666"
plt.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman", "DejaVu Serif"],
                     "font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "savefig.dpi": 300, "savefig.bbox": "tight"})
MODEL_NAMES = {"hyena": "HyenaDNA", "caduceus_ph": "Caduceus-Ph", "caduceus_ps": "Caduceus-PS"}
glm = json.load(open(RES / "glm_report.json")) if (RES / "glm_report.json").exists() else {}

# Refuse to plot a diagnostic run as if it were a result. The Caduceus-Ph float32
# diagnostic covered 3 elements and its scores are degenerate (see
# results/diagnostic_caduceus_ph_fp32/README.md); dropping its glm_report.json into
# results/ would otherwise draw perfectly plausible-looking figures from it.
N_PRIMARY = 21
_dropped = {m: r.get("n_elements") for m, r in glm.items() if r.get("n_elements", 0) < N_PRIMARY}
if _dropped:
    for m, n in _dropped.items():
        print(f"SKIPPING {m}: glm_report.json has n_elements={n}, expected {N_PRIMARY}. "
              f"This looks like a diagnostic run, not a result. Not plotting it.")
    glm = {m: r for m, r in glm.items() if m not in _dropped}

# Fig 1 (Paper Fig 4): AUROC of every score family against chance and the replicate ceiling
comp = pd.read_csv(RES / "composition_summary.tsv", sep="\t")
ceil = json.load(open(RES / "composition_and_ceiling.json"))["ceiling_auroc_median"]
label = {"comp_gc": "GC changed (yes/no)", "comp_cpg": "CpG gained or lost",
         "comp_markov0": "Base frequency", "comp_markov1": "1st-order Markov",
         "comp_markov2": "2nd-order Markov"}
rows = [(label[r.score], r.auroc, r.auroc_lo, r.auroc_hi, GRAY) for r in comp.itertuples()]

# Use glm_report.json when available; fall back to committed summary_by_gc_<model>.tsv
# (never fabricating CIs when only point estimates are committed).
for m_key in ("hyena", "caduceus_ps"):
    if m_key in glm:
        rep = glm[m_key]
        for sc, col in (("raw", ORANGE), ("nullcal", BLUE)):
            lo, hi = rep["auroc_ci"][sc]
            rows.append((f"{MODEL_NAMES.get(m_key, m_key)}: {'raw' if sc == 'raw' else 'NullCal'}",
                         rep["auroc"][sc], lo, hi, col))
        continue
    s_path = RES / f"summary_by_gc_{m_key}.tsv"
    if not s_path.exists():
        continue
    sgc = pd.read_csv(s_path, sep="\t")
    sub = sgc[sgc.stratum == "all"].set_index("score")
    for sc, col in (("raw", ORANGE), ("nullcal", BLUE)):
        if sc not in sub.index:
            continue
        v = float(sub.loc[sc, "auroc"])
        lo = float(sub.loc[sc, "auroc_lo"]) if "auroc_lo" in sub.columns else v
        hi = float(sub.loc[sc, "auroc_hi"]) if "auroc_hi" in sub.columns else v
        rows.append((f"{MODEL_NAMES.get(m_key, m_key)}: {'raw' if sc == 'raw' else 'NullCal'}",
                     v, lo, hi, col))

fig, ax = plt.subplots(figsize=(6.2, 0.32 * len(rows) + 1.0))
y = np.arange(len(rows))[::-1]
for yy, (n, v, lo, hi, c) in zip(y, rows):
    if hi > lo:
        ax.plot([lo, hi], [yy, yy], color=c, lw=2, solid_capstyle="round")
    ax.plot(v, yy, "o", ms=8, color=c, mec="white", mew=2)
ax.axvline(0.5, color=INK2, lw=1, ls=":")
ax.axvline(ceil, color=AQUA, lw=1.5)
ax.text(ceil, y.max() + 0.6, f"replicate ceiling {ceil:.2f}", color=INK, ha="right", fontsize=9)
ax.text(0.5, y.max() + 0.6, "chance", color=INK2, ha="left", fontsize=9)
ax.set_yticks(y, [r[0] for r in rows])
ax.set_xlabel("Median per-element AUROC, functional vs non-functional SNVs (95% CI over 21 elements)")
ax.set_xlim(0.4, 1.0)
fig.savefig(FIG / "fig4_auroc_overview.png"); plt.close(fig)

# Fig 2: SORT1 forward vs reverse-cloned element
snv = pd.read_csv(ROOT / "data" / "variants.tsv", sep="\t")
a, b = ORIENTATION_PAIR
A = snv[snv.Element == a].set_index(["Pos", "Alt"]).effect
B = snv[snv.Element == b].set_index(["Pos", "Alt"]).effect
j = A.index.intersection(B.index)
rho = json.load(open(RES / "composition_and_ceiling.json"))
fig, ax = plt.subplots(figsize=(3.4, 3.2))
ax.scatter(A[j], B[j], s=8, color=BLUE, alpha=0.35, lw=0)
lim = [min(A[j].min(), B[j].min()), max(A[j].max(), B[j].max())]
ax.plot(lim, lim, color=INK2, lw=1, ls=":")
ax.set_xlabel("Effect, forward orientation (log2)")
ax.set_ylabel("Effect, reversed orientation (log2)")
ax.set_title(f"SORT1 enhancer: Spearman {rho['sort1_flip_rho']:.2f}\n(replicate {rho['sort1_replicate_rho']:.2f})",
             fontsize=10, color=INK)
fig.savefig(FIG / "figS1_sort1_orientation.png"); plt.close(fig)

if glm:
    # Fig 3: GC shortcut ratio before and after calibration
    models = [m for m in glm if "gc_ratio" in glm[m]]
    if models:
        fig, ax = plt.subplots(figsize=(5.0, 2.8))
        w = 0.38
        x = np.arange(len(models))
        for k, (sc, col, nm) in enumerate((("raw", ORANGE, "Raw score"), ("nullcal", BLUE, "NullCal"))):
            v = [glm[m]["gc_ratio"][sc] for m in models]
            ax.bar(x + (k - 0.5) * w, v, w - 0.03, color=col, label=nm)
            for xx, vv in zip(x + (k - 0.5) * w, v):
                ax.text(xx, vv + 0.03, f"{vv:.2f}", ha="center", fontsize=8, color=INK)
        ax.axhline(1, color=INK2, lw=1, ls=":")
        ax.set_xticks(x, [MODEL_NAMES.get(m, m) for m in models])
        ax.set_ylabel("|score| ratio,\nGC-changing / GC-preserving")
        ax.legend(frameon=False, fontsize=9)
        fig.savefig(FIG / "figS2_gc_ratio.png"); plt.close(fig)

    # Fig 4: risk-coverage
    rc_models = [m for m in glm if (RES / f"risk_coverage_{m}.tsv").exists()]
    if rc_models:
        comp_meta = json.load(open(RES / "composition_and_ceiling.json"))
        base_rate = comp_meta["n_functional"] / (comp_meta["n_functional"] + comp_meta["n_nonfunctional"])
        fig, axs = plt.subplots(1, len(rc_models), figsize=(2.6 * len(rc_models), 2.75), sharey=True)
        axs = np.atleast_1d(axs)
        for idx, (ax, m) in enumerate(zip(axs, rc_models)):
            rc = pd.read_csv(RES / f"risk_coverage_{m}.tsv", sep="\t")
            for sc, col, nm in (("raw", ORANGE, "Raw"), ("nullcal", BLUE, "NullCal")):
                r = rc[rc.score == sc]
                ax.plot(r.coverage, r.precision_top10, "-o", color=col, ms=4, lw=2,
                        label=nm if idx == 0 else None)
            ax.axhline(base_rate, color=AQUA, lw=1.2, ls=":",
                       label=f"Random ({base_rate:.3f})" if idx == 0 else None)
            if "abstain_coverage" in glm[m]:
                cov = glm[m]["abstain_coverage"]
                p_nc = glm[m]["precision_top10_nullcal_accepted"]
                p_raw = glm[m]["precision_top10_raw_same_coverage"]
                ax.axvline(cov, color=INK2, lw=0.85, ls="--", alpha=0.6)
                ax.plot(cov, p_nc, "*", color=BLUE, ms=9, mec="white", mew=0.7, zorder=5,
                        label=r"$|z|\geq 1$" if idx == 0 else None)
                ax.plot(cov, p_raw, "*", color=ORANGE, ms=9, mec="white", mew=0.7, zorder=5)
                ax.text(cov - 0.02, 0.244, f"$|z|\\geq 1$ ({cov:.2f})", fontsize=7.2,
                        color=INK2, ha="left", va="top")
            ax.set_ylim(0.065, 0.252)
            ax.set_title(MODEL_NAMES.get(m, m), fontsize=10, pad=6)
            ax.set_xlabel("Coverage (fraction scored)")
            ax.invert_xaxis()
        axs[0].set_ylabel("Precision of top-10% calls")
        handles, labels = axs[0].get_legend_handles_labels()
        fig.legend(handles, labels, frameon=False, fontsize=8.0, ncol=4,
                   loc="upper center", bbox_to_anchor=(0.52, 1.03), columnspacing=1.1, handletextpad=0.4)
        fig.tight_layout(rect=[0, 0, 1, 0.92])
        fig.savefig(FIG / "fig5_risk_coverage.png"); plt.close(fig)

    # Fig 5: paired per-element AUROC
    pe_models = [m for m in glm if (RES / f"per_element_auroc_{m}.tsv").exists()]
    if pe_models:
        fig, axs = plt.subplots(1, len(pe_models), figsize=(2.4 * len(pe_models), 2.8), sharey=True)
        axs = np.atleast_1d(axs)
        for ax, m in zip(axs, pe_models):
            pe = pd.read_csv(RES / f"per_element_auroc_{m}.tsv", sep="\t")
            for r in pe.itertuples():
                ax.plot([0, 1], [r.raw, r.nullcal], color=BLUE if r.nullcal > r.raw else ORANGE, lw=1, alpha=0.7)
            ax.set_xticks([0, 1], ["Raw", "NullCal"])
            ax.set_title(MODEL_NAMES.get(m, m), fontsize=10)
            ax.axhline(0.5, color=INK2, lw=1, ls=":")
        axs[0].set_ylabel("Per-element AUROC")
        fig.savefig(FIG / "fig3_paired_auroc.png"); plt.close(fig)
print("figures:", sorted(p.name for p in FIG.glob("*.png")))
