# Figures

This file maps every paper figure to its file and to the script that draws it. Two scripts
produce figures and they used to collide on `fig1_` and `fig2_`; the file names below are
historical and no longer track the paper's numbering, which is why this table exists.

| in the paper | file | script | needs |
|---|---|---|---|
| Fig. 1 | `fig4_auroc_overview.png` | `scripts/05_figures.py` | `glm_report.json` (draws composition rows without it) |
| Fig. 2 | `fig0_method_schematic.png` | `scripts/12_figure_schematic.py` | nothing (self-contained) |
| Fig. 3 | `fig1_decomposition.png` | `scripts/06_figure_decomposition.py` | committed data only |
| Fig. 4A | `fig3_paired_auroc.png` | `scripts/05_figures.py` | `per_element_auroc_<model>.tsv` |
| Fig. 4B | `figS2_gc_ratio.png` | `scripts/05_figures.py` | `glm_report.json` |
| Fig. 5 | `fig5_risk_coverage.png` | `scripts/05_figures.py` | `risk_coverage_<model>.tsv` |

Two more are produced and are **not** in the paper. They are kept because the scripts emit
them and they are useful for checking the analysis:

| file | script | what it shows |
|---|---|---|
| `fig2_order_share.png` | `scripts/06_figure_decomposition.py` | order share by GC stratum |
| `figS1_sort1_orientation.png` | `scripts/05_figures.py` | SORT1 forward vs reverse-cloned orientation |

```bash
python scripts/06_figure_decomposition.py   # the decomposition figures, seconds, no GPU
python scripts/12_figure_schematic.py       # the schematic
python scripts/05_figures.py                # the rest, as far as the inputs allow
```

Figure numbers are written literally in `paper/main.tex`, in both the captions and the prose.
Adding or removing one means renumbering the rest by hand and re-checking that every caption
still has a reference and every reference a caption.

## Sizing

Figures are sized to stay legible at 12 pt double spacing. If the paper runs long, cut words
or cut a whole figure; do not shrink the surviving ones. An earlier draft was squeezed until
the decomposition bars could not be read.

## The trap to avoid

`glm_report.json`, `per_element_auroc_<model>.tsv` and `risk_coverage_<model>.tsv` are
committed, and they are the **21-element** HyenaDNA and Caduceus-PS runs, so every
paper figure regenerates from a clean checkout with no scoring run.

Run `scripts/05_figures.py` and `scripts/12_figure_schematic.py` before shipping a
build and check `git status figures/`. On the machine that last wrote a figure the
output is byte-identical and the status comes back clean; that is the strong form of
the check, and it is what caught three figures that had been built from an older
`results/` and were still sitting in a release zip.

Across machines, expect `fig0_method_schematic.png` and `fig5_risk_coverage.png` to
differ by a few pixels of canvas width even on matplotlib 3.11.2. Both place text
through `fig.legend` or `tight_layout`, so the available fonts decide the final
figure size; the other four are byte-identical anywhere. A width change in those two
alone is the harmless case. **A change in any other figure, or a change in the plotted
values, is not** — that means the working tree did not come from `results/`, and a PDF
built from it does not trace to a committed artifact.

These three files come out of `scripts/04_evaluate.py` on a scoring run's deltas, so
overwriting them with a different run silently changes every figure.

A `glm_report.json` also exists in the log of the Caduceus-Ph float32 diagnostic, which
covered **3 elements** and whose scores are degenerate. Copying that file into `results/`
would produce figures that look entirely reasonable and mean nothing.

`05_figures.py` refuses any model in `glm_report.json` with fewer than 21 elements and says
so on stdout. Do not disable that check to make a figure appear.

## Style

Serif, no top or right spine, 300 dpi, no emoji, no 3D, no chart junk. Match
`scripts/06_figure_decomposition.py`, which is the reference.
