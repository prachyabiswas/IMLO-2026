# Figures

Two scripts draw figures and they used to collide: both wrote a `fig1_` and a `fig2_`.
They no longer do. This file is the single place that maps a paper figure to its file and
to the script that produces it.

| paper | file | script | needs |
|---|---|---|---|
| Schematic | `fig0_method_schematic.png` | `scripts/12_figure_schematic.py` | nothing (self-contained) |
| Figure 1 | `fig1_decomposition.png` | `scripts/06_figure_decomposition.py` | committed data only |
| Figure 2 | `fig2_order_share.png` | `scripts/06_figure_decomposition.py` | committed data only |
| Figure 3 | `fig3_paired_auroc.png` | `scripts/05_figures.py` | `per_element_auroc_<model>.tsv` |
| Figure 4 | `fig4_auroc_overview.png` | `scripts/05_figures.py` | `glm_report.json` (also draws without it, composition rows only) |
| Figure 5 | `fig5_risk_coverage.png` | `scripts/05_figures.py` | `risk_coverage_<model>.tsv` |
| Supplementary 1 | `figS1_sort1_orientation.png` | `scripts/05_figures.py` | committed data only |
| Supplementary 2 | `figS2_gc_ratio.png` | `scripts/05_figures.py` | `glm_report.json` |

```bash
python scripts/06_figure_decomposition.py   # Figures 1 and 2, seconds, no GPU
python scripts/05_figures.py                # the rest, as far as the inputs allow
```

## The trap to avoid

`glm_report.json`, `per_element_auroc_<model>.tsv` and `risk_coverage_<model>.tsv` are
**not committed**. They come out of `scripts/04_evaluate.py` on a scoring run's deltas, and
the ones the paper needs are from the **21-element** HyenaDNA and Caduceus-PS runs.

A `glm_report.json` also exists in the log of the Caduceus-Ph float32 diagnostic, which
covered **3 elements** and whose scores are degenerate. Copying that file into `results/`
would produce figures that look entirely reasonable and mean nothing.

`05_figures.py` now refuses any model in `glm_report.json` with fewer than 21 elements and
says so on stdout. Do not disable that check to make a figure appear.

## Style

Serif, no top or right spine, 300 dpi, no emoji, no 3D, no chart junk. Match
`scripts/06_figure_decomposition.py`, which is the reference.
