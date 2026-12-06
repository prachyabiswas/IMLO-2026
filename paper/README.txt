READ THIS FIRST
---------------
Extract the WHOLE zip and keep main.tex and the figures folder together.
Compiling main.tex on its own does NOT fail with an error: it prints the
figure file names as text instead of drawing the pictures, and the body
grows from 10 pages to 12. If you see "fig0_method_schematic.png" as
words in the PDF, that is what happened.

Quickest route: double-click build.bat (Windows) or run ./build.sh.
It checks the figures are there and runs pdflatex twice for you.

NullCal-gLM - IMLO Fall 2026 paper source
=========================================

Contents
--------
  main.tex          the paper
  figures/          the six PNGs it includes
  IMLO_Report.pdf   the compiled paper, for comparison

Compiling
---------
  pdflatex main.tex
  pdflatex main.tex          <- run it twice

The second pass is what places the figures and resolves cross-references.
A single pass will look wrong; that is normal, not an error.

Requires: pdflatex with mathptmx, geometry, setspace, fancyhdr, graphicx,
booktabs, amsmath, float, caption and hyperref. A full MiKTeX or TeX Live
install has all of them.

On Overleaf: upload main.tex and the figures folder, keep the folder name
"figures", set the main document to main.tex, and compile.

Figures
-------
  fig4_auroc_overview.png       Fig. 1   AUROC overview against chance and ceiling
  fig0_method_schematic.png     Fig. 2   method and nested decomposition
  fig1_decomposition.png        Fig. 3   median per-element shares
  fig3_paired_auroc.png         Fig. 4A  paired element-level AUROC shifts
  figS2_gc_ratio.png            Fig. 4B  GC magnitude ratio before and after
  fig5_risk_coverage.png        Fig. 5   risk-coverage curve

Fig. 4 is one float with two panels, so fig3_paired_auroc.png and
figS2_gc_ratio.png have to stay together. Figure numbers are written
literally in the captions and in the prose, so removing one means
renumbering the rest by hand.

Page limit
----------
Body is 10 pages including the AI-use note, which is the limit; Works Cited
runs from page 11 to page 13; 13 pages in total. The limit covers figures,
tables and the AI-use note - Works Cited is the only exception. If you add
text, something else has to come out. Do not shrink the type, the margins or
the line spacing to make room: 12 pt Times New Roman, 1 inch margins and
double spacing are required, and the paper is set up that way already.

Every float except Fig. 1 uses [htbp] rather than [H], and the preamble
relaxes \textfraction, \topfraction, \bottomfraction and \floatpagefraction.
This is deliberate. Pinning the floats with [H] under the default fractions
strands most of page 9 (about ninety words on it) and pushes the body to
11 pages.
