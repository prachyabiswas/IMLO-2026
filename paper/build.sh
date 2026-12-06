#!/bin/sh
# Run from the folder holding main.tex, with figures/ beside it.
cd "$(dirname "$0")" || exit 1
if [ ! -f figures/fig0_method_schematic.png ]; then
  echo "ERROR: figures/ is missing or incomplete. Extract the whole zip."
  exit 1
fi
pdflatex -interaction=nonstopmode main.tex
pdflatex -interaction=nonstopmode main.tex
echo "Done. main.pdf should be 13 pages: body 1-10, Works Cited 11-13."
