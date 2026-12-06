@echo off
REM Compiles the paper. Must be run from the folder that holds main.tex,
REM with the figures folder beside it. Runs pdflatex twice on purpose:
REM the second pass is what places the figures and the cross-references.
cd /d "%~dp0"
if not exist "figures\fig0_method_schematic.png" (
  echo.
  echo ERROR: the figures folder is missing or incomplete.
  echo Extract the WHOLE zip, keeping main.tex and figures\ together.
  echo Compiling without it prints the file names instead of the pictures
  echo and pushes the body from 10 pages to 12.
  echo.
  pause
  exit /b 1
)
pdflatex -interaction=nonstopmode main.tex
pdflatex -interaction=nonstopmode main.tex
echo.
echo Done. Open main.pdf: it should be 13 pages, body 1-10, Works Cited 11-13.
pause
