# Kaggle notebook `notebookc50482d5ba` -- evaluation only, no GPU.
#
# Accelerator: none. Internet: on.
# Input: notebook `notebooka6dd48a6c3` attached as a NOTEBOOK source.
#
# Why this notebook exists: Kaggle will not attach a notebook's own output as
# its own input, so a finished scoring run cannot be re-evaluated in place. A
# separate notebook can take it. When adding the input, search by the full
# notebook URL -- searching by name returns nothing.
#
# See notebooks/README.md for how faithful this transcription is.

# %% CELL 1 -- find the deltas inside the attached notebook output
#
#   !ls /kaggle/input/notebooks/prachyabiswas/notebooka6dd48a6c3
#   !find /kaggle/input -maxdepth 7 -type d -name deltas
#   !find /kaggle/input -maxdepth 7 -name "*.npy" | head -5
#
# Run this first. The path below depends on where the scoring notebook wrote
# its working directory, and confirming it beats guessing.


# %% CELL 2 -- clone, copy the deltas in, evaluate
#
#   !rm -rf /kaggle/working/IMLO-2026 && git clone -q https://github.com/prachyabiswas/IMLO-2026.git /kaggle/working/IMLO-2026
#   !mkdir -p /kaggle/working/IMLO-2026/results/deltas
#   !cp -r /kaggle/input/notebooks/prachyabiswas/notebooka6dd48a6c3/IMLO-2026/results/deltas/. /kaggle/working/IMLO-2026/results/deltas/
#   !ls /kaggle/working/IMLO-2026/results/deltas
#   !cd /kaggle/working/IMLO-2026 && python scripts/04_evaluate.py
#
# rm -rf first: a re-run of this cell onto an existing clone leaves a dirty
# tree and git clone refuses a non-empty target.
#
# 04_evaluate.py echoes every result file under 64 kB verbatim between
# BEGIN/END markers at the end of the log, so the tables can be recovered from
# the log without downloading the output.


# %% CELL 3 -- non-finite diagnostic over the raw score files
#
# Written as a file rather than run inline so it can be re-run after a change
# without re-executing the cell above.
#
#   %%writefile /kaggle/working/diag.py
#   import glob, numpy as np, pandas as pd
#   C = ['raw','strand','mono_null','random_shift','nullcal','tri_null']
#   for f in sorted(glob.glob('/kaggle/working/IMLO-2026/results/scores_*.tsv.gz')):
#       d = pd.read_csv(f, sep='\t')
#       print(f.split('/')[-1], len(d),
#             ' '.join('%s=%.4f' % (c, (~np.isfinite(d[c])).mean()) for c in C if c in d))
#
# This is the check that found Caduceus-Ph at 1.0000 non-finite on every
# column against Caduceus-PS at 0.0000, which is what sent the run to the
# float32 diagnostic in version 4 of the scoring notebook.
