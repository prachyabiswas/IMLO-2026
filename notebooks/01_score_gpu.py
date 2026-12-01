# Kaggle notebook `notebooka6dd48a6c3` -- GPU scoring.
#
# Accelerator: GPU T4 x2. Internet: on.
# Paste one cell per "# %% CELL" marker into a Kaggle notebook.
#
# See notebooks/README.md for how faithful this transcription is and what was
# verified against the run log rather than read off the editor.

# %% CELL 1 -- clone, check the GPUs, run the CPU tests
# The tests are cheap (about 4 s) and catch a broken clone before an hour of
# build time is spent. Do not skip them.

get_ipython().system('git clone -q https://github.com/prachyabiswas/IMLO-2026.git /kaggle/working/IMLO-2026')
get_ipython().run_line_magic('cd', '/kaggle/working/IMLO-2026')
get_ipython().system('nvidia-smi --query-gpu=name,memory.total --format=csv,noheader')
get_ipython().system('pip install -q einops')
get_ipython().system('python -m pytest -q tests')

# As typed in the notebook:
#
#   !git clone -q https://github.com/prachyabiswas/IMLO-2026.git /kaggle/working/IMLO-2026
#   %cd /kaggle/working/IMLO-2026
#   !nvidia-smi --query-gpu=name,memory.total --format=csv,noheader
#   !pip install -q einops
#   !python -m pytest -q tests


# %% CELL 2a -- HyenaDNA (version 1). No Mamba build needed.
#
#   !cd /kaggle/working/IMLO-2026 && python scripts/03_score_glm.py --model hyena --K 32
#   !cd /kaggle/working/IMLO-2026 && python scripts/04_evaluate.py
#
# 16,055 s (4.46 h) for 21 elements, 29,404 SNVs, float32.


# %% CELL 2b -- Caduceus (versions 3 and 4).
#
# causal-conv1d and mamba-ssm must build from source. --no-build-isolation is
# required; without it the mamba-ssm wheel build fails. MAX_JOBS=4 keeps the
# build inside Kaggle's memory limit. Budget about 75 minutes before any
# scoring starts.
#
# Omitting --fp16 selects float32, which is the default in 03_score_glm.py.
# Version 3 passed --fp16 and every Caduceus-Ph score came back non-finite;
# version 4 omitted it and none did.
#
#   !pip install -q causal-conv1d --no-build-isolation || echo CC1D_FAILED
#   !MAX_JOBS=4 pip install -q mamba-ssm --no-build-isolation || echo MAMBA_FAILED
#   !cd /kaggle/working/IMLO-2026 && python scripts/03_score_glm.py --model caduceus_ph --K 32 --elements HBB HBG1 TERT-HEK
#   !cd /kaggle/working/IMLO-2026 && python scripts/04_evaluate.py
#
# The element list is confirmed by the run log, which scored them in exactly
# this order:
#
#   [1/3] HBB (L=187) ...        HBB L=187 2.1 min
#   [2/3] HBG1 (L=274) ...       HBG1 L=274 4.7 min
#   [3/3] TERT-HEK (L=259) ...   TERT-HEK L=259 4.2 min
#
# For the full 21-element run, drop --elements entirely: it defaults to
# PRIMARY_ELEMENTS. Version 3 scored both checkpoints this way with --fp16:
#
#   !cd /kaggle/working/IMLO-2026 && python scripts/03_score_glm.py --model caduceus_ph --K 32 --fp16
#   !cd /kaggle/working/IMLO-2026 && python scripts/03_score_glm.py --model caduceus_ps --K 32 --fp16


# %% Options accepted by scripts/03_score_glm.py
#
#   --model     hyena | caduceus_ph | caduceus_ps | nt500   (required)
#   --K         shuffles per level, default 32
#   --elements  element names, default PRIMARY_ELEMENTS (all 21)
#   --batch     default 64
#   --fp16      flag; absent means float32
#   --device    default cuda
#   --seed      default 2026
