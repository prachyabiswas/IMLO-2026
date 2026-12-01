# Kaggle notebooks and run history

The GPU work for this project ran on Kaggle, not locally. This directory holds the
notebook cells so the runs can be reproduced, and records what each version did.

## Provenance of the files here

Kaggle notebooks are not files in a repository, so these `.py` files are transcriptions,
not exports. What that means in practice:

- The cell contents were read from the Kaggle editor. Lines that the editor clipped
  horizontally were completed from two independent sources: the run log's own echo of the
  command (`model=... kind=... K=... fixed_half_width=...`, the per-element progress lines)
  and the argument parser in `scripts/03_score_glm.py`.
- They are therefore **faithful recipes, verified against the run output**, rather than a
  byte-exact copy of what was typed. Anything here reproduces the runs; nothing here should
  be quoted as the literal notebook source.
- `--fp16` is a flag in `scripts/03_score_glm.py` and float32 is the default, so its
  presence or absence in a cell is what sets the precision of a run.

## Notebooks

| notebook | what it is | accelerator |
|---|---|---|
| `notebooka6dd48a6c3` | scoring: clone, build, run a model, evaluate | GPU T4 x2 |
| `notebookc50482d5ba` | evaluation only, taking the scoring notebook's output as input | CPU |

The second notebook exists because Kaggle will not attach a notebook's own output as its
own input. Re-evaluating a finished scoring run therefore needs a separate notebook, with
`notebooka6dd48a6c3` added under Input as a *notebook* source. Searching for it by name
does not find it; search by the full notebook URL.

## Run history

### `notebooka6dd48a6c3`

| version | what ran | wall clock | outcome |
|---|---|---|---|
| 1 | HyenaDNA, 21 elements, K=32, float32 | 16,055 s (4.46 h) | Successful. The primary HyenaDNA result. |
| 2 | Caduceus, both checkpoints | 4,568.6 s | **Failed.** `CaduceusForMaskedLM.tie_weights() got an unexpected keyword argument 'recompute_mapping'`. Fixed in commit `bc4b7c0`. |
| 3 | Caduceus-Ph and Caduceus-PS, 21 elements, K=32, **float16** | 37,696.4 s (10.47 h) | Scoring succeeded; `04_evaluate.py` then crashed on `ValueError: Input contains NaN`. Caduceus-Ph was 100% non-finite, Caduceus-PS 0%. |
| 4 | Caduceus-Ph, 3 elements (HBB, HBG1, TERT-HEK), K=32, **float32** | 5,034.3 s (1 h 23 m) | Successful. The precision diagnostic. See below. |

Measured per-element cost, using BCL11A (L = 600) as the common reference:

| model | readout | sequences per position | BCL11A | whole run |
|---|---|---|---|---|
| HyenaDNA | causal | (1+3K) x 4 x 2 = 776 | 18.5 min | 4.46 h |
| Caduceus-Ph | masked | (1+3K) x 2 = 194 | 12.9 min | 3.07 h |
| Caduceus-PS | masked, RC-equivariant | (1+3K) x 2 = 194 | 26.0 min | 6.17 h |

Work scales as the sum of squared element lengths. Caduceus-PS costs almost exactly twice
Caduceus-Ph, which is what reverse-complement equivariance by parameter sharing should
cost: the model carries both strands through the network.

Most of version 4's wall clock is not scoring. `causal-conv1d` and `mamba-ssm` build from
source with `--no-build-isolation` and took 4,320 s between them; the three elements scored
in 11 minutes total. Any Caduceus run pays that build cost first.

### `notebookc50482d5ba`

| version | what ran | outcome |
|---|---|---|
| 1 | `04_evaluate.py` over version 3's deltas, CPU only | Successful. Produced the Caduceus-PS numbers. |

### What version 4 established

Scored in float32, Caduceus-Ph produced **no non-finite values at all**:

```
--- caduceus_ph: non-finite score rate per column ---
raw=0.0000 strand=0.0000 mono_null=0.0000 random_shift=0.0000 nullcal=0.0000 tri_null=0.0000
```

against 1.0000 on every column in float16. Half precision caused the non-finite scores.

That does **not** make Caduceus-Ph usable, and the same run shows why. See
`predictions.md`, entry of 2026-12-01, and `results/PROVENANCE.md`.

## Reproducing a run

1. New notebook, accelerator GPU T4 x2, internet on.
2. Paste the cells from `01_score_gpu.py`, one cell per `# %% CELL` marker.
3. Set the model and elements in the scoring command.
4. Save Version and run. Allow about 75 minutes of build time before any Caduceus scoring
   starts.
5. To re-evaluate without rescoring, make a second notebook from `02_evaluate_cpu.py` and
   attach the scoring notebook as an Input.

`scripts/04_evaluate.py` echoes every result file under 64 kB verbatim between
`--- BEGIN <name> ---` and `--- END <name> ---` at the end of the log, so the small tables
can be recovered from the log alone without downloading the output.
