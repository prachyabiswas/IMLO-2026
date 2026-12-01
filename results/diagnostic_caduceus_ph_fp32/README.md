# Caduceus-Ph, float32 diagnostic

**These are not results. They are a diagnostic on 3 elements, and they must never be
compared with the 21-element tables in the parent directory.**

Kaggle `notebooka6dd48a6c3` version 4, 2026-12-01. HBB, HBG1 and TERT-HEK; 2,160 SNVs;
K = 32; float32; 5,034.3 s wall clock, of which about 4,320 s was the `causal-conv1d` and
`mamba-ssm` build and about 11 minutes was scoring.

Values transcribed at full precision from the run log's verbatim echo
(`--- BEGIN <file> --- / --- END <file> ---`), which `scripts/04_evaluate.py` prints for
every result file under 64 kB.

## What it was for

Scored in float16, every Caduceus-Ph score was non-finite (1.0000 on all six columns)
while Caduceus-PS had none. Two explanations were open: an LM head that never receives
pretrained weights, or a float16 overflow in Ph's additive bidirectional path. The
diagnostic was to score Ph in float32 and count non-finite values.

## What it found: both, and the second one matters more

**1. Half precision caused the non-finite scores.** In float32 the rate is zero on every
column:

```
raw=0.0000 strand=0.0000 mono_null=0.0000 random_shift=0.0000 nullcal=0.0000 tri_null=0.0000
```

**2. The finite scores are degenerate, so Ph is still unusable.** Two things in this
directory say so, and neither appears for HyenaDNA or Caduceus-PS:

- In `per_element_auroc.tsv`, `mono_null`, `random_shift` and `nullcal` are **identical to
  every digit** on all three elements, and `tri_null` joins them on two of the three. Four
  corrections built from different shuffle levels cannot agree to sixteen decimal places
  unless their backgrounds are the same number. A random-shift control that exactly equals
  the dinucleotide correction is not a control at all.
- In `decomposition.tsv`, `part_di` is **exactly 0.0** and `part_mono` is 0.99989. That
  says the mononucleotide, dinucleotide and trinucleotide background means are the same
  value, so the model's masked marginal does not distinguish a sequence from its shuffles.

A model whose score is invariant to shuffling at every level is not reading the sequence.
That is what an LM head without pretrained weights would do, which was the first
hypothesis. The fp16 result hid it behind NaNs; fp32 exposed it.

Note that the decomposition rows are medians over **3** elements, so they can only land on
0, 0.5 or 1 when the per-element values are degenerate. The 0.0 / 0.5 / 1.0 pattern in the
GC strata is partly that coarseness and is not independent evidence. The exact 0.0 for
`part_di` on the pooled row, and the identical AUROCs, are.

## The decision this settles

Caduceus-Ph stays excluded, and a full 21-element float32 rerun is **not** worth the
roughly six GPU hours it would cost: the output would be finite and still meaningless.

The paper can now state the exclusion as a demonstrated property of the released
checkpoint rather than an unexplained failure, with the degeneracy as the evidence and the
precision finding as a secondary observation. `fwd_rc_spearman_raw` is -0.3974 here, as
expected: Ph is not reverse-complement equivariant, unlike PS, whose value is exactly 1.0.

`risk_coverage` and `glm_report.json` for this run are in the version 4 log. They are not
committed: abstention coverage is 0.00 and several fields are NaN, both downstream of the
degeneracy above, and `glm_report.json` as printed contains bare `NaN` tokens that are not
valid JSON.
