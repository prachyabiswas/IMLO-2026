# Experiment log

One entry per working session. Record what changed, why, what happened, and what it changed
about the next decision. The IMLO packet asks for exactly this, and the "story behind the
work" is 35 of the 100 points, so a thin log costs marks directly.

Template:

```
## YYYY-MM-DD — short title
Who: 
Changed: 
Why: 
Result: 
Decision: 
```

---

## 2026-11-28 — data prepared, topic locked

Who: Prachya, (partner)

Changed: Dropped the earlier measles data-quality topic and locked NullCal-gLM. Built the
synthetic probe suite (2,210 sequences, seed 2026). Downloaded the Kircher satMutMPRA data
(GRCh38, .tsv) and prepared it against hg38.

Why: The measles topic was too broad and the question not fundamental enough. NullCal-gLM
attaches to a specific, verified 2026 finding about gLM composition shortcuts, and the fix
is inference-only, so there is no training risk in the time available.

Result: 44,647 rows across 29 experiments and 21 regulatory elements. Every row maps to an
element and 100% of SNV reference alleles match the hg38 forward strand, so coordinates and
orientation are correct. SNVs split GC_loss 14,082 / GC_neutral 13,046 / GC_gain 12,042,
plus 5,477 deletions. Found that every GC-neutral SNV is a transversion, so GC class is
confounded with substitution type.

Decision: Restrict the primary contrast to transversions, so GC change is not confounded
with transition/transversion. Choose one primary experiment per element before looking at
any result and record it in `predictions.md`.

---

## Next entry
