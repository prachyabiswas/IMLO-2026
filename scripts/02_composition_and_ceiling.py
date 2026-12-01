"""Step 2 (CPU, no gLM): composition-only baselines, experimental ceiling from
replicate measurements, and the SORT1 forward-vs-flipped orientation test.

Usage: python scripts/02_composition_and_ceiling.py
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from nullcal.composition import composition_scores  # noqa: E402
from nullcal.data import ORIENTATION_PAIR, PRIMARY_ELEMENTS, REPLICATE_PAIRS, read_fasta  # noqa: E402
from nullcal.evaluate import bootstrap_median, fdr_table, per_element, summarize  # noqa: E402

out = ROOT / "results"
seqs = read_fasta(ROOT / "data" / "elements.fa")
snv = pd.read_csv(ROOT / "data" / "variants.tsv", sep="\t")
prim = snv[snv.Element.isin(PRIMARY_ELEMENTS)].reset_index(drop=True)

# 1. composition-only baselines -------------------------------------------
comp = composition_scores(prim, seqs)
comp.to_csv(out / "composition_scores.tsv", sep="\t", index=False)
cols = ["comp_gc", "comp_cpg", "comp_markov0", "comp_markov1", "comp_markov2"]
s = summarize(comp, cols)
s.to_csv(out / "composition_summary.tsv", sep="\t", index=False)
comp_fdr = fdr_table(comp, cols)
comp_fdr.to_csv(out / "composition_fdr.tsv", sep="\t", index=False)
print("Composition-only baselines (median per-element AUROC [95% CI], Spearman):")
print(s.round(3).to_string(index=False))
print("\nComposition baselines BH FDR (q < 0.05 across elements / strata):")
print(comp_fdr.to_string(index=False))

# 2. How often are functional variants GC-changing? -----------------------
tab = (prim[prim.functional >= 0].assign(gcchg=lambda d: d.gc_change != 0)
       .groupby("gcchg").functional.mean())
print("\nP(functional | GC-preserving) = %.3f   P(functional | GC-changing) = %.3f" % (tab[False], tab[True]))
eff = prim.groupby(prim.gc_change != 0).effect.apply(lambda x: x.abs().median())
print("median |effect|: GC-preserving %.3f  GC-changing %.3f" % (eff[False], eff[True]))

# 3. Experimental ceiling: agreement between repeated measurements --------
def pair_rho(a, b, flip=False):
    A = snv[snv.Element == a].set_index(["Pos", "Alt"]).effect
    B = snv[snv.Element == b].set_index(["Pos", "Alt"]).effect
    j = A.index.intersection(B.index)
    return spearmanr(A[j], B[j]).statistic, spearmanr(A[j].abs(), B[j].abs()).statistic, len(j)

rep = [dict(zip(["a", "b", "rho_signed", "rho_abs", "n"], [a, b, *pair_rho(a, b)])) for a, b in REPLICATE_PAIRS]
rep = pd.DataFrame(rep)
print("\nReplicate / condition agreement (Spearman of effects on shared SNVs):")
print(rep.round(3).to_string(index=False))

# AUROC a perfect copy of the replicate would reach (ceiling for |score| ranking)
ceil = []
for a, b in REPLICATE_PAIRS[:4]:
    A = snv[snv.Element == a].set_index(["Pos", "Alt"])
    B = snv[snv.Element == b].set_index(["Pos", "Alt"])
    j = A.index.intersection(B.index)
    d = A.loc[j, ["functional", "effect"]].assign(Element=a, score=B.loc[j, "effect"].to_numpy()).reset_index()
    ceil.append(per_element(d, "score").assign(predictor=b))
ceil = pd.concat(ceil)
print("\nReplicate-as-predictor AUROC (ceiling):")
print(ceil[["Element", "predictor", "auroc", "spearman_abs"]].round(3).to_string(index=False))

# 4. Orientation: SORT1 forward vs the same element cloned reverse --------
a, b = ORIENTATION_PAIR
r_signed, r_abs, n = pair_rho(a, b)
r_rep, r_rep_abs, _ = pair_rho("SORT1", "SORT1.2")
print(f"\nSORT1 forward vs flipped: rho={r_signed:.3f} (|.|: {r_abs:.3f}, n={n});"
      f" forward replicate rho={r_rep:.3f}")

json.dump({
    "n_primary_snv": int(len(prim)),
    "n_functional": int((prim.functional == 1).sum()),
    "n_nonfunctional": int((prim.functional == 0).sum()),
    "p_func_gc_preserving": float(tab[False]), "p_func_gc_changing": float(tab[True]),
    "median_abs_effect_gc_preserving": float(eff[False]), "median_abs_effect_gc_changing": float(eff[True]),
    "sort1_flip_rho": float(r_signed), "sort1_flip_rho_abs": float(r_abs), "sort1_flip_n": int(n),
    "sort1_replicate_rho": float(r_rep),
    "ceiling_auroc_median": float(np.median(ceil.auroc)),
}, open(out / "composition_and_ceiling.json", "w"), indent=2)
rep.to_csv(out / "replicate_agreement.tsv", sep="\t", index=False)
ceil.to_csv(out / "replicate_ceiling.tsv", sep="\t", index=False)
