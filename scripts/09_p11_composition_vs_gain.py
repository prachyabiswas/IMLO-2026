"""Step 9 (CPU): Test pre-registered P11 on existing scores_*.tsv.gz files.

Reads `results/scores_<model>.tsv.gz` (from `scripts/04_evaluate.py`) and checks
whether per-element composition share (1 - part_order) correlates positively with
calibration gain (d_auroc = nullcal - raw), or equivalently rho(part_order, d_auroc) <= -0.3.

Usage:
  python scripts/09_p11_composition_vs_gain.py
  python scripts/09_p11_composition_vs_gain.py --mock   (CPU verification check)
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from nullcal.data import PRIMARY_ELEMENTS, read_fasta  # noqa: E402
from nullcal.evaluate import p11_composition_vs_gain  # noqa: E402
from nullcal.nullcal import element_deltas, variant_scores  # noqa: E402
from nullcal.scorers import CompositionMockScorer  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mock", action="store_true",
                    help="Run CPU verification on CompositionMockScorer across 3 elements")
    args = ap.parse_args()

    res = ROOT / "results"
    if args.mock:
        seqs = read_fasta(ROOT / "data" / "elements.fa")
        snv = pd.read_csv(ROOT / "data" / "variants.tsv", sep="\t")
        parts = []
        for el in PRIMARY_ELEMENTS[:3]:
            g = snv[snv.Element == el].reset_index(drop=True)
            D = element_deltas(CompositionMockScorer(1.0), seqs[el], K=4, positions=range(len(seqs[el])))
            parts.append(variant_scores(g, D, K=4))
        df = pd.concat(parts, ignore_index=True)
        el_df, sum_df = p11_composition_vs_gain(df)
        print("P11 CPU mock verification:")
        print(sum_df.round(4).to_string(index=False))
        return

    score_files = sorted(res.glob("scores_*.tsv.gz"))
    if not score_files:
        print("No results/scores_*.tsv.gz found. Run scripts/04_evaluate.py with saved deltas first.")
        return

    for f in score_files:
        model = f.name.removeprefix("scores_").removesuffix(".tsv.gz")
        df = pd.read_csv(f, sep="\t")
        el_df, sum_df = p11_composition_vs_gain(df)
        el_df.to_csv(res / f"p11_elements_{model}.tsv", sep="\t", index=False)
        sum_df.to_csv(res / f"p11_summary_{model}.tsv", sep="\t", index=False)
        print(f"\n=== P11 [{model}] ===")
        print(sum_df.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
