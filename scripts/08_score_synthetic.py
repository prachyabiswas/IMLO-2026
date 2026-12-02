"""Step 8: Score and evaluate the 2,210-sequence synthetic regulatory probe suite.

Supports both CPU mock verification (--model mock) and GPU gLM scoring
(--model hyena | caduceus_ps | caduceus_ph | nt500).

Usage:
  python scripts/08_score_synthetic.py --model mock --K 8
  python scripts/08_score_synthetic.py --model hyena --K 16 --device cuda
"""
import argparse
import json
import sys
import time
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from nullcal.scorers import CompositionMockScorer, load_scorer  # noqa: E402
from nullcal.synthetic import (  # noqa: E402
    MotifCompositionMockScorer, evaluate_synthetic_suite, score_synthetic_suite,
)


def _run_one(df: pd.DataFrame, scorer, tag: str, K: int, seed: int, pll_stride: int,
             save_scores: bool) -> dict:
    res_dir = ROOT / "results"
    res_dir.mkdir(exist_ok=True)
    t0 = time.time()
    scored = score_synthetic_suite(df, scorer, K=K, seed=seed, pll_stride=pll_stride)
    dt = time.time() - t0
    summary, report = evaluate_synthetic_suite(scored)
    report["model"] = tag
    report["K"] = K
    report["wall_seconds"] = round(dt, 2)

    if save_scores:
        scored.to_csv(res_dir / f"synthetic_scores_{tag}.tsv.gz", sep="\t", index=False)
    summary.to_csv(res_dir / f"synthetic_summary_{tag}.tsv", sep="\t", index=False)
    with open(res_dir / f"synthetic_report_{tag}.json", "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2)

    print(f"\n=== Synthetic Suite [{tag}] (K={K}, {dt:.1f}s) ===")
    print(f"  at_titration r: raw={report['at_titration_pearson_raw']:+.4f} -> "
          f"nullcal={report['at_titration_pearson_nullcal']:+.4f}")
    print(f"  motif_vs_scrambled BH q<0.05 positive hits (nullcal): "
          f"{report['motif_vs_scrambled_q05_hits_nullcal']}/{report['motif_vs_scrambled_total_motifs']} "
          f"{report['motif_vs_scrambled_positive_motifs']} "
          f"(inverted: {report['motif_vs_scrambled_inverted_motifs']})")
    print(f"  Ebox palindrome max |fwd-rc|: {report['ebox_palindrome_max_abs_diff']:.2e}")
    return report


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", default="mock",
                    choices=["mock", "hyena", "caduceus_ph", "caduceus_ps", "nt500"])
    ap.add_argument("--K", type=int, default=8)
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--batch", type=int, default=64)
    ap.add_argument("--fp16", action="store_true")
    ap.add_argument("--device", default="cuda")
    ap.add_argument("--pll-stride", type=int, default=4,
                    help="Position stride for masked-LM pseudo-log-likelihood")
    ap.add_argument("--eval-only", action="store_true",
                    help="Re-evaluate existing results/synthetic_scores_<model>.tsv.gz without GPU")
    args = ap.parse_args()

    if args.eval_only:
        res_dir = ROOT / "results"
        sc_path = res_dir / f"synthetic_scores_{args.model}.tsv.gz"
        scored = pd.read_csv(sc_path, sep="\t")
        summary, report = evaluate_synthetic_suite(scored)
        prev = res_dir / f"synthetic_report_{args.model}.json"
        if prev.exists():
            old = json.loads(prev.read_text(encoding="utf-8"))
            for k in ("model", "K", "wall_seconds"):
                if k in old:
                    report[k] = old[k]
        summary.to_csv(res_dir / f"synthetic_summary_{args.model}.tsv", sep="\t", index=False)
        with open(res_dir / f"synthetic_report_{args.model}.json", "w", encoding="utf-8") as f:
            json.dump(report, f, indent=2)
        print(f"Re-evaluated {sc_path.name}: positive={report['motif_vs_scrambled_positive_motifs']}, "
              f"inverted={report['motif_vs_scrambled_inverted_motifs']}")
        return

    df = pd.read_csv(ROOT / "data" / "synthetic_suite.csv")

    if args.model == "mock":
        _run_one(df, CompositionMockScorer(1.0), "mock_gc", args.K, args.seed,
                 args.pll_stride, save_scores=False)
        _run_one(df, MotifCompositionMockScorer(1.0, 5.0), "mock_motif", args.K, args.seed,
                 args.pll_stride, save_scores=False)
    else:
        scorer = load_scorer(args.model, device=args.device, batch_size=args.batch, fp16=args.fp16)
        _run_one(df, scorer, args.model, args.K, args.seed,
                 args.pll_stride, save_scores=True)


if __name__ == "__main__":
    main()
