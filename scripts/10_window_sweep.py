"""Step 10: Window-width sensitivity sweep (`w` = 2, 5, 10, 20, 40).

Quantifies how `part_order` decays as the fixed window `+/-w` around the variant
widens, estimating how far a model's variant-level context actually reaches.

Usage:
  python scripts/10_window_sweep.py --model mock --K 8
  python scripts/10_window_sweep.py --model hyena --K 16 --device cuda
  python scripts/10_window_sweep.py --model caduceus_ps --K 16 --fp16 --device cuda
"""
import argparse
import sys
import time
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from nullcal.data import read_fasta  # noqa: E402
from nullcal.scorers import load_scorer  # noqa: E402
from nullcal.window_sweep import LocalContextMockScorer, run_window_sweep  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", default="mock",
                    choices=["mock", "hyena", "caduceus_ph", "caduceus_ps", "nt500"])
    ap.add_argument("--elements", nargs="*", default=["HBB", "HBG1", "TERT-HEK"])
    ap.add_argument("--widths", nargs="*", type=int, default=[2, 5, 10, 20, 40])
    ap.add_argument("--K", type=int, default=16)
    ap.add_argument("--batch", type=int, default=64)
    ap.add_argument("--fp16", action="store_true")
    ap.add_argument("--device", default="cuda")
    ap.add_argument("--seed", type=int, default=2026)
    args = ap.parse_args()

    seqs = read_fasta(ROOT / "data" / "elements.fa")
    snv = pd.read_csv(ROOT / "data" / "variants.tsv", sep="\t")
    scorer = (
        LocalContextMockScorer(radius=6)
        if args.model == "mock"
        else load_scorer(args.model, device=args.device, batch_size=args.batch, fp16=args.fp16)
    )

    t0 = time.time()
    out = run_window_sweep(
        scorer,
        seqs,
        snv,
        elements=tuple(args.elements),
        widths=tuple(args.widths),
        K=args.K,
        seed=args.seed,
    )
    dt = time.time() - t0
    res_dir = ROOT / "results"
    res_dir.mkdir(exist_ok=True)
    out_path = res_dir / f"window_sweep_{args.model}.tsv"
    out.to_csv(out_path, sep="\t", index=False)

    print(f"=== Window sweep [{args.model}] ({len(args.elements)} elements, K={args.K}, {dt:.1f}s) ===")
    print(out[out["stratum"] == "all"].round(4).to_string(index=False))
    print(f"Saved: {out_path.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
