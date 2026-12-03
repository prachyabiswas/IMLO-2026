"""Step 8: Score and evaluate the 2,210-sequence synthetic regulatory probe suite.

Supports both CPU mock verification (--model mock) and GPU gLM scoring
(--model hyena | caduceus_ps | caduceus_ph | nt500).

Usage:
  python scripts/08_score_synthetic.py --model mock --K 8
  python scripts/08_score_synthetic.py --model hyena --K 16 --device cuda
  python scripts/08_score_synthetic.py --model caduceus_ps --K 8 --batch 256 --fp16 --gpus 2
"""
import argparse
import json
import os
import subprocess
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


def _save_eval(scored: pd.DataFrame, res_dir: Path, tag: str, K: int,
               dt: float, save_scores: bool) -> dict:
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


def _run_one(df: pd.DataFrame, scorer, tag: str, K: int, seed: int, pll_stride: int,
             save_scores: bool, skip_rc: bool | None = None) -> dict:
    res_dir = ROOT / "results"
    res_dir.mkdir(exist_ok=True)
    t0 = time.time()
    scored = score_synthetic_suite(
        df, scorer, K=K, seed=seed, pll_stride=pll_stride, skip_rc=skip_rc,
    )
    return _save_eval(scored, res_dir, tag, K, time.time() - t0, save_scores=save_scores)


def merge_shards(df: pd.DataFrame, tag: str, n_shards: int, res_dir: Path,
                 K: int, wall_seconds: float | None = None,
                 cleanup: bool = True) -> dict:
    """Combine `synthetic_scores_{tag}_part{i}of{n_shards}.tsv.gz` and evaluate."""
    part_paths = [res_dir / f"synthetic_scores_{tag}_part{i}of{n_shards}.tsv.gz"
                  for i in range(n_shards)]
    missing = [p.name for p in part_paths if not p.exists()]
    if missing:
        raise FileNotFoundError(f"Missing shard files: {missing}")

    parts = [pd.read_csv(p, sep="\t") for p in part_paths]
    merged = pd.concat(parts, ignore_index=True)
    order = {sid: idx for idx, sid in enumerate(df["seq_id"])}
    merged = merged.sort_values("seq_id", key=lambda s: s.map(order)).reset_index(drop=True)
    if len(merged) != len(df):
        raise ValueError(f"Merged rows {len(merged)} != suite rows {len(df)}")

    dt = wall_seconds if wall_seconds is not None else 0.0
    report = _save_eval(merged, res_dir, tag, K, dt, save_scores=True)
    if cleanup:
        for p in part_paths:
            p.unlink(missing_ok=True)
    return report


def _parse_shard(spec: str) -> tuple[int, int]:
    idx_s, tot_s = spec.split("/")
    idx, tot = int(idx_s), int(tot_s)
    if not (0 <= idx < tot):
        raise ValueError(f"Invalid --shard {spec!r}; expected 0 <= idx < total")
    return idx, tot


def _run_multi_gpu(args: argparse.Namespace) -> None:
    """Pre-warm HF cache cleanly, run N GPU shards in parallel, then merge."""
    t0 = time.time()
    # Warm HF cache in single process before parallel workers touch ~/.cache
    tmp = load_scorer(args.model, device="cpu", batch_size=args.batch, fp16=False)
    del tmp

    procs = []
    for i in range(args.gpus):
        cmd = [
            sys.executable, __file__,
            "--model", args.model,
            "--K", str(args.K),
            "--seed", str(args.seed),
            "--batch", str(args.batch),
            "--device", "cuda",
            "--pll-stride", str(args.pll_stride),
            "--shard", f"{i}/{args.gpus}",
        ]
        if args.fp16:
            cmd.append("--fp16")
        if args.skip_rc is True:
            cmd.append("--skip-rc")
        elif args.skip_rc is False:
            cmd.append("--no-skip-rc")
        env = dict(os.environ)
        env["CUDA_VISIBLE_DEVICES"] = str(i)
        procs.append(subprocess.Popen(cmd, env=env))

    codes = [p.wait() for p in procs]
    if any(c != 0 for c in codes):
        raise SystemExit(f"Worker GPU shard failed with exit codes {codes}")

    df = pd.read_csv(ROOT / "data" / "synthetic_suite.csv")
    merge_shards(df, args.model, args.gpus, ROOT / "results", args.K,
                 wall_seconds=time.time() - t0)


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
    ap.add_argument("--skip-rc", dest="skip_rc", action="store_true", default=None,
                    help="Copy lp_rc=lp_fwd instead of re-scoring RC (default: auto for RC-equivariant)")
    ap.add_argument("--no-skip-rc", dest="skip_rc", action="store_false",
                    help="Force explicit RC scoring even for RC-equivariant models")
    ap.add_argument("--shard", default=None,
                    help="Optional worker slice 'i/N' (writes part file without evaluating)")
    ap.add_argument("--merge-shards", type=int, default=None,
                    help="Merge N shard files from results/ and evaluate")
    ap.add_argument("--gpus", type=int, default=1,
                    help="Run across N GPUs in parallel (e.g. --gpus 2 on Kaggle T4 x2)")
    ap.add_argument("--eval-only", action="store_true",
                    help="Re-evaluate existing results/synthetic_scores_<model>.tsv.gz without GPU")
    args = ap.parse_args()

    res_dir = ROOT / "results"
    res_dir.mkdir(exist_ok=True)
    df = pd.read_csv(ROOT / "data" / "synthetic_suite.csv")

    if args.eval_only:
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

    if args.merge_shards is not None:
        merge_shards(df, args.model, args.merge_shards, res_dir, args.K)
        return

    if args.gpus > 1 and args.model != "mock":
        _run_multi_gpu(args)
        return

    if args.shard is not None:
        idx, tot = _parse_shard(args.shard)
        sub = df.iloc[idx::tot].reset_index(drop=True)
        scorer = (CompositionMockScorer(1.0) if args.model == "mock"
                  else load_scorer(args.model, device=args.device,
                                   batch_size=args.batch, fp16=args.fp16))
        t0 = time.time()
        scored = score_synthetic_suite(
            sub, scorer, K=args.K, seed=args.seed, pll_stride=args.pll_stride,
            skip_rc=args.skip_rc,
        )
        part_path = res_dir / f"synthetic_scores_{args.model}_part{idx}of{tot}.tsv.gz"
        scored.to_csv(part_path, sep="\t", index=False)
        print(f"Wrote {part_path.name} ({len(scored)} seqs, {time.time() - t0:.1f}s)")
        return

    if args.model == "mock":
        _run_one(df, CompositionMockScorer(1.0), "mock_gc", args.K, args.seed,
                 args.pll_stride, save_scores=False, skip_rc=args.skip_rc)
        _run_one(df, MotifCompositionMockScorer(1.0, 5.0), "mock_motif", args.K, args.seed,
                 args.pll_stride, save_scores=False, skip_rc=args.skip_rc)
    else:
        scorer = load_scorer(args.model, device=args.device, batch_size=args.batch, fp16=args.fp16)
        _run_one(df, scorer, args.model, args.K, args.seed,
                 args.pll_stride, save_scores=True, skip_rc=args.skip_rc)


if __name__ == "__main__":
    main()
