"""Step 3 (GPU): compute the D tensors for one model on the 21 primary elements.

Resumable: each element is saved to results/deltas/<model>/<element>.npz and
skipped if present.

Usage (Colab T4):
  python scripts/03_score_glm.py --model hyena
  python scripts/03_score_glm.py --model caduceus_ph --fp16
  python scripts/03_score_glm.py --model caduceus_ps --fp16
Options: --K 32 (pre-registered), --elements F9 HBB (subset), --batch 64

Progress lines are flushed as each element finishes, so a long run can be
followed from the log. Run it under `python -u` if any other output still
looks like it is stalling: a buffered pipe makes a working job and a hung
job look exactly the same, which is worse than useless on a two-hour run.
"""
import argparse
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from nullcal.data import PRIMARY_ELEMENTS, read_fasta  # noqa: E402
from nullcal.nullcal import element_deltas  # noqa: E402
from nullcal.scorers import load_scorer  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--model", required=True,
                choices=["hyena", "caduceus_ph", "caduceus_ps", "nt500"])
ap.add_argument("--K", type=int, default=32)
ap.add_argument("--elements", nargs="*", default=PRIMARY_ELEMENTS)
ap.add_argument("--batch", type=int, default=64)
ap.add_argument("--fp16", action="store_true")
ap.add_argument("--half-width", type=int, default=None,
                help="Override fixed half-width w (e.g. --half-width 5 to match 6-mer tokenisers, "
                     "or --half-width 0 for mono-only core ablation).")
ap.add_argument("--out-tag", default=None,
                help="Optional subdirectory name under results/deltas/ instead of --model.")
ap.add_argument("--device", default="cuda")
ap.add_argument("--seed", type=int, default=2026)
a = ap.parse_args()

seqs = read_fasta(ROOT / "data" / "elements.fa")
scorer = load_scorer(a.model, device=a.device, batch_size=a.batch, fp16=a.fp16)
default_w = getattr(scorer, "required_half_width", 2)
w = default_w if a.half_width is None else a.half_width
tag = a.out_tag or (a.model if a.half_width is None else f"{a.model}_w{w}")
out = ROOT / "results" / "deltas" / tag
out.mkdir(parents=True, exist_ok=True)
# The window the shuffle holds fixed is a property of the tokeniser, not a free
# choice, so record it: a k-mer model needs a wider one and the two are then not
# directly comparable across models unless matched via --half-width.
print(f"model={a.model} tag={tag} kind={scorer.kind} K={a.K} fixed_half_width={w}", flush=True)

log = open(out / "timing.tsv", "a")
for n, el in enumerate(a.elements):
    f = out / f"{el}.npz"
    if f.exists():
        print(f"skip {el}", flush=True)
        continue
    print(f"[{n + 1}/{len(a.elements)}] {el} (L={len(seqs[el])}) ...", flush=True)
    t0 = time.time()
    D = element_deltas(scorer, seqs[el], a.K, seed=a.seed + n, half_width=w)
    dt = time.time() - t0
    np.savez_compressed(f, D=D, K=a.K, half_width=w, seq=seqs[el])
    log.write(f"{el}\t{len(seqs[el])}\t{a.K}\t{dt:.1f}\n"); log.flush()
    print(f"{el:15s} L={len(seqs[el])}  {dt/60:.1f} min", flush=True)
