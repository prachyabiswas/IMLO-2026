"""Step 0 (GPU, a few minutes per model): check that a model loads, tokenises
one base per token, gives finite scores, and (Caduceus-PS) is reverse-complement
equivariant. Then measure how large K has to be, and estimate the full run time.

Choosing K is a measurement, not a guess. The null mean is an average over K
shuffles, so its standard error is sd/sqrt(K), where sd is the spread of the
score change across composition-matched backgrounds. That spread is a property
of the model and is measured here. What matters is its size relative to the
signal we are trying to resolve -- the typical |strand delta| -- so the script
reports

    noise(K) / signal  =  median(sd) / sqrt(K) / median(|strand delta|)

for a range of K and names the smallest K that brings it under --target.

Note on what this curve is. It falls as 1/sqrt(K) by construction, so it has no
bend: unlike a PCA elbow, there is no point where signal stops and noise begins.
What the measurement supplies is the *scale* -- the size of the null spread
relative to the score we are trying to resolve, which is a property of the model
and cannot be guessed. The target then picks K off that curve. Measured on
HyenaDNA, K = 8 leaves the null mean at 19% of the signal and K = 32 at 9%.

Usage: python scripts/00_smoke_test.py --model hyena
"""
import argparse
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from nullcal.data import PRIMARY_ELEMENTS, read_fasta  # noqa: E402
from nullcal.decompose import level_slices  # noqa: E402
from nullcal.nullcal import element_deltas  # noqa: E402
from nullcal.scorers import load_scorer  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--model", required=True)
ap.add_argument("--fp16", action="store_true")
ap.add_argument("--device", default="cuda")
ap.add_argument("--element", default="HBB")
ap.add_argument("--probe-k", type=int, default=16,
                help="K used for the probe run; smaller K are read off it")
ap.add_argument("--probe-positions", type=int, default=12)
ap.add_argument("--target", type=float, default=0.10,
                help="acceptable null-mean noise as a fraction of the signal")
a = ap.parse_args()

seqs = read_fasta(ROOT / "data" / "elements.fa")
s = seqs[a.element]
sc = load_scorer(a.model, device=a.device, fp16=a.fp16)

# --- 1. does it run, and is it strand-symmetric where it should be? ---------
n = a.probe_positions
t0 = time.time()
D = element_deltas(sc, s, K=a.probe_k, positions=range(n))
dt = (time.time() - t0) / n

assert np.isfinite(D[:n]).all(), "non-finite scores"
fwd, rc = D[:n, 0, 0].ravel(), D[:n, 0, 1].ravel()
print(f"forward-vs-RC correlation of raw Delta on {n} positions: {np.corrcoef(fwd, rc)[0, 1]:.4f}")
print(f"max |fwd - rc| = {np.abs(fwd - rc).max():.2e}")
if a.model == "caduceus_ps":
    assert np.abs(fwd - rc).max() < 1e-2 * (np.abs(fwd).max() + 1e-9), \
        "Caduceus-PS should be RC-equivariant: check token mapping"

# --- 2. how large does K have to be? ----------------------------------------
sym = D[:n].mean(axis=2)                          # strand-averaged [n, bg, 3]
di = sym[:, level_slices(a.probe_k)["di"]]        # [n, probe_k, 3]
sd = di.std(axis=1, ddof=1)
signal = float(np.median(np.abs(sym[:, 0])))
med_sd = float(np.median(sd))
assert med_sd > 0, "null spread is zero: the shuffles are not varying, check the shuffler"

print(f"\nmedian |strand delta| (signal)      : {signal:.4g}")
print(f"median sd across backgrounds (noise): {med_sd:.4g}")
print(f"\n   K   noise(K)   noise/signal")
chosen = None
for K in (2, 4, 8, 16, 32):
    noise = med_sd / np.sqrt(K)
    ratio = noise / (signal + 1e-12)
    flag = ""
    if chosen is None and ratio < a.target:
        chosen, flag = K, "   <- smallest K under target"
    print(f"  {K:3d}   {noise:.4g}   {ratio:12.3f}{flag}")
if chosen is None:
    print(f"\nNo K up to 32 reaches noise/signal < {a.target}. Either raise K, "
          f"raise --target, or accept a noisier null and say so in the paper.")
else:
    print(f"\nChoose K = {chosen} for this model (noise/signal < {a.target}).")

# --- 3. what will the full run cost? ----------------------------------------
# Two things scale the cost, and an earlier version of this script got the
# second one wrong:
#   * the number of backgrounds per position, 1 + 3K
#   * the element's LENGTH. Every forward pass reads the whole sequence, so one
#     position of a 600 bp element costs about three times one position of a
#     187 bp element. Total work therefore goes as sum(L^2), not as sum(L).
# Probing on HBB (the shortest of the 21) and multiplying by the total position
# count understated the real run by 2.7x.
Ls = [len(seqs[e]) for e in PRIMARY_ELEMENTS]
probe_L = len(s)
work = sum(x * x for x in Ls) / probe_L      # positions, weighted by length
print(f"\nfull run over {len(PRIMARY_ELEMENTS)} elements "
      f"({sum(Ls)} positions, lengths {min(Ls)}-{max(Ls)}):")
for K in (4, 8, 16, 32):
    est = dt * (1 + 3 * K) / (1 + 3 * a.probe_k) * work / 3600
    print(f"  K = {K:2d}: {est:5.1f} h on this device")
print(f"  (probe element {a.element} is {probe_L} bp; "
      f"length weighting raises the estimate {work / sum(Ls):.2f}x)")
