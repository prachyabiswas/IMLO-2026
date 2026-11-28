#!/usr/bin/env python3
"""
Build the synthetic regulatory-logic probe suite for NullCal-gLM (no internet needed).

Every sequence is 200 bp. Paired designs share the same random background, so the
two members of a pair differ only in the property being tested.

Tasks
  at_titration      random background, AT fraction 0.30 ... 0.80 (no motif inserted)
                    -> how much does the score move with composition alone?
  motif_vs_scrambled  a human core-promoter motif vs. the same letters scrambled,
                    inserted at the same place in the same background
  position_scan     the same motif moved along the same background (positions 10..170)
  spacing           TATA box upstream of an Inr element at different distances
  strand_flip       motif forward vs. reverse complement at the same place
                    (E-box CACGTG is palindromic: it is a built-in control, its two
                    versions are identical sequences)

Motifs are textbook consensus sequences (TATA box, CCAAT box, SP1 GC box, Inr, E-box).
They are probes for model behaviour, not measured function.

Usage:
    python scripts/make_synthetic_suite.py --out data --seed 2026
"""
import argparse
import os
import random

import pandas as pd

L = 200
MOTIFS = {
    "TATA": "TATAAAAG",       # TATAWAWR
    "CCAAT": "GGCCAATCG",     # NF-Y CCAAT box with fixed flanks
    "GCbox": "GGGGCGGGGC",    # SP1 GC box
    "Inr": "TCAGTCT",         # YYANWYY, A = +1
    "Ebox": "CACGTG",         # palindromic control
}
COMP = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s.translate(COMP)[::-1]


def background(rng, at=0.5, n=L):
    p = [at / 2, (1 - at) / 2, (1 - at) / 2, at / 2]  # A C G T
    return "".join(rng.choices("ACGT", weights=p, k=n))


def insert(seq, motif, pos):
    return seq[:pos] + motif + seq[pos + len(motif):]


def scramble(rng, motif):
    letters = list(motif)
    for _ in range(1000):
        rng.shuffle(letters)
        s = "".join(letters)
        if s != motif and s != rc(motif):
            return s
    raise RuntimeError(f"cannot scramble {motif}")


def gc(s):
    return round(sum(c in "GC" for c in s) / len(s), 4)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="data")
    ap.add_argument("--seed", type=int, default=2026)
    args = ap.parse_args()
    rng = random.Random(args.seed)
    rows = []

    def add(task, seq, **kw):
        assert len(seq) == L and set(seq) <= set("ACGT"), (task, kw)
        rows.append({"seq_id": f"{task}_{len([r for r in rows if r['task'] == task]):05d}",
                     "task": task, "gc_fraction": gc(seq), "sequence": seq, **kw})

    # 1. AT titration (composition only)
    for at in [round(0.30 + 0.05 * i, 2) for i in range(11)]:
        for b in range(50):
            add("at_titration", background(rng, at), at_target=at, background_id=f"at{at}_{b}")

    # 2. motif vs scrambled motif, same position, same background
    center = L // 2
    for m in ["TATA", "CCAAT", "GCbox", "Inr"]:
        for b in range(50):
            bg = background(rng, 0.5)
            pos = center - len(MOTIFS[m]) // 2
            pair = f"mvs_{m}_{b}"
            add("motif_vs_scrambled", insert(bg, MOTIFS[m], pos), motif=m, variant="motif",
                inserted=MOTIFS[m], position=pos, pair_id=pair, background_id=pair)
            sc = scramble(rng, MOTIFS[m])
            add("motif_vs_scrambled", insert(bg, sc, pos), motif=m, variant="scrambled",
                inserted=sc, position=pos, pair_id=pair, background_id=pair)

    # 3. position scan, same background
    for m in ["TATA", "GCbox"]:
        for b in range(20):
            bg = background(rng, 0.5)
            for pos in range(10, 171, 20):
                add("position_scan", insert(bg, MOTIFS[m], pos), motif=m, inserted=MOTIFS[m],
                    position=pos, pair_id=f"pos_{m}_{b}", background_id=f"pos_{m}_{b}")

    # 4. spacing: TATA start -> Inr start distance d (Inr A(+1) is 2 bp after Inr start)
    inr_pos = 150
    for b in range(25):
        bg = background(rng, 0.5)
        bg = insert(bg, MOTIFS["Inr"], inr_pos)
        for d in range(16, 47, 2):
            s = insert(bg, MOTIFS["TATA"], inr_pos - d)
            add("spacing", s, motif="TATA+Inr", spacing_bp=d, tata_start_to_tss=d + 2,
                position=inr_pos - d, pair_id=f"sp_{b}", background_id=f"sp_{b}")

    # 5. strand flip, same position, same background
    for m in ["TATA", "CCAAT", "GCbox", "Inr", "Ebox"]:
        for b in range(50):
            bg = background(rng, 0.5)
            pos = center - len(MOTIFS[m]) // 2
            pair = f"strand_{m}_{b}"
            for orient, mot in (("forward", MOTIFS[m]), ("reverse_complement", rc(MOTIFS[m]))):
                add("strand_flip", insert(bg, mot, pos), motif=m, variant=orient, inserted=mot,
                    position=pos, palindrome=(MOTIFS[m] == rc(MOTIFS[m])), pair_id=pair,
                    background_id=pair)

    df = pd.DataFrame(rows)
    first = ["seq_id", "task", "motif", "variant", "inserted", "position", "spacing_bp",
             "tata_start_to_tss", "at_target", "palindrome", "pair_id", "background_id",
             "gc_fraction", "sequence"]
    df = df[[c for c in first if c in df.columns]]
    os.makedirs(args.out, exist_ok=True)
    df.to_csv(os.path.join(args.out, "synthetic_suite.csv"), index=False)
    with open(os.path.join(args.out, "synthetic_suite.fasta"), "w") as fh:
        for r in df.itertuples():
            fh.write(f">{r.seq_id}\n{r.sequence}\n")
    print(df.groupby("task").size().to_string())
    print(f"total {len(df)} sequences, seed {args.seed}")


if __name__ == "__main__":
    main()
