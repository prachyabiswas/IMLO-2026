"""CPU unit tests (no model weights). Run: python -m pytest -q tests"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from collections import Counter  # noqa: E402
from itertools import permutations  # noqa: E402

from nullcal.data import read_fasta  # noqa: E402
from nullcal.decompose import PART_COLUMNS, explained_fraction  # noqa: E402
from nullcal.nullcal import element_deltas, variant_scores  # noqa: E402
from nullcal.scorers import CompositionMockScorer  # noqa: E402
from nullcal.shuffle import (  # noqa: E402
    FIXED_HALF_WIDTH, KIND_K, dinuc_counts, dinuc_shuffle, klet_counts,
    klet_shuffle, matched_background,
)

SEQS = read_fasta(ROOT / "data" / "elements.fa")
SNV = pd.read_csv(ROOT / "data" / "variants.tsv", sep="\t")


def test_dinuc_shuffle_preserves_counts():
    rng = np.random.default_rng(1)
    s = SEQS["F9"]
    for _ in range(50):
        t = dinuc_shuffle(s, rng)
        assert dinuc_counts(t) == dinuc_counts(s) and t[0] == s[0] and t[-1] == s[-1]


def test_matched_background_keeps_context():
    rng = np.random.default_rng(2)
    s = SEQS["HBB"]
    for i in [0, 1, 50, len(s) - 2, len(s) - 1]:
        b = matched_background(s, i, rng)
        assert b[max(i - 1, 0):i + 2] == s[max(i - 1, 0):i + 2]
        assert dinuc_counts(b) == dinuc_counts(s)


def test_nullcal_removes_pure_composition_shortcut():
    """A 'model' that only counts GC gets raw scores driven by GC change and a
    calibrated score of exactly zero."""
    s = SEQS["HBB"]
    g = SNV[SNV.Element == "HBB"].reset_index(drop=True)
    D = element_deltas(CompositionMockScorer(1.0), s, K=4, positions=range(len(s)))
    out = variant_scores(g, D, 4)
    assert np.allclose(out.raw, -out.gc_change)
    assert np.allclose(out.nullcal_diff, 0, atol=1e-5)


def test_strand_average_is_symmetric_for_mock():
    s = SEQS["HBB"]
    g = SNV[SNV.Element == "HBB"].reset_index(drop=True)
    D = element_deltas(CompositionMockScorer(1.0), s, K=2, positions=range(len(s)))
    out = variant_scores(g, D, 2)
    assert np.allclose(out.raw, out.raw_rc)


# --- k-let shuffling at every level -----------------------------------------

def test_klet_shuffle_preserves_counts_at_every_k():
    rng = np.random.default_rng(11)
    s = SEQS["F9"]
    for k in (1, 2, 3):
        for _ in range(20):
            t = klet_shuffle(s, k, rng)
            assert len(t) == len(s)
            assert klet_counts(t, k) == klet_counts(s, k)
            if k > 1:
                assert t[:k - 1] == s[:k - 1] and t[-(k - 1):] == s[-(k - 1):]


def test_klet_levels_nest():
    """A k-preserving shuffle preserves every lower level too.

    This is what makes the decomposition in decompose.py a decomposition and
    not three unrelated corrections.
    """
    rng = np.random.default_rng(12)
    s = SEQS["F9"]
    for _ in range(20):
        t = klet_shuffle(s, 3, rng)
        assert klet_counts(t, 3) == klet_counts(s, 3)
        assert klet_counts(t, 2) == klet_counts(s, 2)
        assert klet_counts(t, 1) == klet_counts(s, 1)
        u = klet_shuffle(s, 2, rng)
        assert klet_counts(u, 2) == klet_counts(s, 2)
        assert klet_counts(u, 1) == klet_counts(s, 1)


def test_shuffle_is_uniform_over_rearrangements():
    """A biased shuffler would make the subtracted mean the mean of the wrong
    background, so uniformity has to be tested rather than assumed.

    ACAGATACG has exactly 12 rearrangements with identical dinucleotide counts
    and the same first and last letter. 20,000 draws are binned over them and
    compared with a uniform expectation (chi-square, 11 degrees of freedom).
    """
    s = "ACAGATACG"
    target = Counter(s[i:i + 2] for i in range(len(s) - 1))
    valid = sorted({"".join(p) for p in permutations(s)
                    if Counter("".join(p)[i:i + 2] for i in range(len(s) - 1)) == target
                    and p[0] == s[0] and p[-1] == s[-1]})
    assert len(valid) == 12

    rng = np.random.default_rng(2026)
    n = 20_000
    seen = Counter(klet_shuffle(s, 2, rng) for _ in range(n))
    assert set(seen) <= set(valid), "shuffler produced a sequence with different dinucleotide counts"
    exp = n / len(valid)
    chi2 = sum((seen.get(v, 0) - exp) ** 2 / exp for v in valid)
    assert chi2 < 35.0, f"shuffle looks non-uniform over the 12 rearrangements (chi2={chi2:.1f}, df=11)"


def test_matched_background_preserves_its_level_and_the_window():
    rng = np.random.default_rng(13)
    s = SEQS["HBB"]
    w = FIXED_HALF_WIDTH
    for kind, k in KIND_K.items():
        for i in (0, 1, 50, len(s) - 2, len(s) - 1):
            b = matched_background(s, i, rng, kind)
            lo, hi = max(i - w, 0), min(i + w + 1, len(s))
            assert len(b) == len(s)
            assert b[lo:hi] == s[lo:hi], f"{kind}: fixed window moved"
            assert klet_counts(b, k) == klet_counts(s, k), f"{kind}: level-{k} counts changed"


# --- Proposal 4: the nested decomposition -----------------------------------

def test_decomposition_sums_to_the_observed_delta():
    s = SEQS["HBB"]
    g = SNV[SNV.Element == "HBB"].reset_index(drop=True)
    D = element_deltas(CompositionMockScorer(1.0), s, K=3, positions=range(len(s)))
    out = variant_scores(g, D, 3)
    total = sum(out[c] for c in PART_COLUMNS)
    assert np.allclose(total, out.strand, atol=1e-5)


def test_pure_composition_model_has_no_order_part():
    """A 'model' that only counts GC must put its whole score in part_mono:
    nothing is added by dinucleotide, trinucleotide or positional structure.

    This is the end-to-end check that the decomposition measures what it claims
    to -- it tests the mathematics and the background plumbing at once.
    """
    s = SEQS["HBB"]
    g = SNV[SNV.Element == "HBB"].reset_index(drop=True)
    D = element_deltas(CompositionMockScorer(1.0), s, K=3, positions=range(len(s)))
    out = variant_scores(g, D, 3)
    assert np.allclose(out.part_mono, -out.gc_change, atol=1e-5)
    for c in ("part_di", "part_tri", "part_order"):
        assert np.allclose(out[c], 0, atol=1e-5), f"{c} should vanish for a pure GC counter"
    share = explained_fraction({c: out[c].to_numpy() for c in PART_COLUMNS})
    assert share["part_mono"] > 0.99
