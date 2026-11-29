"""Build the IMLO code ZIP (Python only, <150 MB including data).

Usage: python scripts/make_submission_zip.py
"""
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "IMLO2026_NullCal_code.zip"

INCLUDE_FILES = ["README.md", "predictions.md", "requirements.txt", "requirements-gpu.txt"]
INCLUDE_DIRS = ["src", "scripts", "tests", "data", "data_raw", "results", "figures"]
SKIP_SUFFIX = {".pyc", ".pdf", ".jpg", ".docx"}
SKIP_DIRS = {"__pycache__", ".ipynb_checkpoints", ".pytest_cache", "deltas"}

with zipfile.ZipFile(OUT, "w", zipfile.ZIP_DEFLATED) as z:
    for f in INCLUDE_FILES:
        z.write(ROOT / f, f"NullCal/{f}")
    for d in INCLUDE_DIRS:
        for p in sorted((ROOT / d).rglob("*")):
            if p.is_dir() or p.suffix in SKIP_SUFFIX:
                continue
            if set(p.relative_to(ROOT).parts) & SKIP_DIRS:
                continue
            z.write(p, f"NullCal/{p.relative_to(ROOT)}")

size = OUT.stat().st_size / 1e6
n = len(zipfile.ZipFile(OUT).namelist())
print(f"{OUT.name}: {n} files, {size:.1f} MB (limit 150 MB)")
assert size < 150
