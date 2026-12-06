"""Build the IMLO code ZIP (Python only, <150 MB including data).

Usage: python scripts/make_submission_zip.py
"""
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "IMLO2026_NullCal_code.zip"

INCLUDE_FILES = [
    "README.md", "predictions.md", "experiment_log.md",
    "requirements.txt", "requirements-lock.txt", "requirements-gpu.txt",
    "LICENSE", "CITATION.cff",
]
INCLUDE_DIRS = ["src", "scripts", "tests", "data", "results", "figures", "paper", "notebooks"]
SKIP_SUFFIX = {".pyc", ".pdf", ".jpg", ".docx"}
SKIP_DIRS = {"__pycache__", ".ipynb_checkpoints", ".pytest_cache", "deltas", "diagnostic_caduceus_ph_fp32"}

# IMLO accepts Python only. Data, results, figures and documentation are fine;
# source in any other language is not. paper/build_paper.js used to trip this
# and has since been removed, but listing files by name would not stop the next
# one, so the rule is enforced by extension and then checked again below.
CODE_SUFFIX = {
    ".js", ".mjs", ".cjs", ".ts", ".sh", ".bash", ".zsh", ".r", ".rb", ".pl",
    ".java", ".c", ".cc", ".cpp", ".h", ".hpp", ".go", ".rs", ".lua", ".ps1", ".bat",
    # LaTeX. A document source is arguably not code, but "Python only" is not
    # a rule worth arguing with over a file no judge needs from a code archive:
    # the compiled paper is submitted separately as the PDF.
    ".tex", ".bib", ".cls", ".sty",
}
SKIP_SUFFIX |= CODE_SUFFIX

with zipfile.ZipFile(OUT, "w", zipfile.ZIP_DEFLATED) as z:
    for f in INCLUDE_FILES:
        fp = ROOT / f
        if fp.exists():
            z.write(fp, f"NullCal/{f}")
    for d in INCLUDE_DIRS:
        dp = ROOT / d
        if not dp.exists():
            continue
        for p in sorted(dp.rglob("*")):
            if p.is_dir() or p.suffix in SKIP_SUFFIX:
                continue
            if set(p.relative_to(ROOT).parts) & SKIP_DIRS:
                continue
            z.write(p, f"NullCal/{p.relative_to(ROOT)}")

names = zipfile.ZipFile(OUT).namelist()
size = OUT.stat().st_size / 1e6

# Check the rule against the finished archive rather than trusting the filter.
offenders = [n for n in names if Path(n).suffix.lower() in CODE_SUFFIX]
if offenders:
    raise SystemExit(
        "Non-Python source in the submission ZIP, which IMLO does not accept:\n  "
        + "\n  ".join(offenders)
    )

print(f"{OUT.name}: {len(names)} files, {size:.1f} MB (limit 150 MB)")
print(f"Python files: {sum(1 for n in names if n.endswith('.py'))}; no non-Python source.")
assert size < 150
