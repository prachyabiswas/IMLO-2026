"""Recover missing result files from a hosted-runner log (`04_evaluate.py` stdout).

`scripts/04_evaluate.py` echoes every small result file between:
    --- BEGIN <filename> ---
    ...
    --- END <filename> ---

This script extracts those files into `results/` (or a custom `--out` dir),
refusing invalid JSON (such as bare NaN tokens) and refusing to overwrite
`glm_report.json` with a diagnostic (< 21-element) run.

Usage:
  python scripts/recover_from_log.py path/to/kaggle_log.txt
"""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BEGIN_RE = re.compile(r"^--- BEGIN ([^\s/\\]+) ---\s*$")
END_RE = re.compile(r"^--- END ([^\s/\\]+) ---\s*$")


def extract_blocks(log_text: str) -> dict[str, str]:
    """Parse `--- BEGIN <name> ---` ... `--- END <name> ---` blocks from log text."""
    blocks: dict[str, str] = {}
    cur_name: str | None = None
    cur_lines: list[str] = []

    for line in log_text.splitlines():
        m_b = BEGIN_RE.match(line)
        if m_b:
            cur_name = m_b.group(1)
            cur_lines = []
            continue
        m_e = END_RE.match(line)
        if m_e and cur_name == m_e.group(1):
            blocks[cur_name] = "\n".join(cur_lines) + "\n"
            cur_name = None
            cur_lines = []
            continue
        if cur_name is not None:
            cur_lines.append(line)
    return blocks


def recover_blocks(log_text: str, out_dir: Path, n_primary: int = 21) -> list[str]:
    """Validate and write extracted result files into `out_dir`."""
    out_dir.mkdir(parents=True, exist_ok=True)
    blocks = extract_blocks(log_text)
    written: list[str] = []

    for name, body in blocks.items():
        if name == "glm_report.json":
            try:
                data = json.loads(body, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)))
            except ValueError as e:
                print(f"SKIPPING {name}: invalid JSON ({e})")
                continue
            bad_models = [m for m, r in data.items() if r.get("n_elements", 0) < n_primary]
            if bad_models:
                print(f"SKIPPING {name}: diagnostic run (< {n_primary} elements) for {bad_models}")
                continue
            # Merge into existing glm_report.json if present so multi-run recovery combines cleanly
            target = out_dir / name
            if target.exists():
                existing = json.loads(target.read_text(encoding="utf-8"))
                existing.update(data)
                body = json.dumps(existing, indent=2) + "\n"
        (out_dir / name).write_text(body, encoding="utf-8")
        written.append(name)
    return written


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("log_file", type=Path, help="Path to saved Kaggle/runner stdout log")
    ap.add_argument("--out", type=Path, default=ROOT / "results")
    args = ap.parse_args()

    text = args.log_file.read_text(encoding="utf-8")
    written = recover_blocks(text, args.out)
    print(f"Recovered {len(written)} file(s) into {args.out}: {written}")


if __name__ == "__main__":
    main()
