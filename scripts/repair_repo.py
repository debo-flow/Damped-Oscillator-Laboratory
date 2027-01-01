"""Automated repository repair and compatibility auditor for Damped-Oscillator-Laboratory v3.0.

Fixes:
  1. Invisible Unicode U+200B directory/filename corruption (e.g., '\u200bexperiments/').
  2. Truncated or invalid JSON experiment configs (including the 4 broken 1-byte files).
  3. Static scan of .py files for NumPy 2.x, SciPy 1.14+, and Pytest 9 removals.

Usage:
  python scripts/repair_repo.py --root . --write-catalog
"""

from __future__ import annotations

import argparse
import json
import re
import shutil
import sys
from pathlib import Path

ROOT_SRC = Path(__file__).resolve().parents[1] / "src"
if str(ROOT_SRC) not in sys.path:
    sys.path.insert(0, str(ROOT_SRC))

from dolab.schemas import CANONICAL_EXPERIMENTS, ExperimentConfig  # noqa: E402

ZERO_WIDTH_CHARS = ("\u200b", "\u200c", "\u200d", "\ufeff")

DEPRECATED_PATTERNS: list[tuple[str, str]] = [
    (r"\bnp\.trapz\b|\bnumpy\.trapz\b", "Removed in NumPy 2.4 -> use np.trapezoid or scipy.integrate.trapezoid"),
    (r"\bnp\.(asfarray|float_|complex_|Inf|NaN|infty|round_)\b", "Removed in NumPy 2.0 -> use modern NumPy 2 API"),
    (r"scipy\.integrate\.(simps|trapz|cumtrapz)\b", "Removed in SciPy 1.14 -> use simpson / trapezoid / cumulative_trapezoid"),
    (r"scipy\.signal\.(hanning|hamming|blackman|bartlett)\b", "Moved in SciPy 1.14+ -> use scipy.signal.windows.*"),
    (r"\bpytest\.collect\b|^\s*def\s+(setup|teardown)\s*\(", "Removed in Pytest 9 -> use @pytest.fixture"),
]


def strip_invisible(text: str) -> str:
    for ch in ZERO_WIDTH_CHARS:
        text = text.replace(ch, "")
    return text


def repair_unicode_experiments_dir(root: Path, dry_run: bool = False) -> list[str]:
    actions: list[str] = []
    target_dir = root / "experiments"
    for child in sorted(root.iterdir()):
        cleaned = strip_invisible(child.name)
        if child.is_dir() and child.name != cleaned and cleaned == "experiments":
            actions.append(f"FOUND corrupted directory: {child.name!r} -> 'experiments/'")
            if not dry_run:
                target_dir.mkdir(exist_ok=True)
                for item in sorted(child.iterdir()):
                    dest = target_dir / strip_invisible(item.name)
                    shutil.move(str(item), str(dest))
                child.rmdir()
                actions.append(f"MIGRATED all files cleanly into {target_dir}")
    return actions


def audit_and_repair_experiments(
    root: Path, write_catalog: bool = False, dry_run: bool = False
) -> tuple[list[str], int]:
    exp_dir = root / "experiments"
    report: list[str] = []
    repaired_count = 0

    if not exp_dir.exists() and write_catalog and not dry_run:
        exp_dir.mkdir(parents=True, exist_ok=True)

    for filename, canonical_cfg in CANONICAL_EXPERIMENTS.items():
        fpath = exp_dir / filename
        needs_write = False
        if not fpath.exists():
            if write_catalog:
                report.append(f"MISSING  {filename} -> will generate canonical schema")
                needs_write = True
        else:
            raw = fpath.read_bytes()
            if len(raw) <= 2:
                report.append(f"CORRUPT  {filename} ({len(raw)} B) -> will replace with canonical schema")
                needs_write = True
            else:
                try:
                    data = json.loads(raw.decode("utf-8"))
                    ExperimentConfig.model_validate(data)
                    report.append(f"OK       {filename} ({len(raw)} B)")
                except Exception as exc:
                    report.append(f"INVALID  {filename} ({len(raw)} B): {exc} -> will repair")
                    needs_write = True

        if needs_write and not dry_run:
            exp_dir.mkdir(parents=True, exist_ok=True)
            fpath.write_text(
                canonical_cfg.model_dump_json(indent=2) + "\n",
                encoding="utf-8",
            )
            repaired_count += 1

    return report, repaired_count


def scan_python_compatibility(root: Path) -> list[str]:
    findings: list[str] = []
    for folder in ("src", "tests"):
        base = root / folder
        if not base.exists():
            continue
        for py_file in sorted(base.rglob("*.py")):
            try:
                content = py_file.read_text(encoding="utf-8", errors="replace")
            except OSError:
                continue
            for lineno, line in enumerate(content.splitlines(), start=1):
                for pattern, message in DEPRECATED_PATTERNS:
                    if re.search(pattern, line):
                        rel = py_file.relative_to(root)
                        findings.append(f"{rel}:{lineno}: {message} | {line.strip()}")
    return findings


def main() -> int:
    parser = argparse.ArgumentParser(description="Repair and audit Damped-Oscillator-Laboratory.")
    parser.add_argument("--root", type=Path, default=Path("."), help="Repository root directory")
    parser.add_argument("--write-catalog", action="store_true", help="Write missing canonical experiment JSONs")
    parser.add_argument("--dry-run", action="store_true", help="Audit only without modifying disk")
    args = parser.parse_args()

    root = args.root.resolve()
    print(f"=== Auditing Repository: {root} ===")

    u_actions = repair_unicode_experiments_dir(root, dry_run=args.dry_run)
    if u_actions:
        print("\n[1] Unicode Path Remediation:")
        for msg in u_actions:
            print("  ", msg)
    else:
        print("\n[1] Unicode Path Remediation: No U+200B directory defects detected.")

    exp_report, repaired = audit_and_repair_experiments(
        root, write_catalog=args.write_catalog, dry_run=args.dry_run
    )
    print(f"\n[2] Experiment JSON Audit (repaired/generated: {repaired}):")
    for line in exp_report:
        print("  ", line)

    compat_findings = scan_python_compatibility(root)
    print(f"\n[3] Ecosystem Compatibility Scan ({len(compat_findings)} findings):")
    for item in compat_findings:
        print("  ", item)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
