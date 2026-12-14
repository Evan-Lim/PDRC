#!/usr/bin/env python3
"""Independent reproducibility & integrity verifier for the Tropical PDRC repository.

Executes src/calc_p03_pdrc_cooling.py in an isolated temporary sandbox (without
mutating repository files), checks finite numerical integrity across all 675
numeric outputs against outputs/p03_results_summary.json, prints SHA-256 hashes,
and optionally verifies figure regeneration & anchor assertions via
src/generate_pdrc_figures.py.

Usage:
  python extra/verify_reproducibility.py
  python extra/verify_reproducibility.py --with-figures
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import pathlib
import platform
import shutil
import subprocess
import sys
import tempfile
from typing import Any

REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent
SOLVER_PATH = REPO_ROOT / "src" / "calc_p03_pdrc_cooling.py"
FIG_SCRIPT_PATH = REPO_ROOT / "src" / "generate_pdrc_figures.py"
REF_JSON_PATH = REPO_ROOT / "outputs" / "p03_results_summary.json"


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def flatten_numeric(obj: Any, prefix: str = "$") -> dict[str, float]:
    out: dict[str, float] = {}
    if isinstance(obj, bool):
        return out
    if isinstance(obj, (int, float)):
        if not math.isfinite(float(obj)):
            raise ValueError(f"Non-finite value at {prefix}: {obj}")
        out[prefix] = float(obj)
    elif isinstance(obj, list):
        for i, item in enumerate(obj):
            out.update(flatten_numeric(item, f"{prefix}[{i}]"))
    elif isinstance(obj, dict):
        for k, v in obj.items():
            out.update(flatten_numeric(v, f"{prefix}.{k}"))
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify bit/numeric reproducibility of the PDRC model.")
    parser.add_argument(
        "--with-figures",
        action="store_true",
        help="Also run src/generate_pdrc_figures.py into a temporary sandbox and verify all anchor assertions.",
    )
    args = parser.parse_args()

    ref_data = json.loads(REF_JSON_PATH.read_text(encoding="utf-8"))
    ref_nums = flatten_numeric(ref_data)

    with tempfile.TemporaryDirectory(prefix="pdrc_verify_") as tmp:
        tmp_dir = pathlib.Path(tmp)
        sandbox_solver = tmp_dir / SOLVER_PATH.name
        shutil.copy2(SOLVER_PATH, sandbox_solver)

        proc = subprocess.run(
            [sys.executable, str(sandbox_solver)],
            cwd=str(tmp_dir),
            capture_output=True,
            text=True,
            check=False,
        )
        if proc.returncode != 0:
            print("Solver execution failed!", file=sys.stderr)
            print(proc.stdout, file=sys.stderr)
            print(proc.stderr, file=sys.stderr)
            return proc.returncode

        new_json_path = tmp_dir / "p03_results_summary.json"
        new_data = json.loads(new_json_path.read_text(encoding="utf-8"))
        new_nums = flatten_numeric(new_data)

        if set(ref_nums.keys()) != set(new_nums.keys()):
            missing = sorted(set(ref_nums.keys()) - set(new_nums.keys()))
            extra = sorted(set(new_nums.keys()) - set(ref_nums.keys()))
            raise AssertionError(f"JSON key mismatch! missing={missing[:5]}, extra={extra[:5]}")

        max_abs_delta = max(abs(ref_nums[k] - new_nums[k]) for k in ref_nums)

        fig_status = "skipped (pass --with-figures to run)"
        if args.with_figures:
            fig_out = tmp_dir / "figures_check"
            fig_proc = subprocess.run(
                [sys.executable, str(FIG_SCRIPT_PATH), "--json", str(new_json_path), "--out-dir", str(fig_out)],
                cwd=str(REPO_ROOT),
                capture_output=True,
                text=True,
                check=False,
            )
            if fig_proc.returncode != 0:
                print("Figure script failed!", file=sys.stderr)
                print(fig_proc.stdout, file=sys.stderr)
                print(fig_proc.stderr, file=sys.stderr)
                return fig_proc.returncode
            created = sorted(p.name for p in fig_out.glob("*"))
            fig_status = f"passed ({len(created)} files regenerated cleanly)"

    print("Tropical PDRC Reproducibility Verification")
    print("------------------------------------------")
    print(f"Python Runtime         : {platform.python_version()} ({platform.system()})")
    print(f"Solver SHA-256         : {sha256_file(SOLVER_PATH)}")
    print(f"Reference JSON SHA-256 : {sha256_file(REF_JSON_PATH)}")
    print(f"Finite Numeric Outputs : {len(ref_nums)} / {len(new_nums)}")
    print(f"Max Absolute Delta     : {max_abs_delta:.2e}")
    print(f"Figure Regeneration    : {fig_status}")

    if max_abs_delta != 0.0:
        raise AssertionError(f"Expected 0.00e+00 max delta, got {max_abs_delta:.3e}")
    print("STATUS: PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
