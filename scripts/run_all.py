"""Orchestrator for PC-840: runs Theorems 1-5, independent ISO C++17 cross-check, and writes manifest.json."""
from __future__ import annotations

import argparse
import os
import subprocess
import sys
from pathlib import Path
from typing import Any

from common import DATA_DIR, REPO_ROOT, enforce_no_optimize, sha256_file, write_json_canonical

enforce_no_optimize()


def run_step(cmd: list[str], cwd: Path) -> None:
    env = os.environ.copy()
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    proc = subprocess.run(cmd, cwd=str(cwd), env=env, text=True, capture_output=True)
    if proc.returncode != 0:
        sys.stderr.write(f"FAILED: {' '.join(cmd)}\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}\n")
        raise RuntimeError(f"Step failed with exit {proc.returncode}: {' '.join(cmd)}")
    if proc.stdout.strip():
        print(proc.stdout.strip())


def build_manifest() -> dict[str, Any]:
    tracked = [
        "proof.md",
        "README.md",
        "Makefile",
        "LICENSE",
        "CITATION.cff",
        "cpp/pc840_crosscheck.cpp",
        "scripts/common.py",
        "scripts/prove_theorem_1.py",
        "scripts/prove_theorem_2.py",
        "scripts/prove_theorem_3.py",
        "scripts/prove_theorem_4.py",
        "scripts/prove_theorem_5.py",
        "scripts/run_all.py",
        "scripts/verify_all.py",
        "data/results_t1.json",
        "data/results_t2.json",
        "data/results_t3.json",
        "data/results_t4.json",
        "data/results_t5.json",
        "data/results_cpp.json",
        "data/literature_audit.json",
    ]
    files = {}
    for rel in tracked:
        p = REPO_ROOT / rel
        if p.is_file():
            files[rel] = {
                "size_bytes": p.stat().st_size,
                "sha256": sha256_file(p),
            }
    return {
        "problem": "PC-840",
        "schema_version": "1.0",
        "file_count": len(files),
        "files": files,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--pdf-cache", type=Path, default=None)
    parser.add_argument("--skip-manifest", action="store_true")
    args = parser.parse_args()

    py = sys.executable
    run_step([py, "-B", "scripts/prove_theorem_1.py"], REPO_ROOT)
    run_step([py, "-B", "scripts/prove_theorem_2.py"], REPO_ROOT)
    run_step([py, "-B", "scripts/prove_theorem_3.py"], REPO_ROOT)
    run_step([py, "-B", "scripts/prove_theorem_4.py"], REPO_ROOT)

    t5_cmd = [py, "-B", "scripts/prove_theorem_5.py"]
    if args.pdf_cache is not None:
        t5_cmd.extend(["--pdf-cache", str(args.pdf_cache)])
    run_step(t5_cmd, REPO_ROOT)

    cpp_bin = REPO_ROOT / "cpp" / "pc840_crosscheck"
    if not cpp_bin.is_file():
        raise FileNotFoundError(f"Missing compiled binary {cpp_bin}; run `make cpp` first.")
    run_step([str(cpp_bin), str(DATA_DIR / "results_cpp.json")], REPO_ROOT)

    if not args.skip_manifest:
        manifest = build_manifest()
        write_json_canonical(DATA_DIR / "manifest.json", manifest)
        print(f"Manifest written: {manifest['file_count']} files hashed.")


if __name__ == "__main__":
    main()
