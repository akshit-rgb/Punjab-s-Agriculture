#!/usr/bin/env python3
"""
Master Runner for Punjab GIS & Spatial Econometrics Pipeline (Stages 01 -> 04)
==============================================================================
Project Root: C:\\Users\\gkd\\Downloads\\punjab_project

Cleans any legacy/stray draft files, executes scripts 01 -> 04 sequentially,
and prints a clean mandatory audit table of every file in output\\ and docs\\.
"""

from __future__ import annotations

import argparse
import subprocess
import sys
import time
from pathlib import Path
from typing import List, Tuple

BASE_DIR = Path(r"C:\Users\gkd\Downloads\punjab_project")
if str(BASE_DIR) not in sys.path:
    sys.path.insert(0, str(BASE_DIR))

import config  # noqa: E402


def run_step(script_name: str, extra_args: List[str], logger) -> Tuple[str, str, float]:
    script_path = config.SCRIPTS_DIR / script_name
    if not script_path.exists():
        logger.error("Missing script: %s", script_path)
        return script_name, "MISSING", 0.0

    cmd = [sys.executable, str(script_path), *extra_args]
    logger.info("------------------------------------------------------------")
    logger.info("RUNNING: %s", " ".join(cmd))
    t0 = time.perf_counter()
    try:
        proc = subprocess.run(cmd, cwd=str(config.BASE_DIR), check=False)
        elapsed = time.perf_counter() - t0
        status = "OK" if proc.returncode == 0 else f"EXIT_{proc.returncode}"
        if proc.returncode == 0:
            logger.info("COMPLETED %s in %.1f s", script_name, elapsed)
        else:
            logger.error("FAILED %s (exit=%d) after %.1f s", script_name, proc.returncode, elapsed)
        return script_name, status, elapsed
    except Exception as exc:
        elapsed = time.perf_counter() - t0
        logger.exception("EXCEPTION in %s: %s", script_name, exc)
        return script_name, "ERROR", elapsed


def print_output_audit(logger) -> bool:
    """Print Filename, Folder, and Size (KB) for every file in output\\ and docs\\."""
    logger.info("============================================================")
    logger.info("MANDATORY OUTPUT AUDIT (output\\ & docs\\)")
    logger.info("============================================================")

    files: List[Path] = []
    for root in (config.OUTPUT_DIR, config.DOCS_DIR):
        if root.exists():
            files.extend([p for p in root.rglob("*") if p.is_file()])
    files.sort()

    if not files:
        logger.warning("No output files found inside output\\ or docs\\.")
        return False

    print(f"\n{'Filename':<48} | {'Folder':<24} | {'Size (KB)':>10}")
    print("-" * 88)
    total_kb = 0.0
    zero_byte = 0
    for f in files:
        rel_folder = str(f.parent.relative_to(config.BASE_DIR))
        kb = f.stat().st_size / 1024.0
        total_kb += kb
        if f.stat().st_size == 0 and f.name != ".nojekyll":
            zero_byte += 1
        print(f"{f.name:<48} | {rel_folder:<24} | {kb:10.2f}")
    print("-" * 88)
    print(f"Total files: {len(files)} | Total size: {total_kb:.2f} KB ({total_kb / 1024.0:.2f} MB) | Empty files (excl .nojekyll): {zero_byte}\n")
    return zero_byte == 0


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Run Punjab GIS Pipeline scripts 01 -> 04 and audit deliverables.")
    p.add_argument("--clean", action="store_true", help="Reset data\\, output\\, and docs\\maps|charts before running.")
    p.add_argument("--skip-download", action="store_true", help="Skip 01_download_all.py if data is ready.")
    p.add_argument("--strict-gov-ssl", action="store_true", help="Enforce strict TLS on gov portals instead of passing --allow-insecure-gov-ssl.")
    return p.parse_args()


def main() -> int:
    args = parse_args()
    config.cleanup_legacy_artifacts(clean_data=args.clean)
    config.ensure_directories()
    logger = config.setup_logging("run_all")

    plan: List[Tuple[str, List[str]]] = []
    if not args.skip_download:
        dl_args = [] if args.strict_gov_ssl else ["--allow-insecure-gov-ssl"]
        plan.append(("01_download_all.py", dl_args))

    plan.extend([
        ("02_gee_extract.py", []),
        ("02b_data_quality_audit.py", []),
        ("03_analysis.py", []),
        ("04_maps_and_charts.py", []),
    ])

    results = [run_step(name, step_args, logger) for name, step_args in plan]
    logger.info("============================================================")
    logger.info("EXECUTION SUMMARY")
    logger.info("============================================================")
    for name, status, secs in results:
        logger.info("  %-26s | %-12s | %6.1f s", name, status, secs)

    audit_ok = print_output_audit(logger)
    return 1 if (any(s != "OK" for _, s, _ in results) or not audit_ok) else 0


if __name__ == "__main__":
    sys.exit(main())
