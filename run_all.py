#!/usr/bin/env python3
"""
Master Runner for Punjab GIS & Spatial Econometrics Pipeline (Stages 01 -> 04)
==============================================================================
Project Root: C:\\Users\\gkd\\Downloads\\punjab_project

Cleans any legacy/stray draft files, executes scripts 01 -> 04 sequentially,
and prints a final audit table of every file created inside output\\.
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
        return script_name, f"ERROR", elapsed


def print_output_audit(logger) -> None:
    """Print an explicit audit table of every file created inside output\\."""
    logger.info("============================================================")
    logger.info("FINAL OUTPUT AUDIT (output\\)")
    logger.info("============================================================")
    if not config.OUTPUT_DIR.exists():
        logger.warning("output\\ directory does not exist.")
        return

    files = sorted([p for p in config.OUTPUT_DIR.rglob("*") if p.is_file()])
    if not files:
        logger.warning("No files found inside output\\.")
        return

    total_kb = 0.0
    print(f"\n{'File Path (relative to output\\)':<58} | {'Ext':<6} | {'Size (KB)':>10}")
    print("-" * 82)
    for f in files:
        rel = str(f.relative_to(config.OUTPUT_DIR))
        kb = f.stat().st_size / 1024.0
        total_kb += kb
        print(f"{rel:<58} | {f.suffix:<6} | {kb:10.2f}")
    print("-" * 82)
    print(f"Total files in output\\: {len(files)} | Total size: {total_kb:.2f} KB ({total_kb / 1024.0:.2f} MB)\n")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run Punjab GIS Pipeline scripts 01 -> 04 and audit output\\."
    )
    parser.add_argument(
        "--clean",
        action="store_true",
        help="Delete data\\ and output\\ before running, in addition to removing stray legacy files.",
    )
    parser.add_argument(
        "--skip-download",
        action="store_true",
        help="Skip 01_download_all.py if data\\raw and data\\processed are already populated.",
    )
    parser.add_argument(
        "--allow-insecure-gov-ssl",
        action="store_true",
        help="Pass --allow-insecure-gov-ssl to 01_download_all.py for Indian gov portals.",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    config.cleanup_legacy_artifacts(clean_data=args.clean)
    config.ensure_directories()
    logger = config.setup_logging("run_all")

    plan: List[Tuple[str, List[str]]] = []
    if not args.skip_download:
        dl_args: List[str] = []
        if args.allow_insecure_gov_ssl:
            dl_args.append("--allow-insecure-gov-ssl")
        plan.append(("01_download_all.py", dl_args))

    plan.extend(
        [
            ("02_gee_extract.py", []),
            ("03_analysis.py", []),
            ("04_maps_and_charts.py", []),
        ]
    )

    results = [run_step(name, step_args, logger) for name, step_args in plan]

    logger.info("============================================================")
    logger.info("EXECUTION SUMMARY")
    logger.info("============================================================")
    for name, status, secs in results:
        logger.info("  %-26s | %-12s | %6.1f s", name, status, secs)

    print_output_audit(logger)
    return 1 if any(status != "OK" for _, status, _ in results) else 0


if __name__ == "__main__":
    sys.exit(main())
