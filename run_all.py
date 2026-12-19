# -*- coding: utf-8 -*-
"""
run_all.py

Run the complete re-analysis (scripts 02-06, optionally 01) and then the
output verification tests. All directories come from config.yaml and are
resolved relative to that file, so the repository contains no machine-specific
paths.

Usage
-----
    python run_all.py                      # uses config.yaml next to this file
    python run_all.py --config other.yaml
"""

import argparse
import subprocess
import sys
from pathlib import Path

import yaml

HERE = Path(__file__).resolve().parent
SCRIPTS = HERE / "Scripts"


def rel(cfg_dir, value):
    p = Path(value)
    return p if p.is_absolute() else (cfg_dir / p).resolve()


def run(cmd, log_path, env=None):
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with open(log_path, "w", encoding="utf-8") as log:
        log.write("$ " + " ".join(str(c) for c in cmd) + "\n\n")
        log.flush()
        proc = subprocess.run([str(c) for c in cmd], stdout=log, stderr=subprocess.STDOUT, env=env)
    status = "ok" if proc.returncode == 0 else "FAILED (exit %d)" % proc.returncode
    print("%-45s %s" % (Path(str(cmd[1])).name if len(cmd) > 1 else cmd[0], status))
    return proc.returncode


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default=str(HERE / "config.yaml"))
    ap.add_argument("--skip-tests", action="store_true", help="Run the pipeline only, not tests/verify_outputs.py.")
    args = ap.parse_args()

    cfg_path = Path(args.config).resolve()
    cfg = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
    d = lambda key: rel(cfg_path.parent, cfg[key])
    data, results, figures, logs = d("data_dir"), d("results_dir"), d("figures_dir"), d("log_dir")
    for p in (results, figures, logs):
        p.mkdir(parents=True, exist_ok=True)
    rscript = cfg.get("rscript", "Rscript")
    py = sys.executable

    steps = []
    if not cfg.get("skip_build_raw", True):
        steps.append((py, SCRIPTS / "01_build_cutting_level.py",
                      ["--raw-xlsx", d("raw_xlsx"), "--out", data, "--log", logs / "log_01.txt",
                       "--crosscheck-out", logs / "summary_sheet_crosscheck_mismatches.csv"]))
    steps += [
        (py, SCRIPTS / "02_qc_and_aggregate.py", ["--data", data, "--results", results]),
        (rscript, SCRIPTS / "03_main_models.R", ["--data", data, "--results", results, "--log", logs / "log_03.txt"]),
        (rscript, SCRIPTS / "04_block_heritability_sensitivity.R", ["--data", data, "--results", results, "--log", logs / "log_04.txt"]),
        (py, SCRIPTS / "05_stability_indices.py", ["--data", data, "--results", results]),
        (py, SCRIPTS / "06_make_figures.py", ["--data", data, "--results", results, "--out", figures]),
    ]
    rc = 0
    for i, (exe, script, extra) in enumerate(steps):
        rc |= run([exe, script] + extra, logs / ("run_%02d.log" % (i + 1)))
        if rc:
            print("Stopped: script %s failed. See the log listed above." % script.name)
            return rc
    if not args.skip_tests:
        rc |= run([py, HERE / "tests" / "verify_outputs.py", "--data", data, "--results", results,
                   "--figures", figures, "--repo", HERE], logs / "run_tests.log")
    return rc


if __name__ == "__main__":
    sys.exit(main())
