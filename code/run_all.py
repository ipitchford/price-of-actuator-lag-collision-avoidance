# SPDX-License-Identifier: MIT
"""Run every check of the paper and record the outputs in results/.

    python3 -B run_all.py            all checks and figures (about 15 minutes with 4 workers)
    python3 -B run_all.py --quick    omit the two slow interval bounds at S = 8 (about 6 minutes)

The interval certificates need only the standard library.  The other steps need the packages in
requirements.txt.  The last line is ALL CHECKS PASSED only if every step exited with status 0.
"""
import argparse
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
RESULTS = HERE/"results"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()
    RESULTS.mkdir(exist_ok=True)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    for key in ("OMP", "OPENBLAS", "MKL", "VECLIB", "NUMEXPR"):
        env[key + ("_MAXIMUM_THREADS" if key == "VECLIB" else "_NUM_THREADS")] = "1"
    flags = ["-B"] + (["-" + "O"*sys.flags.optimize] if sys.flags.optimize else [])
    cert = ["certificates.py", "--workers", str(args.workers)] + (["--skip-s8"] if args.quick else [])
    steps = [("certificates", cert), ("threshold_orbit", ["threshold_orbit.py"]),
             ("price_law_checks", ["price_law_checks.py"]), ("paper_numbers", ["paper_numbers.py"]),
             ("make_figures", ["make_figures.py"])]
    lines = [f"python {platform.python_version()}, optimize flag {sys.flags.optimize}, "
             f"{platform.system()} {platform.machine()}, mode {'quick' if args.quick else 'full'}"]
    failed = []
    for name, cmd in steps:
        start = time.perf_counter()
        p = subprocess.run([sys.executable, *flags, *cmd], cwd=HERE, env=env,
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        (RESULTS/f"{name}.txt").write_text(p.stdout, encoding="utf-8")
        last = (p.stdout.strip().splitlines() or [""])[-1]
        status = "PASS" if p.returncode == 0 else f"FAIL (exit {p.returncode})"
        if p.returncode:
            failed.append(name)
        lines.append(f"{name:18s} {status:14s} {time.perf_counter() - start:7.0f} s   {last}")
        print(lines[-1], flush=True)
    lines.append("FAILED: " + ", ".join(failed) if failed else "ALL CHECKS PASSED")
    print(lines[-1])
    (RESULTS/"run_all.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
