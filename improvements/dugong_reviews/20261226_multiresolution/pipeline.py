"""CPU re-evaluation of the frozen scans, numerical decisions and independent checks."""

import argparse
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent


def run(verbose, verify):
    steps = [
        "tracks",
        "families",
        "select_rows",
        "pieces",
        "graph",
        "evaluate",
        "harmonic_audit",
        "cost",
        "controls",
        "concrete",
        "assess_challenge",
        "diagnostics",
        "local_evaluate",
        "listen",
        "review_decision",
    ]
    if verify:
        steps += ["test_science", "verify_inputs", "certify"]
    env = dict(
        os.environ,
        OMP_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        NUMBA_CACHE_DIR=str(HERE / "artifacts/numba"),
    )
    for stage in steps:
        args = [sys.executable, "-B", stage + ".py"]
        r = subprocess.run(args, cwd=HERE, env=env, text=True, stdout=None if verbose else subprocess.PIPE)
        if r.returncode:
            if r.stdout:
                print(r.stdout)
            r.check_returncode()
        print("OK", stage, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verbose", action="store_true")
    parser.add_argument("--skip-checks", action="store_true")
    args = parser.parse_args()
    run(args.verbose, not args.skip_checks)
