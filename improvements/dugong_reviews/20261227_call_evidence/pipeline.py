"""Rebuild compact results from the local April archive. No downloads and no creation of new annotations."""

from pathlib import Path
import argparse
import os
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
STAGES = (
    "bottleneck.py",
    "corroborate.py",
    "accounting.py",
    "allocate.py",
    "compare.py allocation",
    "acoustics.py",
    "fit_families.py",
    "choices.py",
    "audit_models.py",
    "compare.py ranked",
    "clarity.py",
    "boundaries.py",
    "raw_pairs.py",
    "assess_gaps.py",
    "look_across.py",
    "assess_forecast.py",
    "pair_ears.py",
    "pair_metrics.py",
    "regions.py --audio",
    "count_regions.py",
    "stop_pairs.py",
    "reproject.py",
    "band_options.py",
    "band_metrics.py",
    "contrasts.py",
    "verify_counts.py",
    "test_contract.py",
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--first", choices=STAGES, default=STAGES[0])
    parser.add_argument("--last", choices=STAGES, default=STAGES[-1])
    parser.add_argument("--no-review", action="store_true", help="omit the optional human clarity summary")
    parser.add_argument("--jobs", type=int, default=3)
    parser.add_argument(
        "--cached", action="store_true", help="reuse fits and waveform results from a local full run"
    )
    parser.add_argument("--verbose", action="store_true")
    args = parser.parse_args()
    assert __debug__ and args.jobs > 0 and STAGES.index(args.first) <= STAGES.index(args.last)
    env = os.environ.copy()
    output = Path(os.environ.get("EVIDENCE_STORE", HERE / "artifacts")).resolve()
    tables = Path(os.environ.get("EVIDENCE_TABLES", HERE / "summary")).resolve()
    logs = output / "logs"
    for d in (logs, tables, output / "numba"):
        d.mkdir(parents=True, exist_ok=True)
    env.update(
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        PYTHONDONTWRITEBYTECODE="1",
        NUMBA_CACHE_DIR=str(output / "numba"),
        EVIDENCE_STORE=str(output),
        EVIDENCE_TABLES=str(tables),
    )
    for stage in STAGES[STAGES.index(args.first) : STAGES.index(args.last) + 1]:
        if args.no_review and stage == "clarity.py":
            continue
        if args.cached and stage in (
            "fit_families.py",
            "raw_pairs.py",
            "look_across.py",
            "stop_pairs.py",
            "reproject.py",
        ):
            continue
        cmd = stage.split()
        if stage == "fit_families.py":
            cmd += ["--jobs", str(args.jobs)]
        if args.cached and stage == "regions.py --audio":
            cmd = cmd[:1]
        log = logs / ("_".join(cmd) + ".log")
        started = time.monotonic()
        print("running", stage, flush=True)
        with log.open("wb") as f:
            task = subprocess.run(
                [sys.executable, "-B", "-u", "guarded.py", *cmd],
                cwd=HERE,
                env=env,
                stdout=f,
                stderr=subprocess.STDOUT,
            )
        if task.returncode or args.verbose:
            print(log.read_text())
        task.check_returncode()
        print("  ok", round(time.monotonic() - started, 1), "seconds", flush=True)


if __name__ == "__main__":
    main()
