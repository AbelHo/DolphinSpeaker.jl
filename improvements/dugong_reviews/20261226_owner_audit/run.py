"""Rebuild the retrospective results in this directory only. No new fits or scans."""

import argparse
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--replay-pairs",
        action="store_true",
        help="also reprocess the local untracked synthetic stimuli and both frozen scans",
    )
    parser.add_argument(
        "--waveforms",
        choices=("archived", "cache", "raw"),
        default="archived",
        help="re-evaluate committed block scores, recompute from local PCM cache or reread clips",
    )
    parser.add_argument("--verbose", action="store_true")
    args = parser.parse_args()
    scripts = ["review", "screen", "evaluate", "capacity", "highlights", "visibility", "check_highlights"]
    if args.replay_pairs:
        scripts.append("intervene")
    if args.waveforms == "raw":
        scripts.extend(["prepare_mask", "background"])
    if args.waveforms != "archived":
        scripts.extend(["masked", "masked_corrected"])
    scripts.extend(
        [
            "transfer",
            "check_transfer",
            "exports",
            "sensitivity",
            "coherence",
            "oracle",
            "fuse",
            "check_fusion",
            "analyze_masked",
            "support",
            "companions",
            "dashboard",
            "test_contract",
            "verify",
            "verify_intervals",
            "verify_support",
            "verify_without_review",
        ]
    )
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
    for name in scripts:
        command = [sys.executable, "-B", name + ".py"]
        if name == "masked_corrected":
            command = [sys.executable, "-B", "masked.py", "--corrected"]
        if name == "visibility" and args.replay_pairs:
            command.append("--probes")
        result = subprocess.run(
            command, cwd=HERE, env=env, stdout=None if args.verbose else subprocess.PIPE, text=True
        )
        if result.returncode:
            if result.stdout:
                print(result.stdout)
            result.check_returncode()
        print("OK", name, flush=True)


if __name__ == "__main__":
    main()
