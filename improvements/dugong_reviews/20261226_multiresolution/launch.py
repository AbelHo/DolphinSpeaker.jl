"""One-shot detached user service for a checkpointed scan. No timers or restart loops."""

import os
import sys
import subprocess

from lab import CACHE, HERE
from runlog import incident


def main():
    label = sys.argv[1]
    assert label.replace("-", "").isalnum()
    unit = "dugong-multi-" + label
    log = CACHE / "logs" / (label + ".log")
    if len(sys.argv) > 2 and sys.argv[2] == "ended":
        if os.getenv("SERVICE_RESULT") != "success":
            tail = log.read_bytes()[-3500:].decode(errors="replace") if log.exists() else ""
            incident(
                "detached " + unit,
                RuntimeError(
                    str(os.getenv("SERVICE_RESULT")) + " " + str(os.getenv("EXIT_STATUS")) + " " + tail
                ),
            )
        return
    args = [
        "systemd-run",
        "--user",
        "--collect",
        "--unit=" + unit,
        "--property=MemoryMax=18G",
        "--property=MemorySwapMax=0",
        "--property=OOMPolicy=kill",
        f"--property=WorkingDirectory={HERE}",
        f"--property=StandardOutput=append:{log}",
        f"--property=StandardError=append:{log}",
        f"--property=ExecStopPost={sys.executable} -B {HERE / 'launch.py'} {label} ended",
    ]
    for k in [
        "HOME",
        "PATH",
        "CUDA_VISIBLE_DEVICES",
        "CUDA_CACHE_PATH",
        "DUGONG_AUDIO",
        "PYTORCH_KERNEL_CACHE_PATH",
        "LD_LIBRARY_PATH",
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMBA_CACHE_DIR",
    ]:
        if k in os.environ:
            args.append(f"--setenv={k}={os.environ[k]}")
    stages = {
        "scan": "scan.py",
        "physical": "physical.py",
        "challenge": "challenge.py",
        "analysis": "pipeline.py",
    }
    stage = sys.argv[2] if len(sys.argv) > 2 and sys.argv[2] in stages else None
    script = stages[stage or "scan"]
    tail = sys.argv[3:] if stage else sys.argv[2:]
    subprocess.run(args + [sys.executable, "-B", "-u", str(HERE / script), *tail], check=True)
    subprocess.run(["systemctl", "--user", "show", unit, "-p", "MainPID"], check=True)


if __name__ == "__main__":
    main()
