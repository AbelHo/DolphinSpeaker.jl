"""Make every file of this folder that is not in git: artifacts/, data/, figures/, examples/, listen.html and vetting/.

    /home/spin/miniconda3/bin/python scripts/rebuild.py      # about 11 minutes with the GPU. Finished parts are kept

Needs the drive with the recordings, and these files of earlier folders that are not in git either. Each is made by the
commands in its own folder's REPRODUCE.md or DEVELOPMENT.md:

    dugong_contour_verifier_20261203/artifacts/{inventory,annotations}.json and artifacts/evaluation/
    20261212_signal_machine/artifacts/heard/{april_b,june_b2,april_b_on_june}/
    20261213_contour_identity/results/rank/{april_b,june_b2}/predictions.npz

An existing listening test is never drawn again, so your verdicts are safe.
"""
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parents[1]
ENV = dict(os.environ, OMP_NUM_THREADS="4", OPENBLAS_NUM_THREADS="4", PYTHONDONTWRITEBYTECODE="1")


def together(*commands):
    """Run at the same time, stop if one fails. Output goes to artifacts/logs/."""
    logs = HERE / "artifacts" / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    jobs = []
    for c in commands:
        log = logs / ("_".join(c).replace(".py", "").replace("/", "")[:80] + ".txt")
        jobs.append((c, log, subprocess.Popen([sys.executable, *(["-c", c[1]] if c[0] == "-c" else [str(HERE / "scripts" / c[0]), *c[1:]])], cwd=HERE / "scripts", env=ENV, stdout=log.open("w"), stderr=subprocess.STDOUT)))
    failed = [(c, log) for c, log, j in jobs if j.wait()]
    if failed:
        sys.exit("\n".join(f"failed: {' '.join(c)}, see {log}" for c, log in failed))
    print("done:", ", ".join(" ".join(c) for c in commands), flush=True)


for d in ("data", "examples", "figures", "vetting"):
    (HERE / d).mkdir(exist_ok=True)
together(("other_places.py", "heard", "LGK2021", "LGK2025"), ("other_places.py", "heard", "LGK2023", "PerlisKedah2022", "Sc1", "Sc6"),
         ("-c", "import common; common.april('april_b')"), ("-c", "import common; common.april('june_b2')"))
todo = [str(n) for n in range(14) if not (HERE / "artifacts" / "loud" / f"{n}.json").exists()]
together(("other_places.py", "scores"), *[("how_loud.py", *todo[i::3]) for i in range(3) if todo[i::3]])
together(("teach.py", "run"))
together(("check_june.py",), ("ratings.py",), ("repeats.py",), ("fixes.py",), ("teach.py", "report"), ("other_places.py", "report"), ("how_loud.py", "report"), ("examples.py",))
together(("figures.py",))
if not (HERE / "vetting" / "june_reel.Table.1.selections.txt").exists():
    together(("vetting.py", "draw"))
