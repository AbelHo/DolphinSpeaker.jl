"""Make every file of this folder that is not in git: artifacts/, data/, figures/, examples/, listen.html and vetting/.

    /home/spin/miniconda3/bin/python scripts/rebuild.py      # about 25 minutes with the GPU. Finished parts are kept

Needs the drive with the recordings, and these files of earlier folders that are not in git either. Each is made by the
commands in its own folder's REPRODUCE.md or DEVELOPMENT.md:

    dugong_contour_verifier_20261203/artifacts/{inventory,annotations}.json and artifacts/evaluation/
    20261212_signal_machine/artifacts/heard/{april_b,june_b2,april_b_on_june}/
    20261213_contour_identity/results/rank/{april_b,june_b2}/predictions.npz

An existing listening test is never drawn again, so your verdicts are safe. The verdicts themselves cannot be made again:
without vetting/june_reel.Table.1.selections_ABEL.txt everything that rests on them is left out.
Version 2's run over all three deployments is read from the drive. If it is not there, it is made here, which takes another 17 minutes.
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
        log = logs / ("_".join(c).replace(".py", "").replace("/", "")[-80:] + ".txt")
        jobs.append((c, log, subprocess.Popen([sys.executable, *(["-c", c[1]] if c[0] == "-c" else [str(HERE / "scripts" / c[0]), *c[1:]])], cwd=HERE / "scripts", env=ENV, stdout=log.open("w"), stderr=subprocess.STDOUT)))
    failed = [(c, log) for c, log, j in jobs if j.wait()]
    if failed:
        sys.exit("\n".join(f"failed: {' '.join(c)}, see {log}" for c, log in failed))
    print("done:", ", ".join(" ".join(c) for c in commands), flush=True)


SCRIPTS, TOOL = HERE / "scripts", HERE.parent / "20261212_signal_machine" / "find_calls2.py"
sys.path.insert(0, str(SCRIPTS))
for d in ("data", "examples", "figures", "vetting"):
    (HERE / d).mkdir(exist_ok=True)
together(("other_places.py", "heard", "LGK2021", "LGK2025"), ("other_places.py", "heard", "LGK2023", "PerlisKedah2022", "Sc1", "Sc6"),
         ("-c", "import common; common.april('april_b')"), ("-c", "import common; common.april('june_b2')"))
todo = [str(n) for n in range(14) if not (HERE / "artifacts" / "loud" / f"{n}.json").exists()]
together(("other_places.py", "scores"), *[("how_loud.py", *todo[i::3]) for i in range(3) if todo[i::3]])
todo = [str(n) for n in range(14) if not (HERE / "artifacts" / "loud_v2" / f"{n}.json").exists()]
if todo:
    together(*[("how_loud.py", "v2", *todo[i::3]) for i in range(3) if todo[i::3]])
together(("teach.py", "run"), *[("scrambled.py", m) for m in ("april", "june") if not (HERE / "artifacts" / "scrambled" / f"{m}.json").exists()])
todo = [str(n) for n in range(15) if not (HERE / "artifacts" / "among_dolphins" / f"{n}.json").exists()]
if todo:
    together(*[("among_dolphins.py", *todo[i::3]) for i in range(3) if todo[i::3]])
if not (HERE / "vetting" / "june_reel.Table.1.selections.txt").exists():
    together(("vetting.py", "draw"))
answered = (HERE / "vetting" / "june_reel.Table.1.selections_ABEL.txt").exists()
together(("check_june.py",), ("ratings.py",), ("repeats.py",), ("teach.py", "report"), ("other_places.py", "report"), ("how_loud.py", "report"), ("how_loud.py", "report", "v2"), ("scrambled.py", "report"), ("among_dolphins.py", "report"), ("examples.py",))
if answered:
    import version2
    if not (HERE / "vetting" / "june_second_look.flac").exists():
        together(("vetting.py", "again"))
    together(("june_verdicts.py",), ("fixes.py",), ("version2.py", "make"))
    if not any((p / "D1_180626" / "calls.csv").exists() for p in version2.RUNS):
        together(*[(str(TOOL), "run", str(version2.recordings() / d), str(version2.RUNS[1] / d)) for d in ("D1_080426", "D1_120426", "D1_180626")])
    together(("version2.py", "accept"))
together(("figures.py", *(("progress", "ratings", "verdicts", "loud", "diary", "sounds") if answered else ("progress", "ratings", "loud", "sounds"))))
