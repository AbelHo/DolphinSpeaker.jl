"""Rebuild selection in a temporary tree with no human review, judges, audit keys or reference tables."""

from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from shared import BASE, HERE, LAB, OUT, POOLS, save, sha


def replay(dst):
    code = dst / HERE.name
    old = dst / BASE.name
    code.mkdir()
    old.mkdir()
    (code / "results").mkdir()
    for name in [
        "shared.py",
        "screen.py",
        "transfer.py",
        "capacity.py",
        "matches.py",
        "highlights.py",
        "visibility.py",
        "fuse.py",
        "exports.py",
        "DESIGN.md",
        "TRANSFER.md",
        "HIGHLIGHTS.md",
        "VISIBILITY.md",
        "FUSION.md",
    ]:
        shutil.copyfile(HERE / name, code / name)
    shutil.copyfile(OUT / "probes.tsv", code / "results/probes.tsv")
    shutil.copyfile(BASE / "spec.json", old / "spec.json")
    inputs = [LAB / "manifest.json"]
    artifacts = [
        "pairs.npz",
        "fusion.npz",
        "fused.tsv",
        "selection.json",
        "transfer.json",
        "paired.json",
        "highlights.json",
        "visibility.json",
    ]
    for p in POOLS:
        inputs.extend(
            [
                LAB / "tracks" / f"{p}.npz",
                LAB / "projection" / f"{p}.json",
                LAB / "projection" / f"{p}.npz",
                LAB / "rank" / p / "predictions.npz",
                LAB / "rank" / p / "calibration.npz",
                LAB / "rank" / p / "fits.json",
                LAB / "routing" / p / "predictions.npz",
                LAB / "routing" / p / "cuts.json",
            ]
        )
        artifacts.extend(
            [
                f"{p}/{v}"
                for v in [
                    "queues.npz",
                    "order.npz",
                    "cues.npz",
                    "highlights.npz",
                    "visibility.npz",
                    "transfer.npz",
                    "broad_decisions.tsv",
                    "score_peak.tsv",
                ]
            ]
        )
    for src in inputs:
        target = old / src.relative_to(BASE)
        target.parent.mkdir(exist_ok=True, parents=True)
        target.symlink_to(src)
    # Archive files also contain legacy metadata. Deny reads of the track label array itself.
    runner = """
import runpy,sys,numpy as np
original=np.lib.npyio.NpzFile.__getitem__
def checked(self,key):
    if str(key) in ['word','word.npy']:
        raise AssertionError('track labels unavailable')
    return original(self,key)
np.lib.npyio.NpzFile.__getitem__=checked
runpy.run_path(sys.argv[1],run_name='__main__')
"""
    for step in ("screen", "transfer", "highlights", "visibility", "fuse", "exports"):
        subprocess.run(
            [sys.executable, "-B", "-c", runner, step + ".py"], cwd=code, check=True, stdout=subprocess.PIPE
        )
    hashes = {}
    for item in artifacts:
        assert sha(code / "results" / item) == sha(OUT / item), item
        hashes[item] = sha(OUT / item)
    assert not (code / "inputs").exists() and not (old / "results" / "audit_route").exists()
    return hashes


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        result = replay(Path(tmp))
    save("without_review.json", dict(products=len(result), sha256=result))
    print(len(result), "unchanged files without access to ratings or evaluation tables")
