"""Reconstruct the post-scan experiment in an empty workspace. Require a byte-for-byte match."""

from pathlib import Path
import hashlib
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent


def hashes(root):
    return {
        str(p.relative_to(root)): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in root.rglob("*")
        if p.is_file()
    }


def main():
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        work = root / HERE.name
        work.mkdir()
        for name in ["20261213_contour_identity", "20261226_owner_audit"]:
            old = root / name
            old.mkdir()
            (old / "results").symlink_to(HERE.parent / name / "results", target_is_directory=True)
        shutil.copyfile(
            HERE.parent / "20261213_contour_identity/spec.json",
            root / "20261213_contour_identity/spec.json",
        )
        for script in HERE.iterdir():
            if script.is_file() and script.suffix in (".py", ".md", ".in"):
                shutil.copyfile(script, work / script.name)
        (work / "baseline").mkdir()
        for label in ["ledger", "bounds", "references"]:
            name = label + ".tsv"
            shutil.copyfile(HERE / "baseline" / name, work / "baseline" / name)
        dest = work / "results"
        dest.mkdir()
        # Only immutable acquisition data. All derived estimates and geometry must be reconstructed.
        inputs = [
            "scan",
            "physical",
            "challenge",
            "restricted",
            "scan_spec.json",
            "scan_index.json",
            "pilot.json",
            "feature_replay.json",
            "physical_scan.json",
            "physical.json",
            "local_scan.json",
            "challenge.json",
            "probe_truth.npz",
            "listening_maps.json",
            "listening_maps.npz",
            "june_b2/frozen_scores.npz",
            "april_b/frozen_scores.npz",
        ]
        for name in inputs:
            src = HERE / "results" / name
            target = dest / name
            target.parent.mkdir(exist_ok=True, parents=True)
            if src.is_dir():
                shutil.copytree(src, target)
            else:
                shutil.copyfile(src, target)
        before = hashes(dest)
        subprocess.run([sys.executable, "-B", "pipeline.py"], cwd=work, check=True)
        expected = hashes(HERE / "results")
        seen = hashes(dest)
        diff = [k for k in sorted(set(expected) | set(seen)) if expected.get(k) != seen.get(k)]
        print(
            "Archived inputs",
            len(before),
            "rebuilt",
            len(seen) - len(before),
            "total",
            len(seen),
            "mismatches",
            diff,
        )
        assert not diff


if __name__ == "__main__":
    main()
