"""Verify an offline rebuild from the small archived inputs, outside the working directory."""

import hashlib
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


def manifest(root):
    return {
        str(f.relative_to(root)): hashlib.sha256(f.read_bytes()).hexdigest()
        for f in root.rglob("*")
        if f.is_file()
    }


def main():
    src = Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        dest = root / src.name
        dest.mkdir()
        for p in src.iterdir():
            if p.is_file() and p.suffix in [".py", ".md", ".in"]:
                shutil.copyfile(p, dest / p.name)
        shutil.copytree(src / "inputs", dest / "inputs")
        out = dest / "results"
        out.mkdir()
        for name in [
            "probes.tsv",
            "interventions.tsv",
            "intervention_sources.json",
            "masked_input.json",
            "masked_scores.npz",
            "masked_receipt.json",
            "corrected_scores.npz",
            "corrected_receipt.json",
            "background.npz",
            "background.json",
        ]:
            shutil.copyfile(src / "results" / name, out / name)
        old = root / "20261213_contour_identity"
        old.mkdir()
        for name in ["spec.json", "AUDIT.md", "ROUTE_AUDIT.md", "DIAGNOSTICS.md"]:
            shutil.copyfile(src.parent / old.name / name, old / name)
        (old / "results").symlink_to(src.parent / old.name / "results", target_is_directory=True)
        subprocess.run([sys.executable, "-B", "run.py"], cwd=dest, check=True)
        original = manifest(src / "results")
        rebuilt = manifest(out)
        changed = [k for k in set(original) | set(rebuilt) if original.get(k) != rebuilt.get(k)]
        print(
            "Offline replay", len(original), "files including 10 archived inputs. Changed:", sorted(changed)
        )
        assert original == rebuilt


if __name__ == "__main__":
    main()
