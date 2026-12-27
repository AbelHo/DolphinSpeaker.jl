"""Verify the historical 33-file detector API after history edits, without changing tracked files."""

from hashlib import sha256
from pathlib import Path
import json
import subprocess
import sys

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent / "20261213_contour_identity"
ALT = "90141d011b77a8a034193aeff5b95d1fbee134ba"


def restore():
    sys.path.insert(0, str(STUDY))
    import frozen_sources as frozen

    expected = json.loads(frozen.PIN.read_text())
    assert len(expected) == 33
    dest = STUDY / "artifacts" / "runtime" / frozen.REV[:12] / frozen.REL
    for name, digest in expected.items():
        if Path(name).name != name or not name.endswith(".py"):
            raise ValueError("Expected Python source basename")
        filename = dest / name
        if filename.is_file() and frozen.file_hash(filename) == digest:
            continue
        live = frozen.ORIGINAL / name
        if live.is_file() and frozen.file_hash(live) == digest:
            continue
        for ref in (ALT, frozen.REV):
            ans = subprocess.run(
                ["git", "show", f"{ref}:{frozen.REL / name}"], capture_output=True, cwd=frozen.REPO
            )
            if ans.returncode == 0 and sha256(ans.stdout).hexdigest() == digest:
                dest.mkdir(parents=True, exist_ok=True)
                if filename.is_symlink() or filename.exists():
                    raise ValueError("Conflicting cached source. Use an isolated replay checkout.")
                filename.write_bytes(ans.stdout)
                break
        else:
            raise RuntimeError("No matching historical source for " + name)
    restored = frozen.recover()
    assert all(frozen.file_hash(restored / k) == v for k, v in expected.items())
    return restored


if __name__ == "__main__":
    restore()
    print("All 33 historical module digests agree.")
