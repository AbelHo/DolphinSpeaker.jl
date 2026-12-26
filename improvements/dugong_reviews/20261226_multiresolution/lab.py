"""Local data contract. No evaluation tables or human labels in the detector path."""

import hashlib
import json
import os
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
STUDY = HERE.parent / "20261213_contour_identity"
OLD = STUDY / "results"
AUDIT = HERE.parent / "20261226_owner_audit" / "results"
OUT = HERE / "results"
CACHE = HERE / "artifacts"
SR = 48000
POOLS = ("june_b2", "april_b")
VIEWS = ("short256", "short512", "long64", "long192")
CONDITIONS = ("real", "null")


def sha(p):
    with Path(p).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read(p):
    return json.loads(Path(p).read_bytes())


def encode(x):
    if isinstance(x, np.generic):
        return x.item()
    if isinstance(x, np.ndarray):
        return x.tolist()
    if isinstance(x, Path):
        return str(x)
    raise TypeError(type(x))


def save(p, x):
    p.parent.mkdir(exist_ok=True, parents=True)
    tmp = p.with_suffix("." + str(os.getpid()) + ".tmp")
    tmp.write_text(json.dumps(x, default=encode, sort_keys=True, indent=2, allow_nan=False) + "\n")
    tmp.replace(p)


def arrays(p, **kw):
    p.parent.mkdir(exist_ok=True, parents=True)
    assert all(np.asarray(x).dtype != object for x in kw.values())
    tmp = p.with_suffix("." + str(os.getpid()) + ".tmp.npz")
    np.savez_compressed(tmp, **kw)
    tmp.replace(p)


def load(p, keys=None):
    with np.load(p, allow_pickle=False) as z:
        return {k: z[k] for k in (z.files if keys is None else keys)}


def inventory():
    return {
        k: v for k, v in read(OLD / "manifest.json")["recordings"].items() if v.get("group") in set("ABCD")
    }


def ear_source():
    sys.path.insert(0, str(STUDY))
    from frozen_sources import recover

    code = recover()
    sys.path.insert(0, str(code))
    return code


def audio_root():
    hints = [os.environ.get("DUGONG_AUDIO")] + [
        f"/media/spin/{x}/data/marecet/Acoustics-Abel/Hydromoth - PAM/DRC - dugong"
        for x in ["anas", "anas2"]
    ]
    test = min(inventory())
    for root in hints:
        if root and (Path(root) / test).is_file():
            return Path(root)
    raise FileNotFoundError("Set DUGONG_AUDIO to the April FLAC root")


def source_id(names):
    return {name: sha(HERE / name) for name in names}
