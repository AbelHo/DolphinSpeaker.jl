"""Read-only access to the archived April experiment. No external detector imports."""

import csv
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "20261213_contour_identity"
LAB = BASE / "results"
AUD = LAB / "audit_route"
OUT = HERE / "results"
OWNER = HERE / "inputs/owner-20261218.json"
HASH = "fea0b02f40ee93a1dc54a51014a84f5deecb041dcecf6c92b97005df7c5eac50"
SHEETS = "e7a3114fc96e4a666a35ded082b22437cda41c3ba28432943cc7f22c8f06bc26"
POOLS = ("june_b2", "april_b")
CODES = dict(C="Clear", P="Possible", N="No call", O="Other tonal", H="Speech or handling", U="Unresolved")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def load(path, names=None):
    with np.load(path, allow_pickle=False) as data:
        return {k: data[k] for k in (data.files if names is None else names)}


def encode(x):
    if isinstance(x, np.generic):
        return x.item()
    if isinstance(x, np.ndarray):
        return x.tolist()
    raise TypeError(type(x))


def save(name, data):
    path = OUT / name
    path.parent.mkdir(exist_ok=True, parents=True)
    path.write_text(json.dumps(data, indent=2, default=encode, sort_keys=True, allow_nan=False) + "\n")


def table(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write(name, rows):
    path = OUT / name
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def inventory():
    return {
        k: v for k, v in read(LAB / "manifest.json")["recordings"].items() if v.get("group") in set("ABCD")
    }


def owner(path=OWNER):
    """Reject malformed or ambiguous exports before alignment, including duplicate JSON keys."""

    def unique(kv):
        d = dict(kv)
        if len(d) != len(kv):
            raise ValueError("Duplicate JSON key")
        return d

    d = json.loads(path.read_bytes(), object_pairs_hook=unique)
    if (
        not isinstance(d, dict)
        or set(d) != {"schema", "sheet_sha256", "ratings"}
        or d["schema"] != "dugong-route-owner-v1"
        or d["sheet_sha256"] != SHEETS
        or sha(AUD / "sheets.json") != SHEETS
    ):
        raise ValueError("Unrecognized schema or wrong sheets")
    r = d["ratings"]
    if not isinstance(r, dict) or set(r) != set(map(str, range(1009))):
        raise ValueError("Missing, noncanonical or out-of-range panel IDs")
    for i, item in r.items():
        if (
            not isinstance(item, dict)
            or set(item) != {"code", "note"}
            or not isinstance(item["code"], str)
            or item["code"] not in CODES
            or not isinstance(item["note"], str)
        ):
            raise ValueError(f"Invalid rating at {i}")
    if sha(path) != HASH:
        raise ValueError("This is not the frozen completed export")
    return np.array([r[str(i)]["code"] for i in range(len(r))]), [r[str(i)]["note"] for i in range(len(r))]


def counts(v):
    return {k: int(np.sum(v == k)) for k in CODES}


def ci(v):
    return np.quantile(v, [0.05, 0.95]).tolist()
