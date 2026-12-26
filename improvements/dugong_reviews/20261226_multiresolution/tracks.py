"""Lossless clocks for the detector lines, with the previously grouped lines first.

The detection program never reads Raven information, human judgments or old edge tables.
"""

from dataclasses import dataclass
from functools import cached_property
from pathlib import Path
import csv
import gzip
import io
import numpy as np

from lab import OUT, OLD, SR, POOLS, VIEWS, CONDITIONS, read, inventory, load, sha, arrays

INV = inventory()
FILES = sorted(k for k, v in INV.items() if v["frames"])
NUM = {k: i for i, k in enumerate(FILES)}
LENS = np.array([INV[k]["frames"] for k in FILES])
FIRST = np.array([INV[k]["trim_seconds"] * SR for k in FILES], np.int64)
HOP = np.array([256, 64, 128, 256, 256])
SHIFT = np.array([0, 0, 0, 64, 192])
GROUPS = np.array([INV[k]["group"] for k in FILES])
HOURS = (LENS - FIRST).sum() / SR / 3600
V = ("old", *VIEWS)
assert len(FILES) == 149 and len(INV) == 150


def tsv(path, rows, names=None):
    path = Path(path)
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open("wb") as raw:
        dst = gzip.GzipFile(filename="", mode="wb", mtime=0, fileobj=raw) if path.suffix == ".gz" else raw
        with io.TextIOWrapper(dst, newline="") as f:
            keys = names or list(rows[0])
            writer = csv.DictWriter(f, fieldnames=keys, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


def read_table(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def settings():
    spec = read(OUT / "scan_spec.json")
    assert all(spec["specs"][view] == [int(4 * HOP[v]), int(SHIFT[v])] for v, view in enumerate(V[1:], 1))
    return spec


def file_path(i):
    return OUT / "scan" / f"{i:03d}.npz"


def scanned(i, pool):
    path = file_path(i)
    info = read(path.with_suffix(".json"))
    assert info["key"] == FILES[i] and info["digest"] == sha(path)
    with np.load(path, allow_pickle=False) as z:
        for cond in CONDITIONS:
            for v, name in enumerate(V[1:], 1):
                prefix = f"{cond}_{name}_{pool}__"
                d = {k[len(prefix) :]: z[k] for k in z.files if k.startswith(prefix)}
                n = len(d["score"])
                assert n == info["measures"][cond + "_" + name][pool]["events"]
                step = HOP[v]
                for j, (a, b) in enumerate(zip(d["offset"][:-1], d["offset"][1:])):
                    lo, hi = d["core"][j]
                    clock = d["frame"][a:b].astype(np.int64) * step + SHIFT[v]
                    if (
                        b - a < 4
                        or hi - lo < 3
                        or clock[0] - step // 2 < FIRST[i]
                        or clock[-1] >= LENS[i] + step // 2
                    ):
                        continue
                    pitch = (d["bin"][a:b].astype(float) + 12 * step / 256) * (SR / (step * 4))
                    odds = d["odds"][a:b].astype(np.float32)
                    confidence = odds[lo:hi].mean() * min(
                        1.0, (clock[hi - 1] - clock[lo] + step) / (step * 8)
                    )
                    yield Line(
                        i,
                        v,
                        int(cond == "null"),
                        j,
                        -1,
                        -1,
                        clock.astype(np.int32),
                        pitch.astype(np.float32),
                        odds,
                        float(d["score"][j]),
                        float(confidence),
                    )


@dataclass(slots=True)
class Line:
    file: int
    view: int
    null: int
    source: int
    incumbent: int
    member: int
    clock: np.ndarray
    freq: np.ndarray
    odds: np.ndarray
    score: float
    conf: float

    @property
    def key(self):
        return (self.file, self.view, self.null, self.source)

    def native(self):
        """Only for applying the old physical classifier. Geometry always uses the finer clock."""
        # Map observations to the nearest 256-sample cell with ties assigned upward.
        frame = (self.clock + 128) // 256
        indices, start = np.unique(frame, return_index=True)
        ref = indices * 256
        freq = np.interp(ref, self.clock, self.freq)
        odds = np.maximum.reduceat(self.odds, start)
        dt = HOP[self.view]
        return dict(
            frame=indices.astype(np.int32),
            freq=freq.astype(np.float32),
            odds=odds,
            start=(self.clock[0] - dt / 2) / SR,
            end=(self.clock[-1] + dt / 2) / SR,
            score=self.score * dt / 256,
            lines=1,
            harmonic=1,
        )


def archived(pool):
    z = load(
        OLD / "tracks" / f"{pool}.npz",
        [
            "parent",
            "eligible",
            "offset",
            "frame",
            "freq",
            "odds",
            "line_score",
            "rec",
            "member",
            "core",
            "id",
        ],
    )
    pos = np.cumsum(z["eligible"]) - 1
    for n, k in enumerate(z["parent"]):
        if not z["eligible"][k]:
            continue
        a, b = z["offset"][n : n + 2]
        clock = z["frame"][a:b].astype(np.int32) * 256
        m = int(z["member"][n])
        lo, hi = z["core"][n]
        v = z["odds"][a:b].astype(np.float32)
        yield Line(
            NUM[z["rec"][k]],
            0,
            0,
            int(z["id"][n]),
            int(pos[k]),
            m,
            clock,
            z["freq"][a:b],
            v,
            float(z["line_score"][n]),
            float(v[lo:hi].mean() * min(1.0, (hi - lo) / 8)),
        )


class Tracks:
    def __init__(self, pool, records=None):
        self.pool = pool
        if records is None:
            z = load(OUT / pool / "lines.npz")
            self.file = z.pop("file_index")
            self.__dict__.update(z)
        else:
            self.file = np.array([v.file for v in records], np.int16)
            self.view = np.array([v.view for v in records], np.int8)
            self.null = np.array([v.null for v in records], bool)
            self.source = np.array([v.source for v in records], np.int32)
            self.incumbent = np.array([v.incumbent for v in records], np.int32)
            self.member = np.array([v.member for v in records], np.int16)
            self.score = np.array([v.score for v in records], np.float32)
            self.conf = np.array([v.conf for v in records], np.float32)
            self.offset = np.cumsum([0] + [len(v.clock) for v in records], dtype=np.int64)
            self.clock = np.concatenate([v.clock for v in records])
            self.freq = np.concatenate([v.freq for v in records])
            self.odds = np.concatenate([v.odds for v in records]).astype(np.float16)
        self.hop = HOP[self.view]
        self.old = self.view == 0
        self.lead = np.flatnonzero(self.member == 0)
        assert np.array_equal(self.incumbent[self.lead], np.arange(len(self.lead)))
        self.start = np.maximum(self.clock[self.offset[:-1]] - self.hop // 2, FIRST[self.file])
        self.end = np.minimum(self.clock[self.offset[1:] - 1] + self.hop // 2, LENS[self.file])
        assert np.all(self.start < self.end)
        self.lower = np.minimum.reduceat(self.freq, self.offset[:-1])
        self.upper = np.maximum.reduceat(self.freq, self.offset[:-1])
        self.group = GROUPS[self.file]

    def store(self):
        names = "view null source incumbent member score conf offset clock freq odds".split()
        arrays(OUT / self.pool / "lines.npz", file_index=self.file, **{k: getattr(self, k) for k in names})

    def __len__(self):
        return len(self.view)

    def slice(self, j):
        return slice(*self.offset[j : j + 2])

    @cached_property
    def rows(self):
        return [np.flatnonzero(self.file == i) for i in range(len(FILES))]

    def key(self, j):
        return f"{self.file[j]:03}/{V[self.view[j]]}/{'null' if self.null[j] else 'real'}/{self.source[j]}"


def partial(pool, ids):
    ids = list(ids)
    rows = [e for e in archived(pool)]
    for i in ids:
        rows.extend(scanned(i, pool))
    return Tracks(pool, rows)


if __name__ == "__main__":
    settings()
    index = read(OUT / "scan_index.json")
    assert index["files"] == FILES
    for p in POOLS:
        a = partial(p, range(len(FILES)))
        assert len(set(zip(a.file, a.view, a.null, a.source))) == len(a)
        a.store()
        print(p, len(a), len(a.lead), len(a.clock))
