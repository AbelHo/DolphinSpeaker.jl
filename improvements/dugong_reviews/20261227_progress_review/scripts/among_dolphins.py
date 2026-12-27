"""Is a dugong still listed when dolphins whistle at the same time? Known June calls are added to recordings of dolphins. Needs the GPU.

Each meeting with dolphins is judged by a model that never heard it. The calls are redrawn as in how_loud.py, alone and in runs
of six, wherever they fall, also on top of whistles. No annotation of the dolphins is used.

    python scripts/among_dolphins.py 0 1 2      # any of the parts 0-14, each 13 minutes of sound, about 20 seconds
    python scripts/among_dolphins.py report     # writes data/among_dolphins.tsv
"""
import sys

import torch

from how_loud import *
from other_places import ACOUSTICS, files as recorded
from teach import DOLPHINS, LGK25, unheard

LOUD, PIECE = [10, 12, 15, 18, 21], 780.0
OUT = WORK / "among_dolphins"


def parts():
    """(place, recording, first second): both meetings, and the Langkawi recording with dolphins."""
    out = []
    for heard, p in recorded():
        where = heard.name.split("__")[0]
        if where in DOLPHINS or (where == LGK25 and p.stem == "20250504_030000"):
            seconds = float(np.load(heard)["seconds"])
            out += [(where, p, a) for a in np.arange(0, max(1, seconds - PIECE + 200), PIECE)]
    return out


def run(which):
    d = june()
    kind, x = on_marks(d), d["t"]["x"]
    bank = {k: [(i, redraw(d["ev"][i], d["t"]["env"][i])) for i in np.flatnonzero((kind == k) & (x[:, COL["mean_db"]] >= 12))] for k in KINDS}
    net, front = ear.load(SM / "weights" / "ear_april.pt"), ear.Front()
    one, cut2 = N.load(SM / "weights" / "names_april.npz"), float(N.load(SM / "weights" / "names_v2.npz")["cuts"][1])
    OUT.mkdir(parents=True, exist_ok=True)

    def listen(w):
        ev = calls.group(hear.hear(net, front, w, batch=4))
        return ev, np.stack([describe.features(e, v) for e, v in zip(ev, describe.ride(w, ev))]) if ev else np.zeros((0, len(describe.NAMES)), np.float32)

    todo = parts()
    for n in [n for n in which if n < len(todo)]:
        where, path, first = todo[n]
        two = N.load(WORK / "taught" / f"names_{unheard[where]}_final.npz")
        rng, tally = np.random.default_rng(500 + n), defaultdict(lambda: [0, 0, 0, 0])
        w = ear.whitened(sound(path, first, PIECE))
        base, bx = listen(w)
        for mode, size in (("alone", 1), ("in a run", 6)):
            for k in KINDS:
                add, groups, at = np.zeros(len(w), np.float32), [], 6.0
                while at < len(w) / SR - 20:
                    db, g = LOUD[rng.integers(len(LOUD))], []
                    for _ in range(size):
                        i, s = bank[k][rng.integers(len(bank[k]))]
                        end, a = at + len(s) / SR, int(at * SR)
                        add[a:a + len(s)] += s * np.sqrt(10 ** (db / 10) / dream.LOOK)
                        f, c = describe.contour(d["ev"][i])
                        g.append((at, end, (f - f[0]) * STEP / SR + at, c))
                        at = end + (rng.uniform(0.45, 0.9) if size > 1 else 0)
                    groups.append((db, g))
                    at += rng.uniform(9, 13)
                ev, fx = listen(w + torch.as_tensor(add, device=w.device))
                for db, g in groups:
                    on = []
                    for a, b, t, c in g:
                        ok = []
                        for i, e in enumerate(ev):
                            lo, hi = max(a, e["start"]), min(b, e["end"])
                            if hi - lo >= 0.3 * (b - a):
                                q = np.linspace(lo, hi, 15)
                                if np.median(np.abs(np.log2(np.interp(q, np.asarray(e["frame"]) * STEP / SR, e["freq"]) / np.interp(q, t, c)))) < 0.12:
                                    ok.append(i)
                        on.append(ok)
                    use = sorted({i for q in on for i in q})          # the dolphins and this one group of calls
                    if use:
                        fz, company = np.concatenate((bx, fx[use])), base + [ev[i] for i in use]
                        s1, s2 = (dict(zip(use, judged(m, company, fz)[len(base):])) for m in (one, two))
                    for ok in on:
                        r = tally[f"{k}|{mode}|{db}"]
                        r[0] += 1
                        r[1] += bool(ok)
                        r[2] += max([s1[i] for i in ok], default=-99) >= BALANCED
                        r[3] += max([s2[i] for i in ok], default=-99) >= cut2
        (OUT / f"{n}.json").write_text(json.dumps(dict(where=where, sounds=len(base), tally={k: [int(q) for q in v] for k, v in tally.items()})))
        print(n, where, path.name, int(first), "sounds of others:", len(base), flush=True)


def report():
    total = defaultdict(lambda: np.zeros(4))
    for p in sorted(OUT.glob("*.json")):
        for k, v in json.loads(p.read_text())["tally"].items():
            total[k] += v
    rows = [dict(call=k.split("|")[0], where=k.split("|")[1], level_db=int(k.split("|")[2]), added=int(v[0]), heard=round(v[1] / v[0], 3), listed_by_version_1=round(v[2] / v[0], 3), listed_by_version_2=round(v[3] / v[0], 3)) for k, v in total.items()]
    rows.sort(key=lambda r: (r["call"], r["where"], r["level_db"]))
    save("among_dolphins.tsv", rows)
    for r in rows:
        print("  ", r)


if __name__ == "__main__":
    report() if sys.argv[1] == "report" else run([int(v) for v in sys.argv[1:]])
