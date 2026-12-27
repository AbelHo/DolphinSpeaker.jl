"""How loud must a call be before the packaged tool lists it? Alone, and inside a run of calls. Needs the GPU, about 5 minutes.

June calls, which neither the ear nor the names have ever used, are redrawn from their own contour and loudness curve,
set to a known level and added to June recordings that hold no marked call. Level: signal-to-noise ratio of one
21 ms look at the loudest point of the call. This is the recall check that needs no annotation.

    python scripts/how_loud.py 0 1 2      # recordings 0-13, any split; parts are added up by `report`
    python scripts/how_loud.py report
"""
import sys

import torch

from common import *
import calls                                                                       # noqa: E402
import data                                                                        # noqa: E402
import describe                                                                    # noqa: E402
import dream                                                                       # noqa: E402
import ear                                                                         # noqa: E402
import hear                                                                        # noqa: E402

SR, STEP = 48000, 256
LEVELS = [4, 6, 8, 10, 12, 14, 16, 18]
COL = {k: i for i, k in enumerate(describe.NAMES)}


def on_marks(d):
    """Which June detections run through a marked call."""
    out = np.full(len(d["ev"]), "", "U5")
    refs = marks("june")
    for i, e in enumerate(d["ev"]):
        f, c = describe.contour(e)
        t = f * STEP / SR
        for a, b, lo, hi, kind in refs.get(d["rec"][i], []):
            if ((t >= a - 0.02) & (t <= b + 0.02) & (c >= lo - 150) & (c <= hi + 150)).mean() >= 0.6:
                out[i] = kind
    return out


def redraw(e, env):
    """The call without its background: its own contour and loudness curve, peak 1."""
    f, c = describe.contour(e)
    a = np.convolve(np.pad(np.asarray(env[:, 0], float)[:len(c)], 1, mode="edge"), [0.25, 0.5, 0.25], "valid")
    u = np.arange((len(c) - 1) * STEP + 1) / STEP
    s = np.interp(u, np.arange(len(a)), a) * np.cos(2 * np.pi * np.cumsum(np.interp(u, np.arange(len(c)), c)) / SR)
    r = min(240, len(s) // 4)
    s[:r] *= np.linspace(0, 1, r)
    s[-r:] *= np.linspace(1, 0, r)
    return (s / a.max()).astype(np.float32)


def run(which):
    d, names = june(), N.load(SM / "weights" / "names_april.npz")
    kind, x = on_marks(d), d["t"]["x"]
    bank = {k: [(i, redraw(d["ev"][i], d["t"]["env"][i])) for i in np.flatnonzero((kind == k) & (x[:, COL["mean_db"]] >= 12))] for k in KINDS}
    quiet = [k for k in np.unique(d["rec"]) if (d["rec"] == k).sum() < 25 and not (kind[d["rec"] == k] != "").any()]
    np.random.default_rng(11).shuffle(quiet)
    net, front = ear.load(SM / "weights" / "ear_april.pt"), ear.Front()

    def listen(w):
        ev = calls.group(hear.hear(net, front, w, batch=4))
        return ev, np.stack([describe.features(e, v) for e, v in zip(ev, describe.ride(w, ev))]) if ev else np.zeros((0, len(describe.NAMES)), np.float32)

    for n in which:
        rng, tally = np.random.default_rng(100 + n), defaultdict(lambda: [0, 0, 0])
        for part in range(3):
            w = ear.whitened(data.read(quiet[n], 300 + 800 * part, 780.0))
            base, bx = listen(w)
            busy = [(e["start"], e["end"]) for e in base]
            for mode, size in (("alone", 1), ("in a run", 6)):
                for k in KINDS:
                    add, groups, at = np.zeros(len(w), np.float32), [], 6.0
                    while at < len(w) / SR - 20:
                        db, g = LEVELS[rng.integers(len(LEVELS))], []
                        for _ in range(size):
                            i, s = bank[k][rng.integers(len(bank[k]))]
                            end = at + len(s) / SR
                            if not any(a < end + 0.1 and b > at - 0.1 for a, b in busy):
                                a = int(at * SR)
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
                        use = sorted({i for q in on for i in q})      # what else was added elsewhere must not count as company
                        fz = np.concatenate((bx, fx[use])) if use else bx
                        s = dict(zip(use, N.score(names, dict(x=fz, near=T.setting(base + [ev[i] for i in use], fz)))[0][len(base):])) if use else {}
                        for ok in on:
                            r = tally[f"{k}|{mode}|{db}"]
                            r[0] += 1
                            r[1] += bool(ok)
                            r[2] += max([s[i] for i in ok], default=-99) >= BALANCED
        (WORK / "loud").mkdir(exist_ok=True)
        (WORK / "loud" / f"{n}.json").write_text(json.dumps({k: [int(q) for q in v] for k, v in tally.items()}))
        print(quiet[n], flush=True)


def report():
    total = defaultdict(lambda: np.zeros(3))
    parts = sorted((WORK / "loud").glob("*.json"))
    for p in parts:
        for k, v in json.loads(p.read_text()).items():
            total[k] += v
    rows = [dict(call=k.split("|")[0], where=k.split("|")[1], level_db=int(k.split("|")[2]), added=int(v[0]), heard=round(v[1] / v[0], 3), listed=round(v[2] / v[0], 3)) for k, v in total.items()]
    rows.sort(key=lambda r: (r["call"], r["where"], r["level_db"]))
    save("how_loud.tsv", rows)
    d = june()
    kind = on_marks(d)
    level = {k: np.round(np.percentile(d["t"]["x"][kind == k][:, COL["peak_db"]], [5, 25, 50, 75, 95]), 1).tolist() for k in KINDS}
    (DATA / "level_of_marked_june_calls.json").write_text(json.dumps(level))
    print(len(parts), "recordings;", "level of June's marked calls, 5/25/50/75/95%:", level)
    for r in rows:
        print("  ", r)


if __name__ == "__main__":
    report() if sys.argv[1] == "report" else run([int(v) for v in sys.argv[1:]])
