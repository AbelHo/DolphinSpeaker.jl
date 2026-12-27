"""Does version 2 take a dugong that calls high for a dolphin? Runs of June chirps at their own pitch and moved up to 7-10 kHz, added to
quiet June recordings, 14 to 18 dB above the background. No annotation needed. Needs the GPU, one minute.

    python scripts/high_runs.py     # writes data/high_runs.tsv
"""
import torch

from how_loud import *

d = june()
kind, x = on_marks(d), d["t"]["x"]
ids = [i for i in np.flatnonzero((kind == "chirp") & (x[:, COL["mean_db"]] >= 12)) if 3300 < 2 ** x[i, around.PITCH] < 4700]
moved = lambda i, k: dict(d["ev"][i], freq=np.asarray(d["ev"][i]["freq"]) * k)
bank = {k: [(moved(i, k), redraw(moved(i, k), d["t"]["env"][i])) for i in ids] for k in (1.0, 2.1)}
one, two = N.load(SM / "weights" / "names_april.npz"), N.load(SM / "weights" / "names_v2.npz")
net, front, tally = ear.load(SM / "weights" / "ear_april.pt"), ear.Front(), defaultdict(lambda: [0, 0, 0, 0])
quiet = [k for k in np.unique(d["rec"]) if (d["rec"] == k).sum() < 25 and not (kind[d["rec"] == k] != "").any()]
np.random.default_rng(11).shuffle(quiet)
for n in range(12):
    rng, w = np.random.default_rng(n), ear.whitened(data.read(quiet[n], 300, 780.0))
    for k in bank:
        for size in (6, 40):
            add, run, at = np.zeros(len(w), np.float32), [], 200.0
            for _ in range(size):
                e, s = bank[k][rng.integers(len(ids))]
                a = int(at * SR)
                add[a:a + len(s)] += s * np.sqrt(10 ** (rng.choice([14, 16, 18]) / 10) / dream.LOOK)
                f, c = describe.contour(e)
                run.append((at, at + len(s) / SR, (f - f[0]) * STEP / SR + at, c))
                at += len(s) / SR + rng.uniform(0.35, 0.6)
            v = w + torch.as_tensor(add, device=w.device)
            ev = calls.group(hear.hear(net, front, v, batch=4))
            fx = np.stack([describe.features(e, q) for e, q in zip(ev, describe.ride(v, ev))])
            s1, s2 = judged(one, ev, fx), judged(two, ev, fx)
            for a, b, t, c in run:
                ok = []
                for i, e in enumerate(ev):
                    lo, hi = max(a, e["start"]), min(b, e["end"])
                    if hi - lo >= 0.3 * (b - a):
                        q = np.linspace(lo, hi, 15)
                        if np.median(np.abs(np.log2(np.interp(q, np.asarray(e["frame"]) * STEP / SR, e["freq"]) / np.interp(q, t, c)))) < 0.12:
                            ok.append(i)
                r = tally[k, size]
                r[0] += 1
                r[1] += bool(ok)
                r[2] += max([s1[i] for i in ok], default=-99) >= BALANCED
                r[3] += max([s2[i] for i in ok], default=-99) >= two["cuts"][1]
save("high_runs.tsv", [dict(pitch="own, 3.3-4.7 kHz" if k == 1 else "moved to 7-10 kHz", chirps_in_the_run=size, added=v[0], heard=round(v[1] / v[0], 3), listed_by_version_1=round(v[2] / v[0], 3), listed_by_version_2=round(v[3] / v[0], 3)) for (k, size), v in sorted(tally.items())])
print((DATA / "high_runs.tsv").read_text())
