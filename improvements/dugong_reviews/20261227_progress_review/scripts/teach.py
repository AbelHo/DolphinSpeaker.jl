"""Can the naming step be taught better, and with what? Three experiments, all judged on dates or places the model never saw.

    python scripts/teach.py run           # about two minutes, one small process per part. Name an experiment to run only that one
    python scripts/teach.py report

ratings     your clear calls and no-calls added to the marks
places      everything heard at the four places without dugong work counts as "not a dugong"
dolphins    the same, plus the dolphin recordings, with a heavy and a light weight
places_ratings   places and ratings together
"""
import subprocess
import sys

from common import *

LGK21, LGK23, LGK25, PERLIS, SC1, SC6 = "LGK2021", "LGK2023", "LGK2025", "PerlisKedah2022", "Sc1", "Sc6"
FOUR = (LGK21, LGK23, LGK25, PERLIS)
# name: (places taught, weight), (dolphin encounters taught, weight)
ARMS = {"places": ((FOUR, 400), ((), 0)), "places_A": (((LGK21, LGK25), 400), ((), 0)), "places_B": (((LGK23, PERLIS), 400), ((), 0)),
        **{f"dolphins{w}{x}": (((LGK21, LGK23, PERLIS), s), ((e,), w)) for w, s in ((400, 400), (60, 300)) for x, e in (("_X", SC1), ("_Y", SC6))},
        "dolphins400": ((FOUR, 400), ((SC1, SC6), 400)), "dolphins60": ((FOUR, 300), ((SC1, SC6), 60)), "ratings": None, "places_ratings": ((FOUR, 400), ((), 0))}
PARTS = [(a, "final") for a in ARMS if a not in ("ratings", "dolphins400", "dolphins60")] + [(a, h) for a in ("places", "dolphins400", "dolphins60", "ratings", "places_ratings") for h in "ABCD"]
place = lambda f: f.name.split("__")[0]
files = lambda: sorted([*(WORK / "elsewhere").glob("*.npz"), *(WORK / "dolphins").glob("*.npz")])


def heard(f):
    h = np.load(f)
    return np.concatenate((h["x"], h["near"]), 1) if len(h["start"]) else np.zeros((0, len(N.describe.NAMES) + len(T.NEAR)))


def negatives(names, total):
    """Each recording counts with the square root of what was heard in it, so that one chorus cannot own the model."""
    x = [heard(f) for f in files() if place(f) in names]
    x = [v for v in x if len(v)]
    if not x:
        return np.zeros((0, len(N.describe.NAMES) + len(T.NEAR))), np.zeros(0)
    w = np.concatenate([np.full(len(v), len(v) ** -0.5) for v in x])
    return np.concatenate(x), w * total / w.sum()


def fit(x, y, w, fold, xn, wn, known=None):
    """The tool's own recipe (name.unlabelled) with extra rows that are certainly not calls. `known` marks such rows inside x."""
    known = np.zeros(len(y), bool) if known is None else known
    first = np.full(len(y), np.nan)
    for f in np.unique(fold):
        a = fold != f
        first[~a] = N.apply(N.fit(np.r_[x[a], xn], np.r_[y[a], np.zeros(len(xn), int)], np.r_[w[a], wn], bags=2), x[~a])
    p = 1 / (1 + np.exp(-first))
    m, u = y == 1, (y == 0) & ~known
    rate = np.median(p[m])
    share = np.clip((1 - rate) / rate * p / (1 - p + 1e-9), 0, 1)[u]
    rows = np.concatenate((x[m], x[u], x[u], x[known], xn))
    side = np.r_[np.ones(m.sum() + len(share)), np.zeros(len(share) + known.sum() + len(xn))]
    load = np.r_[w[m], share, 1 - share, w[known], wn]
    use = load > 1e-3
    return N.fit(rows[use], side[use], load[use])


def part(arm, held):
    d = april("april_b")
    x, y, g = N.matrix(d["t"]), N.target(d["t"]), d["group"]
    known = None
    if "ratings" in arm:
        known = np.isin(d["code"], ("N", "O"))
        y = np.where(d["code"] == "C", 1, np.where(known, 0, y))
    (p, wp), (e, we) = ARMS[arm] or (((), 0), ((), 0))
    a, b = negatives(p, wp), negatives(e, we)
    xn, wn = np.concatenate((a[0], b[0])), np.concatenate((a[1], b[1]))
    w = N.weights(d["t"], y)
    tr = (y >= 0) & (g != held)
    m = fit(x[tr], y[tr], w[tr], g[tr], xn, wn, known[tr] if known is not None else None)
    (WORK / "taught").mkdir(exist_ok=True)
    if held == "final":
        out = {"june": N.apply(m, N.matrix(june()["t"]))}
        out |= {f.name.removesuffix(".npz").removesuffix(".ch1"): N.apply(m, v) if len(v) else np.zeros(0) for f in files() for v in [heard(f)]}
        np.savez(WORK / "taught" / f"{arm}.npz", **out)
    else:
        np.save(WORK / "taught" / f"{arm}_{held}.npy", N.apply(m, x[g == held]))


def on_april(arm):
    d = april("april_b")
    s = np.full(len(d["score"]), np.nan)
    for h in "ABCD":
        s[d["group"] == h] = np.load(WORK / "taught" / f"{arm}_{h}.npy")
    return s


def report():
    d, u, table = april("april_b"), june(), []
    refs, now = marks("june"), dict(np.load(WORK / "elsewhere_scores.npz"))
    now["june"] = u["score"]
    print("Rows listed at the score that gives 923 rows in June. * the model was taught with this one")
    for arm in ("now", *[a for a, h in PARTS if h == "final"]):
        z = now if arm == "now" else np.load(WORK / "taught" / f"{arm}.npz")
        cut = np.sort(z["june"])[::-1][922]
        f = listed(refs, u, np.flatnonzero(z["june"] >= cut))[1]
        seen = () if arm == "now" else (*ARMS[arm][0][0], *ARMS[arm][1][0])
        row = dict(taught_with=arm, june_chirps=f["chirp"], june_trills=f["trill"])
        for q in (*FOUR, SC1, SC6):
            row[q] = f"{sum(int((z[k] >= cut).sum()) for k in now if k.split('__')[0] == q)}{'*' if q in seen else ''}"
        table.append(row)
        print("  ", row)
    save("teaching_places.tsv", table)
    table = []
    print("April, dates held out, best 2,959 rows")
    for arm in ("now", "ratings", "places", "places_ratings", "dolphins60", "dolphins400"):
        e = d if arm == "now" else dict(d, score=on_april(arm))
        for n in (1850, 2466, 2959):
            rows = top(e, n)
            f = listed(marks("april"), e, rows)[1]
            p, lo, hi, k = real_share(e, rows)
            table.append(dict(taught_with=arm, rows=n, chirps_found=round(f["chirp"] / 834, 3), trills_found=round(f["trill"] / 240, 3), clear_call=round(p, 3), low90=round(lo, 3), high90=round(hi, 3), ratings=k))
            if n == 2959:
                print("  ", table[-1])
    save("teaching_april.tsv", table)


if __name__ == "__main__":
    what = sys.argv[1]
    if what == "run":
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
        waiting, running = [p for p in PARTS if len(sys.argv) < 3 or p[0] in sys.argv[2:]], []
        while waiting or running:
            while waiting and len(running) < 10:
                running.append(subprocess.Popen([sys.executable, __file__, "part", *waiting.pop(0)], env=env))
            if running.pop(0).wait():
                sys.exit("a part failed")
    elif what == "part":
        part(*sys.argv[2:4])
    else:
        report()
