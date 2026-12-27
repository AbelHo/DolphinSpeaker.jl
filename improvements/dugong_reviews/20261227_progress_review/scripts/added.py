"""Known June calls added to recordings: what how_loud.py, among_dolphins.py and high_runs.py share.

What is heard does not depend on the naming model. So the GPU is needed once: the measurements of every heard sound that runs
along an added call are kept in artifacts/added/. Judging them with any naming model then takes a second (`judge`).
"""
import torch

from common import *
import calls                                                                       # noqa: E402
import describe                                                                    # noqa: E402
import dream                                                                       # noqa: E402
import ear                                                                         # noqa: E402
import hear                                                                        # noqa: E402

SR, STEP = 48000, 256
COL = {k: i for i, k in enumerate(describe.NAMES)}
KEPT = WORK / "added"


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


def bank(d, kinds=KINDS):
    """June's marked calls that stand out by 12 dB or more, redrawn: {kind: [(row, sound)]}. Neither the ear nor the names have ever used them."""
    kind, x = on_marks(d), d["t"]["x"]
    return {k: [(i, redraw(d["ev"][i], d["t"]["env"][i])) for i in np.flatnonzero((kind == k) & (x[:, COL["mean_db"]] >= 12))] for k in kinds}


def quiet(d):
    """June recordings with few voices and no marked call, in a fixed random order."""
    kind = on_marks(d)
    out = [k for k in np.unique(d["rec"]) if (d["rec"] == k).sum() < 25 and not (kind[d["rec"] == k] != "").any()]
    np.random.default_rng(11).shuffle(out)
    return out


def sound(path, a, n):
    """n seconds from second a, first channel, at 48 kHz."""
    import soundfile as sf
    from scipy.signal import resample_poly
    with sf.SoundFile(path) as f:
        f.seek(round(a * f.samplerate))
        v = f.read(round(n * f.samplerate), dtype="float32", always_2d=True)[:, 0]
        g = int(np.gcd(f.samplerate, SR))
        return v if f.samplerate == SR else resample_poly(v, SR // g, f.samplerate // g).astype(np.float32)


class Listener:
    """The tool's ear: heard sounds and their own measurements, what sounds beside them at the end."""

    def __init__(self):
        self.net, self.front = ear.load(SM / "weights" / "ear_april.pt"), ear.Front()

    def __call__(self, w):
        ev = calls.group(hear.hear(self.net, self.front, w, batch=4))
        own = np.stack([describe.features(e, v) for e, v in zip(ev, describe.ride(w, ev))]) if ev else np.zeros((0, OWN), np.float32)
        return ev, np.concatenate((own, beside.measure(w, ev)), 1)


def put(add, at, s, db, e):
    """Add one call at this level: signal-to-noise ratio of one 21 ms look at its loudest point. Returns where it is."""
    a = int(at * SR)
    add[a:a + len(s)] += s * np.sqrt(10 ** (db / 10) / dream.LOOK)
    f, c = describe.contour(e)
    return at, at + len(s) / SR, (f - f[0]) * STEP / SR + at, c


def scatter(rng, n, calls_, d, size, levels, busy=()):
    """Calls at random places in n samples of sound, alone or in runs of `size`, nowhere near `busy`: the sound to add and [(level, [call])]."""
    add, groups, at = np.zeros(n, np.float32), [], 6.0
    while at < n / SR - 20:
        db, g = levels[rng.integers(len(levels))], []
        for _ in range(size):
            i, s = calls_[rng.integers(len(calls_))]
            end = at + len(s) / SR
            if not any(a < end + 0.1 and b > at - 0.1 for a, b in busy):
                g.append(put(add, at, s, db, d["ev"][i]))
            at = end + (rng.uniform(0.45, 0.9) if size > 1 else 0)
        groups.append((db, g))
        at += rng.uniform(9, 13)
    return add, groups


def along(ev, call):
    """Heard sounds that follow an added call."""
    a, b, t, c = call
    out = []
    for i, e in enumerate(ev):
        lo, hi = max(a, e["start"]), min(b, e["end"])
        if hi - lo >= 0.3 * (b - a):
            q = np.linspace(lo, hi, 15)
            if np.median(np.abs(np.log2(np.interp(q, np.asarray(e["frame"]) * STEP / SR, e["freq"]) / np.interp(q, t, c)))) < 0.12:
                out.append(i)
    return out


class Notes:
    """What was heard of every added call: its tag, and the measurements of the sounds that follow it."""

    def __init__(self):
        self.tag, self.rows, self.call = [], [], []

    def add(self, tag, rows):
        self.rows += list(rows)
        self.call += [len(self.tag)] * len(rows)
        self.tag.append(tag)

    def groups(self, tag, groups, base, bx, ev, fx):
        """Each group is judged as if only it had been added: what else was added elsewhere must not count as company."""
        for db, g in groups:
            on = [along(ev, c) for c in g]
            use = sorted({i for q in on for i in q})
            m = dict(zip(use, measurements(base + [ev[i] for i in use], np.concatenate((bx, fx[use])))[len(base):])) if use else {}
            for q in on:
                self.add(f"{tag}|{db}", [m[i] for i in q])

    def save(self, path, **more):
        path.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(path, tag=np.array(self.tag), call=np.array(self.call, int), rows=np.array(self.rows, np.float32).reshape(len(self.rows), len(MEASURED)), **more)


def tool(version):
    """The naming model of this version of the tool, and its default cut."""
    names = N.load(SM / "weights" / ("names_april.npz" if version == 1 else f"names_v{version}.npz"))
    return names, BALANCED if version == 1 else float(names["cuts"][1])


def judge(paths, names, cut):
    """{tag: [added, heard, listed as a dugong, as dolphin or dugong, as a dolphin]}. names: a model, or a function that gives one for a file."""
    out = defaultdict(lambda: np.zeros(5, int))
    for p in paths:
        with np.load(p) as z:
            tag, call, rows, m = z["tag"], z["call"], z["rows"], names(z) if callable(names) else names
        kind = N.who(N.chances(m, given(m, rows)), cut) if len(rows) else np.zeros(0, int)
        best = {k: np.isin(np.arange(len(tag)), call[kind == k]) for k in (N.DUGONG, N.EITHER, N.DOLPHIN)}
        best[N.EITHER] &= ~best[N.DUGONG]
        best[N.DOLPHIN] &= ~best[N.DUGONG] & ~best[N.EITHER]
        got = np.stack((np.ones(len(tag), int), np.isin(np.arange(len(tag)), call), best[N.DUGONG], best[N.EITHER], best[N.DOLPHIN]), 1)
        for t in np.unique(tag):
            out[str(t)] += got[tag == t].sum(0)
    return out
