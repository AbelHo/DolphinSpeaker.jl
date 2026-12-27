"""How the naming step of version 2 is taught. The only annotation it uses are April's marks of dugong calls.

  marked calls      are dugongs. They are also taught about an octave higher, and with dolphins around them
  unmarked sounds   of the dugong site count partly as calls, by the chance that a first model gives them (Elkan and Noto 2008)
  other places      nothing there is a dugong. In a whistling stretch it is a dolphin, elsewhere a first model says how much of it is one
  single whistles   a few sounds of a whistling stretch laid over April recordings are dolphins, too

So the model cannot go by company alone: a run of high calls need not be dolphins, dolphins do not always come in a crowd, and a
dugong may call among them. teach.py runs this for each date and place held out.
"""
from common import *

OTHER, DUGONG, DOLPHIN = N.OTHER, N.DUGONG, N.DOLPHIN
INDEX = {n: i for i, n in enumerate(MEASURED)}
OWN = len(N.describe.NAMES)
HIGHER, AMONG = 0.05, 0.05                                            # weight of these copies, as a share of the marked calls
SINGLE, VISITS = 100, 80                                              # weight of all single whistles, and over how many recordings they are laid
MANY, SHARE = 10, 0.4                                                 # a whistling stretch: so many sounds within a minute, and this share of them above 7 kHz


def whistling(m):
    """Which sounds are in a whistling stretch: 60 to 97% of a meeting with dolphins, 8% of April (most of it in the two busy recordings of 13 April)."""
    return (np.expm1(m[:, INDEX["n60"]]) >= MANY) & (m[:, INDEX["high60"]] >= SHARE)


def higher(x, w, seed=1):
    """Each call twice more, 0.8 to 1.25 octaves up, together with everything around it."""
    rng, z = np.random.default_rng(seed), np.repeat(x, 2, 0)
    d = rng.uniform(0.8, 1.25, len(z)).astype(z.dtype)
    for n in ("log_f", "log_fmin", "log_fmax", "pitch60", "pitch600"):
        z[:, INDEX[n]] += d
    for s in (60, 600):
        h, up = z[:, INDEX[f"high{s}"]], z[:, INDEX[f"pitch{s}"]] > around.HIGH
        z[:, INDEX[f"high{s}"]] = np.where(up, np.maximum(h, rng.uniform(0.6, 1, len(z))), h)
    return z, np.repeat(w, 2) / 2 * HIGHER


def in_company(guests, hosts, only):
    """The measurements of some guests when both sets of sounds are heard together. Each set: own measurements, start, end."""
    x, a, b = (np.concatenate(v) for v in zip(guests, hosts))
    return np.concatenate((guests[0][only], T.setting([dict(start=s, end=e) for s, e in zip(a, b)], x, only), around.surroundings(x, a, b, only)), 1)


def repeated(h, keep, shift, until):
    """The kept sounds of a recording, moved in time and repeated end to end until this second."""
    long = float(h["seconds"])
    k = np.arange(-1, int(until / long) + 2)[:, None] * long - shift
    return np.tile(h["x"][keep], (len(k), 1)), (h["start"][keep] + k).ravel(), (h["end"][keep] + k).ravel()


def among_dolphins(d, x, marked, meetings, rng):
    """Marked calls with dolphins around them: every April recording laid over a meeting, twice. Returns the rows, and which marked call each is."""
    rows, which = [], []
    for _ in range(2):
        for r in np.unique(d["rec"][marked]):
            i = np.flatnonzero(d["rec"] == r)
            h, m = meetings[rng.integers(len(meetings))]
            only = np.flatnonzero(marked[i])
            rows.append(in_company((x[i][:, :OWN], d["start"][i], d["end"][i]), repeated(h, whistling(m), rng.uniform(0, float(h["seconds"])), d["end"][i].max()), only))
            which.append(i[only])
    return np.concatenate(rows), np.concatenate(which)


def single_whistles(d, x, usable, meetings, rng):
    """A few sounds of a whistling stretch, 0.3 to 15%, laid over an April recording. Returns the rows and their weight."""
    rows, load, recs = [], [], np.unique(d["rec"][usable])
    for _ in range(VISITS):
        h, m = meetings[rng.integers(len(meetings))]
        z = np.flatnonzero(whistling(m))
        z = z[rng.random(len(z)) < np.exp(rng.uniform(np.log(0.003), np.log(0.15)))]
        i, shift = np.flatnonzero(d["rec"] == recs[rng.integers(len(recs))]), rng.uniform(0, 3000)
        if len(z):
            a = (h["start"][z] + shift) % 3000
            rows.append(in_company((h["x"][z], a, a + h["end"][z] - h["start"][z]), (x[i][:, :OWN], d["start"][i], d["end"][i]), np.arange(len(z))))
            load.append(np.full(len(z), len(z) ** -0.5))
    load = np.concatenate(load)
    return np.concatenate(rows), load * SINGLE / load.sum()


def teach(held, elsewhere, seed=0):
    """Models and the chirp-or-trill rule, without the April date `held` ("final": all dates).

    elsewhere: recordings without dugongs, each (what the tool heard, its measurements, weight of each sound, is it a meeting with dolphins).
    """
    d = april("april_b")
    x, y, g = np.concatenate((N.matrix(d["t"]), d["t"]["around"]), 1), N.target(d["t"]), d["group"]
    w, use, rng = N.weights(d["t"], y), (y >= 0) & (g != held), np.random.default_rng(seed + 2)
    meetings = [(h, m) for h, m, _, meeting in elsewhere if meeting and whistling(m).any()]
    with_them, which = among_dolphins(d, x, use & (y == 1), meetings, rng)
    single, single_w = single_whistles(d, x, use, meetings, rng)

    def fit(bags, *parts):
        """parts: (rows, class, weight)"""
        a, c, l = (np.concatenate(v) for v in zip(*[(r, np.broadcast_to(k, len(r)), v) for r, k, v in parts]))
        keep = l > 1e-3
        return [N.trees(s + seed).fit(a[keep], c[keep], sample_weight=l[keep]) for s in range(bags)]

    def copies(marked):
        up, up_w = higher(x[marked], w[marked], seed + 1)
        q = marked[which]
        return (up, DUGONG, up_w), (with_them[q], DUGONG, w[which[q]] / 2 * AMONG), (single, DOLPHIN, single_w)

    chance = lambda models, rows: np.mean([m.predict_proba(rows) for m in models], 0)
    m, l = np.concatenate([q for _, q, _, _ in elsewhere]), np.concatenate([q for _, _, q, _ in elsewhere])
    sure = whistling(m)
    first = fit(2, (x[use], y[use], w[use]), (m[sure], DOLPHIN, l[sure]), *copies(use & (y == 1)))
    part = chance(first, m[~sure])[:, DOLPHIN]
    others = (m[sure], DOLPHIN, l[sure]), (m[~sure], OTHER, l[~sure] * (1 - part)), (m[~sure], DOLPHIN, l[~sure] * part)
    p = np.full(len(x), np.nan)
    for f in np.unique(g[use]):                                       # each date by a model of the other dates
        a, q = use & (g != f), use & (g == f)
        p[q] = chance(fit(2, (x[a], y[a], w[a]), *others, *copies(a & (y == 1))), x[q])[:, DUGONG]
    marked, free = use & (y == 1), use & (y == 0)
    rate = np.median(p[marked])                                       # how often a call gets marked
    share = np.clip((1 - rate) / rate * p / (1 - p + 1e-9), 0, 1)[free]
    models = fit(6, (x[marked], DUGONG, w[marked]), (x[free], DUGONG, share), (x[free], OTHER, 1 - share), *others, *copies(marked))
    kind, q = N.logistic(), np.isin(d["word"], KINDS) & (g != held)
    kind.fit(x[q], d["word"][q] == "trill")
    return models, kind, int(q.sum())
