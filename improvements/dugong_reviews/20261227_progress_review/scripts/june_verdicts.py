"""Your 59 verdicts on June: what they say about any June list, not only the one they were drawn from.

    python scripts/june_verdicts.py        # June against April, by score band. Writes data/june_against_april.tsv
"""
from collections import Counter

from common import *
import vetting as V


@lru_cache
def verdicts():
    """{row in june(): (band, 1 call / 0.5 unsure / 0 not)} and how many listed calls each band stands for."""
    d, key, notes = june(), json.loads(V.KEY.read_text()), V.final_notes()[0]
    out = {}
    for q in key["items"]:
        if q["score"] is not None:
            i = np.flatnonzero((d["rec"] == q["recording"]) & (np.abs(d["score"] - q["score"]) < 1e-9))
            assert len(i) == 1
            out[int(i[0])] = (q["kind"], V.verdict(notes[q["number"]]))
    return out, {name: key["bands"][name] / n for name, _, _, n in V.BANDS}


def on_mark(lead, span):
    """Which calls touch a mark, and which come from the minutes when people handled the recorder."""
    d, refs = june(), marks("june")
    touch = np.array([any(a < s[1] + 0.25 and b > s[0] - 0.25 for a, b, *_ in refs.get(d["rec"][i], [])) for i, s in zip(lead, span)], bool)
    return touch, np.array([V.handled(d["rec"][i], s[0]) for i, s in zip(lead, span)], bool)


def real(rows, groups, lead, span, draws=4000):
    """Share of a June list that is real: marked calls count 95%, the others by your verdicts. Estimate, 90% range, doubts as no, doubts as yes."""
    said, stands = verdicts()
    inside = {int(rows[i]) for g in groups for i in g}
    touch, handling = on_mark(lead, span)
    m, f = int((touch & ~handling).sum()), int((~touch & ~handling).sum())
    v = [(stands[band], y, band) for j, (band, y) in said.items() if j in inside]
    w, y, band = np.array([q[0] for q in v]), np.array([q[1] for q in v]), np.array([q[2] for q in v])
    p = lambda z: (m * V.MARKED_ARE_REAL + f * (w * z).sum() / w.sum()) / (m + f)
    rng, b = np.random.default_rng(0), []
    for _ in range(draws):
        i = np.concatenate([rng.choice(np.flatnonzero(band == k), (band == k).sum()) for k in np.unique(band)])
        b.append((m * V.MARKED_ARE_REAL + f * (w[i] * y[i]).sum() / w[i].sum()) / (m + f))
    lo, hi = np.percentile(b, [5, 95])
    return p(y), lo, hi, p(y == 1), p(y > 0), len(v)


def loudness():
    """Peak level above the noise, by verdict."""
    said, _ = verdicts()
    level = june()["t"]["x"][:, N.describe.NAMES.index("peak_db")]
    for y, name in ((1, "calls"), (0.5, "unsure"), (0, "not calls")):
        v = [level[i] for i, (_, q) in said.items() if q == y]
        print(f"loudest point of the {len(v)} {name}: " + ", ".join(f"{q:.1f}" for q in np.percentile(v, [25, 50, 75])) + " dB (quarter, half, three quarters below)")


def main():
    """The same score bands in April and June, sounds without a mark only."""
    a, refs, table = april("april_b"), marks("april"), []
    lead, span, _, _ = V.as_calls(a, np.flatnonzero(a["score"] >= a["cut"]), first_version=True)
    free = np.array([not any(q[0] < s[1] + 0.25 and q[1] > s[0] - 0.25 for q in refs.get(a["rec"][i], [])) for i, s in zip(lead, span)])
    said, _ = verdicts()
    for band, lo, hi, _ in V.BANDS:
        i = lead[free & (a["score"][lead] >= lo) & (a["score"][lead] < hi)]
        i = i[a["code"][i] != ""]
        w, c = a["weight"][i], a["code"][i]
        k = Counter(y for b, y in said.values() if b == band)
        n = sum(k.values())
        table.append(dict(band=band, april_call=round(w[c == "C"].sum() / w.sum(), 2), april_unsure=round(w[np.isin(c, ("P", "U"))].sum() / w.sum(), 2), april_no=round(w[np.isin(c, ("N", "O"))].sum() / w.sum(), 2), april_rated=len(i),
                          june_call=round(k[1.0] / n, 2), june_unsure=round(k[0.5] / n, 2), june_no=round(k[0.0] / n, 2), june_rated=n))
        print("  ", table[-1])
    save("june_against_april.tsv", table)
    loudness()
    same = real_share(a, lead, half=("P", "U"))
    print(f"the whole April list counted the same way (unsure as half): {same[0]:.3f} [{same[1]:.3f}-{same[2]:.3f}], sure calls only {real_share(a, lead)[0]:.3f}")


if __name__ == "__main__":
    main()
