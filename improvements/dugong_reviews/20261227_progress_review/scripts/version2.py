"""Version 2 of the tool: put its naming model together, then check that the tool itself gives the measured numbers.

    python scripts/teach.py run version2             # a minute: teaches with April's marks, Langkawi and two meetings with dolphins
    python scripts/version2.py make                  # writes artifacts/version2/names_v2.npz and compares it with the tool's own
    python scripts/version2.py make store            # and puts it into the tool's weights/
    python scripts/version2.py accept [RESULTS]      # RESULTS holds D1_080426, D1_120426, D1_180626 from find_calls2.py run

April is always scored by a model that never saw the marks of that date.
"""
from hashlib import sha256
import sys

from common import *
from fixes import on_april, tidy
from june_verdicts import on_mark, verdicts
from repeats import as_calls
from teach import matrix
import vetting as V

RATES = (10, 24, 40)                                                  # listed sounds per hour in April before joining: clean, balanced, complete
CREDIT = dict(C=1.0, P=0.5, U=0.5, N=0.0, O=0.0)
OUT = WORK / "version2"
RUNS = [recordings().parents[4] / "data_res/dolphin/marecet/drc/dugong_calls_20261227_v2", OUT / "runs"]        # on the drive, or made by rebuild.py


def curve(score, y, w):
    """(a, b) of 1 / (1 + exp(-(a + b * score))), fitted to verdicts between 0 and 1."""
    from sklearn.linear_model import LogisticRegression
    m = LogisticRegression(C=1e6).fit(np.r_[score, score][:, None], np.r_[np.ones(len(y)), np.zeros(len(y))], sample_weight=np.r_[w * y, w * (1 - y)])
    return float(m.intercept_[0]), float(m.coef_[0, 0])


def rated(month, score, cut):
    """Score of the call a rated sound belongs to, your verdict, and how many listed calls it stands for."""
    d = april("april_b") if month == "april" else june()
    e = dict(d, score=score)
    lead, span, g, _ = as_calls(e, tidy(e, cut))
    rows = tidy(e, cut)
    if month == "april":
        i = lead[d["code"][lead] != ""]
        return score[i], np.array([CREDIT[c] for c in d["code"][i]]), d["weight"][i]
    said, stands = verdicts()
    touch, handling = on_mark(lead, span)
    m = lead[touch & ~handling]
    v = [(score[lead[n]], y, stands[band]) for n, q in enumerate(g) for i in q for band, y in [said.get(int(rows[i]), (None, None))] if band]
    s, y, w = map(np.array, zip(*v))
    return np.r_[score[m], s], np.r_[np.full(len(m), V.MARKED_ARE_REAL), y], np.r_[np.ones(len(m)), w]


def make(store=False):
    a, j = on_april("version2"), np.load(WORK / "taught" / "version2.npz")["june"]
    names, wide, own = N.load(WORK / "taught" / "names_version2_final.npz"), matrix(june(), True), len(N.describe.NAMES)
    assert np.abs(N.score(names, dict(x=wide[:, :own], near=wide[:, own:]))[0] - j).max() < 1e-9          # stored as plain arrays, the model gives the same scores
    cuts = [float(np.sort(a)[::-1][int(r * HOURS["april"]) - 1]) for r in RATES]
    fits = []
    for month, s in (("april", a), ("june", j)):
        x, y, w = rated(month, s, cuts[1])
        fits.append(curve(x, y, w))
        p = 1 / (1 + np.exp(-(fits[-1][0] + fits[-1][1] * x)))
        part = [(lo, hi, (x >= lo) & (x < hi)) for lo, hi in ((cuts[1], -1), (-1, cuts[0]), (cuts[0], 99))]
        print(f"{month}: curve {fits[-1]}, {len(x)} rated or marked. Said and predicted by score:", [(round(lo, 1), round((w * y)[q].sum() / w[q].sum(), 2), round((w * p)[q].sum() / w[q].sum(), 2)) for lo, hi, q in part])
    made, target = OUT / "names_v2.npz", SM / "weights" / "names_v2.npz"
    OUT.mkdir(exist_ok=True)
    N.save(made, dict(names, cuts=np.array(cuts), chance=np.array(fits)))
    if store:
        target.write_bytes(made.read_bytes())
        sums = SM / "weights" / "SHA256SUMS"
        keep = [q for q in sums.read_text().splitlines() if not q.endswith(target.name)]
        sums.write_text("\n".join([*keep, f"{sha256(target.read_bytes()).hexdigest()}  {target.name}"]) + "\n")
    print("cuts", cuts)
    print("the tool's names_v2.npz is", "the same file" if target.exists() and made.read_bytes() == target.read_bytes() else "DIFFERENT")


def accept(results=None):
    """The tool's own run, judged like the measurements in fixes.py. Keeps one row per call for the diary."""
    import find_calls2 as F2
    results = Path(results) if results else next(p for p in RUNS if (p / "D1_180626" / "calls.csv").exists())
    print("reading", results)
    final, inv, ok, kept = N.load(F2.NAMES), __import__("data").inventory(), True, []
    held = {g: dict(N.load(WORK / "taught" / f"names_version2_{g}.npz"), cuts=final["cuts"], chance=final["chance"]) for g in "ABCD"}
    want = {(r["month"], r["list"]): r for r in csv.DictReader((DATA / "before_after.tsv").open(), delimiter="\t")}
    for month, folders in (("april", ("D1_080426", "D1_120426")), ("june", ("D1_180626",))):
        rec, span, members, ev, seen, hours = [], [], [], [], 0, 0.0
        for folder in folders:
            files = sorted((results / folder / "heard").glob("*.npz"))
            with (results / folder / "calls.csv").open() as f:
                listed_by_tool = sum(1 for _ in f) - 1
            total = 0
            for n, p in enumerate(files):
                key = f"{folder}/{p.name.split('.ch')[0]}.flac"
                h = dict(np.load(p))
                hours += float(h["seconds"]) / 3600
                seen += len(h["start"])
                total += len(F2.whole(final, h, float(final["cuts"][1]))[0])
                for c in F2.whole(final if month == "june" else held[inv[key]["group"]], h, float(final["cuts"][1]))[0]:
                    if n == 0 and c["start"] < 180:                   # people talk while the recorder goes in, left out in all measurements
                        continue
                    rec.append(key)
                    span.append((c["start"], c["end"]))
                    members.append(range(len(ev), len(ev) + len(c["lines"])))
                    ev += [dict(start=h["start"][i], end=h["end"][i], frame=h["frame"][h["at"][i]:h["at"][i + 1]], freq=h["freq"][h["at"][i]:h["at"][i + 1]]) for i in c["lines"]]
                    kept.append((key, c["start"], c["end"], c["type"], c["score"]))
            ok &= total == listed_by_tool
            print(f"{folder}: {len(files)} recordings, {listed_by_tool} calls in calls.csv, {total} when counted again from what was heard")
        found = count(marks(month), rec, span, members, ev)[1]
        w = want[month, "+ dolphins left out = version 2"]
        same = abs(len(rec) - int(w["rows"])) <= 0.01 * int(w["rows"]) and all(abs(found[k] - int(w[f"{k}s_found"])) <= 2 for k in KINDS)
        ok &= same
        print(f"{month}: {hours:.1f} h, the tool lists {len(rec)} calls and finds {found['chirp']} chirps and {found['trill']} trills. Measured: {w['rows']}, {w['chirps_found']}, {w['trills_found']}. {'SAME' if same else 'DIFFERENT'}")
    OUT.mkdir(exist_ok=True)
    (OUT / "calls.json").write_text(json.dumps(kept))
    print("ACCEPTED" if ok else "NOT ACCEPTED")
    return ok


if __name__ == "__main__":
    what, *more = sys.argv[1:]
    if what == "make":
        make("store" in more)
    elif not accept(*more):
        sys.exit(1)
