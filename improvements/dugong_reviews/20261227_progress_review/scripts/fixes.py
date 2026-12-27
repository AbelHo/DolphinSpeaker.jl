"""Before and after: the packaged list against the three safe fixes together (merge repeats, drop flat tones, taught by place).

April with dates held out, June at the score carried over from April, other places with a model that never saw them.
"""
from common import *
from repeats import as_calls
from teach import FOUR, LGK21, LGK25, on_april

flat = lambda low, high, start, end: (high - low <= 100) & (end - start >= 0.3)
table, d, u = [], april("april_b"), june()
taught, final = {k: on_april(k) for k in ("places", "places_ratings")}, {k: np.load(WORK / "taught" / f"{k}.npz") for k in ("places", "places_ratings")}
cuts = {k: np.sort(v)[::-1][2958] for k, v in taught.items()}


def line(month, label, d, score, cut, drop, merged):
    e = dict(d, score=score)
    rows = np.flatnonzero((score >= cut) & ~(flat(d["low"], d["high"], d["start"], d["end"]) & drop))
    lead, span, g, ev = as_calls(e, rows, merged)
    refs = marks(month)
    n = {k: sum(r[4] == k for v in refs.values() for r in v) for k in KINDS}
    f = count(refs, d["rec"][lead], span, g, ev)[1]
    row = dict(month=month, list=label, rows=len(lead), per_hour=round(len(lead) / HOURS[month], 1), chirps_found=f["chirp"], trills_found=f["trill"], chirps=round(f["chirp"] / n["chirp"], 3), trills=round(f["trill"] / n["trill"], 3))
    p = real_share(e, lead) if month == "april" else ("", "", "", "")
    row |= dict(zip(("clear_call", "low90", "high90", "ratings"), (round(v, 3) if isinstance(v, float) else v for v in p)))
    row["possible_as_half"] = round(real_share(e, lead, half=("P",))[0], 3) if month == "april" else ""
    table.append(row)
    print("  ", row)


for month, q, old in (("april", d, d["score"]), ("june", u, u["score"])):
    line(month, "packaged", q, old, q["cut"], False, False)
    line(month, "+ repeats merged", q, old, q["cut"], False, True)
    line(month, "+ flat tones dropped", q, old, q["cut"], True, True)
    for k, label in (("places", "+ taught by place"), ("places_ratings", "+ taught by place and ratings")):
        line(month, label, q, taught[k] if month == "april" else final[k]["june"], cuts[k], True, True)
save("before_after.tsv", table)

A, B, now, places = np.load(WORK / "taught/places_A.npz"), np.load(WORK / "taught/places_B.npz"), np.load(WORK / "elsewhere_scores.npz"), []
for p in FOUR:
    row = dict(place=p, hours=0.0, packaged=0, fixed_never_seen=0)
    for f in sorted((WORK / "elsewhere").glob(f"{p}__*.npz")):
        h, k = np.load(f), f.name.removesuffix(".ch1.npz")
        ok = ~flat(h["low"], h["high"], h["start"], h["end"])
        z = (B if p in (LGK21, LGK25) else A)[k]                      # the model that was not taught with this place
        row["hours"] += float(h["seconds"]) / 3600
        row["packaged"] += int((now[k] >= BALANCED).sum())
        row["fixed_never_seen"] += int(((z >= cuts["places"]) & ok).sum())
    row["hours"] = round(row["hours"], 1)
    places.append(row)
    print("  ", row)
save("before_after_places.tsv", places)
