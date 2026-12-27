"""Before and after: the packaged list against version 2, one repair at a time (join, drop flat tones, taught by place, dolphins).

April with dates held out, June at the score carried over from April, Langkawi and the dolphins with a model that never heard
that year or that meeting.
"""
from common import *
import one_call                                                                    # noqa: E402
from repeats import as_calls
from teach import DOLPHINS, FREE, PERLIS, on_april, place, unheard, without


def tidy(d, cut, drop=True):
    """Listed rows without the almost level machine tones."""
    return np.flatnonzero((d["score"] >= cut) & ~(one_call.flat(d["low"], d["high"], d["start"], d["end"]) & drop))


def line(month, label, d, score, cut, drop, merged):
    from june_verdicts import real
    e = dict(d, score=score)
    rows = tidy(e, cut, drop)
    lead, span, g, ev = as_calls(e, rows, merged)
    refs = marks(month)
    n = {k: sum(r[4] == k for v in refs.values() for r in v) for k in KINDS}
    f = count(refs, d["rec"][lead], span, g, ev)[1]
    row = dict(month=month, list=label, rows=len(lead), per_hour=round(len(lead) / HOURS[month], 1), chirps_found=f["chirp"], trills_found=f["trill"], chirps=round(f["chirp"] / n["chirp"], 3), trills=round(f["trill"] / n["trill"], 3))
    if month == "april":                                              # by your ratings of 18 December, unsure as half
        p, lo, hi, k = real_share(e, lead, half=("P", "U"))
        sure = real_share(e, lead)[0]
    else:                                                             # by your verdicts of 27 December
        p, lo, hi, sure, _, k = real(rows, g, lead, span)
    row |= dict(real=round(p, 3), low90=round(lo, 3), high90=round(hi, 3), sure_only=round(sure, 3), ratings=k)
    print("  ", row)
    return row


def main():
    table, d, u = [], april("april_b"), june()
    arms = ("places", "dolphins", "version2")
    taught, final = {k: on_april(k) for k in arms}, {k: np.load(WORK / "taught" / f"{k}.npz") for k in arms}
    cut = lambda s, n: np.sort(s)[::-1][n - 1]
    for month, q in (("april", d), ("june", u)):
        old, new = q["score"], {k: taught[k] if month == "april" else final[k]["june"] for k in taught}
        table += [line(month, "version 1", q, old, q["cut"], False, False), line(month, "+ one entry per call", q, old, q["cut"], False, True), line(month, "+ flat tones dropped", q, old, q["cut"], True, True),
                  line(month, "+ taught by place", q, new["places"], cut(taught["places"], 2959), True, True),
                  line(month, "tried: also taught with dolphins", q, new["dolphins"], cut(taught["dolphins"], 2959), True, True),
                  line(month, "+ dolphins left out = version 2", q, new["version2"], cut(taught["version2"], 2959), True, True),
                  line(month, "version 1, clean", q, old, CLEAN if month == "june" else cut(d["score"], 1233), False, False),
                  line(month, "version 2, clean", q, new["version2"], cut(taught["version2"], 1233), True, True), line(month, "version 2, complete", q, new["version2"], cut(taught["version2"], 4932), True, True)]
    for r in table:
        if "complete" in r["list"]:                                   # its weakest sounds were never rated
            r |= dict(real="", low90="", high90="", sure_only="", ratings="")
    save("before_after.tsv", table)
    places, now = [], np.load(WORK / "elsewhere_scores.npz")
    for p in (*FREE, *DOLPHINS, PERLIS):                              # Perlis-Kedah is no test: nobody ever looked for dugongs there
        z = {k: np.load(WORK / "taught" / f"{names.get(p, k)}.npz") for k, names in (("places", without), ("version2", unheard))}
        plain = WORK / "taught" / f"dolphins_without_{p}.npz"
        row = dict(place=p, dugongs="none" if p != PERLIS else "not known", hours=0.0, version_1=0, taught_by_place=0, tried_dolphins_only=0 if plain.exists() else "", version_2=0)
        for f in sorted([*(WORK / "elsewhere").glob("*.npz"), *(WORK / "dolphins").glob("*.npz")]):
            if place(f) == p:
                h, k = np.load(f), f.name.removesuffix(".npz").removesuffix(".ch1")
                keep = ~one_call.flat(h["low"], h["high"], h["start"], h["end"]) if len(h["start"]) else np.zeros(0, bool)
                row["hours"] += float(h["seconds"]) / 3600
                row["version_1"] += int((now[k] >= BALANCED).sum())
                row["taught_by_place"] += int(((z["places"][k] >= cut(taught["places"], 2959)) & keep).sum())
                if plain.exists():
                    row["tried_dolphins_only"] += int(((np.load(plain)[k] >= cut(taught["dolphins"], 2959)) & keep).sum())
                row["version_2"] += int(((z["version2"][k] >= cut(taught["version2"], 2959)) & keep).sum())
        places.append(dict(row, hours=round(row["hours"], 1)))
        print("  ", places[-1])
    save("before_after_places.tsv", places)


if __name__ == "__main__":
    main()
