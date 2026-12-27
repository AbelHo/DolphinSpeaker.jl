"""Before and after: the packaged list against version 2, one repair at a time.

April with dates held out, June at the score carried over from April, Langkawi and the dolphins with a model that never heard
that year or that meeting. Version 2 itself is sorted and joined by the tool's own code (`by_tool`).

    python scripts/fixes.py        # half a minute. Writes data/before_after.tsv and data/before_after_places.tsv
"""
from common import *
import find_calls2 as F2                                                           # noqa: E402
import one_call                                                                    # noqa: E402
from repeats import as_calls
from teach import DOLPHINS, FREE, PERLIS, matrix, on_april, place, unheard, without

BEFORE, NOW = "+ dolphins left out (27 December)", "+ dolphins named, high calls taught = version 2"
nth = lambda s, n: float(np.sort(s)[::-1][n - 1])
RATES = dict(clean=10, balanced=26, complete=40)                      # version 2's settings: heard lines per hour in April that reach the cut. Balanced was 24 until 27 December
AT = {k: int(v * HOURS["april"]) for k, v in RATES.items()}


def tidy(d, cut, drop=True):
    """Listed rows without the almost level machine tones."""
    return np.flatnonzero((d["score"] >= cut) & ~(one_call.flat(d["low"], d["high"], d["start"], d["end"]) & drop))


def plain(d, score, cut, drop=True, merged=True):
    """A list with one score, as before version 2 knew dolphins: rows, and for each call its best row, span, members (positions in rows), lines."""
    e = dict(d, score=score)
    rows = tidy(e, cut, drop)
    return rows, *as_calls(e, rows, merged)


def named(month, arm="version2"):
    """Chances, score, and chirp or trill of every sound at the dugong site by the tool's naming model. April by models that never saw the marks of that date."""
    d = april("april_b") if month == "april" else june()
    m, held = matrix(d, True), d["group"] if month == "april" else np.full(len(d["rec"]), "final")
    p, score, trill = np.zeros((len(m), 3)), np.zeros(len(m)), np.zeros(len(m), bool)
    for h in np.unique(held):
        q, names = held == h, N.load(WORK / "taught" / f"names_{arm}_{h}.npz")
        p[q] = N.chances(names, given(names, m[q]))
        score[q], trill[q] = N.score(names, given(names, m[q]), p[q])
    return d, p, score, trill


def by_tool(month, cut, types=F2.DUGONG, arm="version2"):
    """The same as `plain`, sorted and joined by the tool. Only calls of these types."""
    d, p, score, trill = named(month, arm)
    kind, got = N.who(p, cut), []
    for r in np.unique(d["rec"]):
        q = np.flatnonzero(d["rec"] == r)
        lines = [(np.asarray(d["ev"][i]["frame"]), np.asarray(d["ev"][i]["freq"], float)) for i in q]
        got += [(q[c["best"]], (c["start"], c["end"]), q[c["lines"]]) for c in F2.calls({k: d[k][q] for k in ("start", "end", "low", "high")}, lines, kind[q], score[q], trill[q]) if c["type"] in types]
    rows = np.unique(np.concatenate([np.zeros(0, int), *(g for _, _, g in got)]))
    return rows, np.array([b for b, _, _ in got], int), [s for _, s, _ in got], [np.searchsorted(rows, g).tolist() for _, _, g in got], [d["ev"][i] for i in rows]


def line(month, label, d, got, other=None):
    """One row of the table. other: the list with the sounds that could be either as well, and the number of dolphins."""
    from june_verdicts import real
    rows, lead, span, g, ev = got
    refs = marks(month)
    n = {k: sum(r[4] == k for v in refs.values() for r in v) for k in KINDS}
    f = count(refs, d["rec"][lead], span, g, ev)[1]
    row = dict(month=month, list=label, rows=len(lead), per_hour=round(len(lead) / HOURS[month], 1), chirps_found=f["chirp"], trills_found=f["trill"], chirps=round(f["chirp"] / n["chirp"], 3), trills=round(f["trill"] / n["trill"], 3))
    if month == "april":                                              # by your ratings of 18 December, unsure as half
        p, lo, hi, k = real_share(d, lead, half=("P", "U"))
        sure = real_share(d, lead)[0]
    else:                                                             # by your verdicts of 27 December
        p, lo, hi, sure, _, k = real(rows, g, lead, span)
    row |= dict(real=round(p, 3), low90=round(lo, 3), high90=round(hi, 3), sure_only=round(sure, 3), ratings=k, dolphin_or_dugong="", dolphins="", chirps_found_with_these="", trills_found_with_these="")
    if other:
        (_, lead, span, g, ev), dolphins = other
        f = count(refs, d["rec"][lead], span, g, ev)[1]
        row |= dict(dolphin_or_dugong=len(lead) - row["rows"], dolphins=dolphins, chirps_found_with_these=f["chirp"], trills_found_with_these=f["trill"])
    print("  ", row)
    return row


def main():
    table, d, u = [], april("april_b"), june()
    arms = ("places", "dolphins", "around", "version2")
    taught, final = {k: on_april(k) for k in arms}, {k: np.load(WORK / "taught" / f"{k}.npz") for k in arms}
    for month, q in (("april", d), ("june", u)):
        old, new = q["score"], {k: taught[k] if month == "april" else final[k]["june"] for k in taught}
        table += [line(month, "version 1", q, plain(q, old, q["cut"], False, False)), line(month, "+ one entry per call", q, plain(q, old, q["cut"], False)), line(month, "+ flat tones dropped", q, plain(q, old, q["cut"])),
                  line(month, "+ taught by place", q, plain(q, new["places"], nth(taught["places"], 2959))),
                  line(month, "tried: also taught with dolphins", q, plain(q, new["dolphins"], nth(taught["dolphins"], 2959))),
                  line(month, BEFORE, q, plain(q, new["around"], nth(taught["around"], 2959)))]
        for n, label in ((AT["balanced"], NOW), (AT["clean"], "version 2, clean"), (AT["complete"], "version 2, complete")):
            cut = nth(taught["version2"], n)
            table.append(line(month, label, q, by_tool(month, cut), (by_tool(month, cut, (*F2.DUGONG, F2.EITHER)), len(by_tool(month, cut, (F2.DOLPHIN,))[1]))))
        table.insert(-2, line(month, "version 1, clean", q, plain(q, old, CLEAN if month == "june" else nth(d["score"], 1233), False, False)))
    for r in table:
        if "complete" in r["list"]:                                   # its weakest sounds were never rated
            r |= dict(real="", low90="", high90="", sure_only="", ratings="")
    save("before_after.tsv", table)
    places, now = [], np.load(WORK / "elsewhere_scores.npz")
    for p in (*FREE, *DOLPHINS, PERLIS):                              # Perlis-Kedah is no test: nobody ever looked for dugongs there
        z = {k: np.load(WORK / "taught" / f"{names.get(p, k)}.npz") for k, names in (("places", without), ("around", {q: f"around_without_{q}" for q in unheard}))}
        plainly, names = WORK / "taught" / f"dolphins_without_{p}.npz", N.load(WORK / "taught" / f"names_{unheard.get(p, 'version2')}_final.npz")
        row = dict(place=p, dugongs="none" if p != PERLIS else "not known", hours=0.0, version_1=0, taught_by_place=0, tried_dolphins_only=0 if plainly.exists() else "", on_27_december=0, version_2=0, dolphin_or_dugong=0, dolphins=0)
        for f in sorted([*(WORK / "elsewhere").glob("*.npz"), *(WORK / "dolphins").glob("*.npz")]):
            if place(f) == p:
                h, k = np.load(f), f.name.removesuffix(".npz").removesuffix(".ch1")
                row["hours"] += float(h["seconds"]) / 3600
                if not len(h["start"]):
                    continue
                keep = ~one_call.flat(h["low"], h["high"], h["start"], h["end"])
                row["version_1"] += int((now[k] >= BALANCED).sum())
                row["taught_by_place"] += int(((z["places"][k] >= nth(taught["places"], 2959)) & keep).sum())
                if plainly.exists():
                    row["tried_dolphins_only"] += int(((np.load(plainly)[k] >= nth(taught["dolphins"], 2959)) & keep).sum())
                row["on_27_december"] += int(((z["around"][k] >= nth(taught["around"], 2959)) & keep).sum())
                m = np.concatenate((h["x"], h["near"], around.surroundings(h["x"], h["start"], h["end"])), 1)
                kind = N.who(N.chances(names, given(names, m)), nth(taught["version2"], AT["balanced"]))
                for what, of in (("version_2", N.DUGONG), ("dolphin_or_dugong", N.EITHER), ("dolphins", N.DOLPHIN)):
                    row[what] += int(((kind == of) & (keep | (of == N.DOLPHIN))).sum())
        places.append(dict(row, hours=round(row["hours"], 1)))
        print("  ", places[-1])
    save("before_after_places.tsv", places)


if __name__ == "__main__":
    main()
