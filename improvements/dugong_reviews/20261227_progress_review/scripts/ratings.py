"""What your 1,009 ratings say about the list, by rank and by date, and about the old detector's 'false alarms'."""
from collections import Counter

from common import *

rank_rows, day_rows, list_rows = [], [], []
import data                                                                        # noqa: E402

hours = defaultdict(float)
for r, v in data.inventory().items():
    hours[r[16:18]] += v["frames"] / 48000 / 3600
for ear, label in (("april_b", "packaged"), ("june_b2", "twin")):
    d = april(ear)
    order = np.argsort(-d["score"], kind="stable")
    marked = np.isin(d["word"], KINDS)
    lo = 0
    for hi in (600, 1233, 1850, 2466, 2959):
        rows = order[lo:hi]
        p, a, b, n = real_share(d, rows)
        rank_rows.append(dict(detector=label, ranks=f"{lo + 1}-{hi}", clear_call=round(p, 3), low90=round(a, 3), high90=round(b, 3), ratings=n, has_a_mark=round(marked[rows].mean(), 3)))
        lo = hi
    for n_list in (1233, 1850, 2466, 2959):
        rows = top(d, n_list)
        p, a, b, n = real_share(d, rows)
        half = real_share(d, rows, half=("P",))[0]
        tail = real_share(d, order[2100:n_list])[0] if n_list > 2100 else p
        inside = d["frame"][rows].mean()
        f = listed(marks("april"), d, rows)[1]
        list_rows.append(dict(detector=label, detections=n_list, per_hour=round(n_list / HOURS["april"], 1), chirps_found=round(f["chirp"] / 834, 3), trills_found=round(f["trill"] / 240, 3),
                              clear_call=round(p, 3), low90=round(a, 3), high90=round(b, 3), possible_as_half=round(half, 3), never_rated=round(1 - inside, 3),
                              if_never_rated_are_like_the_tail=round(inside * p + (1 - inside) * tail, 3), ratings=n))
    bad, good = np.isin(d["code"], ("N", "O")), d["code"] == "C"
    for day in sorted(hours):
        q = np.array([r[16:18] == day for r in d["rec"]])
        day_rows.append(dict(detector=label, april=int(day), hours=round(hours[day], 1), clear_per_hour=round(d["weight"][q & good].sum() / hours[day], 1),
                             rejected_per_hour=round(d["weight"][q & bad].sum() / hours[day], 1), ratings=int((q & (good | bad)).sum())))
    un = d["frame"] & (d["word"] == "")
    p, a, b, n = real_share(d, np.flatnonzero(un))
    print(f"{label}: of {un.sum()} listed sounds without any mark, {p:.0%} [{a:.0%}-{b:.0%}] are clear calls by your ear (n={n})")
save("ratings_by_rank.tsv", rank_rows)
save("ratings_by_date.tsv", day_rows)
save("list_quality.tsv", list_rows)
for t in (rank_rows, list_rows, day_rows):
    print()
    for r in t:
        print("  ", "  ".join(f"{k} {v}" for k, v in r.items()))

# the best list before 12 December: 1,233 alerts, 438 of them "far from every mark"
d = april("june_b2")
sure, likely = np.sort(d["score"])[::-1][[1232, 1849]]
by = defaultdict(list)
for i in np.argsort(-d["score"]):
    by[d["rec"][i]].append(i)
tally = defaultdict(Counter)
for a in data.alerts():
    got = -99.0
    for i in by[a["recording"]]:
        e = d["ev"][i]
        lo, hi = max(a["start"], e["start"]), min(a["end"], e["end"])
        if hi - lo >= 0.3 * min(a["end"] - a["start"], e["end"] - e["start"]):
            c = np.interp(np.linspace(lo, hi, 9), np.asarray(e["frame"]) * HOP, e["freq"])
            if ((c > a["low"] - 200) & (c < a["high"] + 200)).mean() >= 0.5:
                got = d["score"][i]
                break
    tally[a["association"]]["on a call the new detector is sure of" if got >= sure else "on a likely call" if got >= likely else "neither"] += 1
print("\nThe best earlier list, 1,233 alerts, by what they were called then:")
for k, v in tally.items():
    print(f"   {k:10s} {dict(v)}")
on = sum(v["on a call the new detector is sure of"] + v["on a likely call"] for v in tally.values())
print(f"   {on} of 1,233 ({on / 1233:.0%}) touch a sure or likely call. The marks confirmed 384 (31%).")
