"""Rows that repeat another row, what merging them does, and whether each marked call is counted once.

    from repeats import merge       # groups of rows that belong to one call
"""
from collections import Counter

from common import *

RATIOS = (1, 1.5, 2, 3, 4)


def same_call(a, b, touch=0.02):
    """Two heard lines belong to one call if they run together at the same pitch or at a simple ratio, or one continues the other."""
    fa, fb = np.asarray(a["frame"]), np.asarray(b["frame"])
    lo, hi = max(fa[0], fb[0]), min(fa[-1], fb[-1])
    if hi - lo < -touch / HOP:
        return False
    if hi - lo >= 2:
        g = np.arange(lo, hi + 1)
        ya, best = np.interp(g, fa, a["freq"]), 9.0
        for shift in range(-2, 3):                                    # a few milliseconds change the ratio of steep sweeps
            q = np.log2(np.interp(g + shift, fb, b["freq"]) / ya)
            m = np.median(q)
            best = min(best, np.median(np.abs(q - m)) + min(abs(abs(m) - np.log2(r)) for r in RATIOS))
        return best < 0.10
    a, b = (a, b) if fa[-1] <= fb[-1] else (b, a)
    return abs(np.log2(b["freq"][0] / a["freq"][-1])) < 0.15


def merge(rec, ev):
    """Lists of row numbers, one list per call."""
    up = list(range(len(ev)))

    def root(x):
        while up[x] != x:
            up[x] = up[up[x]]
            x = up[x]
        return x

    for r in np.unique(rec):
        ids = np.flatnonzero(rec == r)
        ids = ids[np.argsort([ev[i]["start"] for i in ids])]
        for n, i in enumerate(ids):
            for j in ids[n + 1:]:
                if ev[j]["start"] > ev[i]["end"] + 8:
                    break
                if ev[j]["start"] <= ev[i]["end"] + 0.02 and same_call(ev[i], ev[j]):
                    up[root(j)] = root(i)
    out = defaultdict(list)
    for i in range(len(ev)):
        out[root(i)].append(i)
    return list(out.values())


def as_calls(d, rows, merged=True):
    """One entry per call: the best-scored row, the whole span, the rows inside."""
    ev = [d["ev"][i] for i in rows]
    g = merge(d["rec"][rows], ev) if merged else [[i] for i in range(len(rows))]
    lead = np.array([rows[max(q, key=lambda i: d["score"][rows[i]])] for q in g])
    span = [(min(ev[i]["start"] for i in q), max(ev[i]["end"] for i in q)) for q in g]
    return lead, span, g, ev


def joined(refs, pause):
    """Marked trills at the same pitch with a pause of at most `pause` seconds become one call."""
    out = {}
    for k, v in refs.items():
        keep = []
        for m in sorted(v):
            for q in keep[::-1]:
                if m[4] == q[4] == "trill" and m[0] - q[1] <= pause and min(q[3], m[3]) - max(q[2], m[2]) >= 0.5 * min(q[3] - q[2], m[3] - m[2]):
                    q[:4] = min(q[0], m[0]), max(q[1], m[1]), min(q[2], m[2]), max(q[3], m[3])
                    break
            else:
                keep.append(list(m))
        out[k] = [tuple(q) for q in keep]
    return out


def counted(refs, rec, span, groups, ev):
    """For each marked call: counted once, shares one row with another mark, counted more than once, or missed."""
    by = defaultdict(list)
    for i, r in enumerate(rec):
        by[r].append(i)
    links, all_marks = [], []
    for k, v in refs.items():
        for m in v:
            grid = np.linspace(m[0], m[1], 40)
            for i in by[k]:
                s, e = span[i]
                if e <= m[0] or s >= m[1]:
                    continue
                ok = (min(e, m[1]) - max(s, m[0])) / (max(e, m[1]) - min(s, m[0])) >= 0.3
                if not ok:
                    on = np.zeros(40, bool)
                    for j in groups[i]:
                        c = np.interp(grid, np.asarray(ev[j]["frame"]) * HOP, ev[j]["freq"], left=-1, right=-1)
                        on |= (c > m[2] - 150) & (c < m[3] + 150)
                    ok = on.mean() >= 0.5
                if ok:
                    links.append((len(all_marks), i))
            all_marks.append(m[4])
    per_mark, per_row, rows_of = Counter(a for a, _ in links), Counter(b for _, b in links), defaultdict(list)
    for a, b in links:
        rows_of[a].append(b)
    out = {k: Counter() for k in KINDS}
    for a, kind in enumerate(all_marks):
        word = ("missed" if not per_mark[a] else "shares a row" if all(per_row[b] > 1 for b in rows_of[a]) else "once" if per_mark[a] == 1 else "more than once")
        out[kind][word] += 1
    return out


def main():
    table = []
    for label, d, refs, n, hours in (("June, packaged", june(), marks("june"), None, HOURS["june"]), ("April, packaged", april("april_b"), marks("april"), 2959, HOURS["april"]), ("April, twin", april("june_b2"), marks("april"), 2959, HOURS["april"])):
        rows = np.flatnonzero(d["score"] >= d["cut"]) if n is None else top(d, n)
        for merged in (False, True):
            lead, span, g, ev = as_calls(d, rows, merged)
            m, f, _ = count(refs, d["rec"][lead], span, g, ev)
            table.append(dict(list=label, merged=merged, rows=len(lead), per_hour=round(len(lead) / hours, 1), chirps_found=f["chirp"], trills_found=f["trill"], chirps_one_to_one=m["chirp"], trills_one_to_one=m["trill"]))
            print("  ", table[-1])
        for pause in (0.0, 0.5):
            c = counted(joined(refs, pause), d["rec"][lead], span, g, ev)
            print(f"      counting after merging, trill pauses up to {pause} s joined:", {k: {w: f"{q} ({q / sum(v.values()):.0%})" for w, q in v.most_common()} for k, v in c.items()})
    save("merging.tsv", table)


if __name__ == "__main__":
    main()
