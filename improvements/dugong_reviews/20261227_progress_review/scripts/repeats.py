"""Rows that repeat another row, what joining them does, and whether each marked call is counted once.

The rule is the tool's own, one_call.py. `same_call` and `merge` are its first version. They stay only because the June
listening test was drawn from the list they gave.
"""
from collections import Counter

from common import *
import one_call                                                                    # noqa: E402

RATIOS = (1, 1.5, 2, 3, 4)


def same_call(a, b, touch=0.02):
    """First version. Too loose: at the ratio 1.5 it joins no more pairs than at the meaningless ratios next to it (see `ratios`)."""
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
    """First version. Lists of row numbers, one list per call."""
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


def join(d, rows, ev):
    """The tool's rule, recording by recording."""
    lines, out = [(np.asarray(e["frame"]), np.asarray(e["freq"], float)) for e in ev], []
    for r in np.unique(d["rec"][rows]):
        ids = np.flatnonzero(d["rec"][rows] == r)
        out += [[int(ids[i]) for i in g] for g in one_call.join([lines[i] for i in ids], d["start"][rows][ids], d["end"][rows][ids], d["trill"][rows][ids])]
    return out


def as_calls(d, rows, merged=True, first_version=False):
    """One entry per call: the best-scored row, the whole span, the rows inside."""
    ev = [d["ev"][i] for i in rows]
    g = merge(d["rec"][rows], ev) if merged and first_version else join(d, rows, ev) if merged else [[i] for i in range(len(rows))]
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


def ratios():
    """Listed lines that sound together: how many pairs would be joined if harmonics sat at this ratio? Real ones give a peak."""
    pairs = []
    for d in (april("april_b"), june()):
        rows = np.flatnonzero(d["score"] >= d["cut"])
        for r in np.unique(d["rec"][rows]):
            ids = rows[d["rec"][rows] == r]
            for n, i in enumerate(ids):
                for j in ids[n + 1:]:
                    (fa, ya), (fb, yb) = ((np.asarray(d["ev"][k]["frame"]), d["ev"][k]["freq"]) for k in (i, j))
                    g = one_call.shared(fa, fb)
                    if len(g) > 2:
                        q = [np.log2(np.interp(g + s, fb, yb) / np.interp(g, fa, ya)) for s in range(-2, 3)]
                        pairs.append(([(abs(np.median(v)), np.median(np.abs(v - np.median(v)))) for v in q], bool(d["trill"][i] or d["trill"][j])))
    grid = np.round(2 ** np.arange(0, 2.2, 0.05), 2)
    save("ratios.tsv", [dict(ratio=r, **{name: sum(min(off + abs(m - np.log2(r)) for m, off in v) < one_call.HARMONIC for v, t in pairs if t == kind) for name, kind in (("a_trill_in_the_pair", True), ("two_chirps", False))}) for r in grid])


def main():
    ratios()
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
