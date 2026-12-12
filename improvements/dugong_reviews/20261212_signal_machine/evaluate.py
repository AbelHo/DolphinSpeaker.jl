"""Score a finished April scan and write the numbers to results/.

    python evaluate.py heard/june_a

Rows: the ear alone (no labels anywhere) and the ear plus names learned from
existing marks, each date group scored by a model fitted on the other three.
"""
import argparse
import json
import warnings

import numpy as np

import calls
import data
import describe
import hear
import name as N
import score as S
import table as T

warnings.filterwarnings("ignore")


def reach(t):
    """{(recording, reference): calls whose contour runs through at least half of that mark}."""
    by, out = {}, {}
    for i, r in enumerate(t["rec"]):
        by.setdefault(r, []).append(i)
    for rec, (span, kind, band) in S.TRUTH.items():
        ids = by.get(rec, [])
        ends = np.array([t["ev"][i]["end"] for i in ids])
        starts = np.array([t["ev"][i]["start"] for i in ids])
        for n, ((a, b), (lo, hi)) in enumerate(zip(span, band)):
            grid = np.linspace(a, b, 40)
            for j in np.flatnonzero((ends > a) & (starts < b)) if len(ids) else ():
                f, c = describe.contour(t["ev"][ids[j]])
                y = np.interp(grid, f * describe.HOP / describe.SR, c, left=-1, right=-1)
                if ((y > lo - 150) & (y < hi + 150)).mean() >= 0.5:
                    out.setdefault((rec, n), []).append(ids[j])
    return out


def found(t, score, cut, through):
    """Marked calls matched one-to-one, or at least half traversed by one heard call.

    The annotator often boxed only the loud stretches of one long call. Temporal
    IoU counts those as misses although the call was heard.
    """
    _, _, ids = S.hits(N.ranked(t, score), cut)
    got = {(r, i) for r, i, _ in ids} | {k for k, v in through.items() if score[v].max() >= cut}
    out = dict(chirp=0, trill=0)
    for rec, i in got:
        out[S.TRUTH[rec][1][i]] += 1
    return out


def rows(t, score, name, through):
    rep = S.report(N.ranked(t, score))
    s = np.sort(score)[::-1]
    for b, n in S.BUDGETS.items():
        if n <= len(s):
            rep[b]["found"] = found(t, score, s[n - 1], through)
    rep["ceiling"]["found"] = found(t, score, -np.inf, through)
    S.show(name, rep)
    print(" " * 34, " ".join(f"found {b}: {sum(rep[b]['found'].values())}" for b in (*S.BUDGETS, "ceiling") if b in rep))
    return rep


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folder")
    args = ap.parse_args()
    t = T.load(args.folder)
    out = dict(hours=round(S.HOURS, 3), calls=len(t["ev"]), references=dict(chirp=834, trill=240))
    col = describe.NAMES.index
    through = reach(t)
    null = [e for v in hear.pool(args.folder, "null").values() for e in calls.group(v)]
    length = lambda e: e["frame"][-1] - e["frame"][0] + 1
    brief = lambda o, n: o * np.minimum(1, n / 8)                     # mean odds, short blips held back
    loud = brief(t["x"][:, col("odds_mean")], np.array([length(e) for e in t["ev"]]))
    quiet = np.sort([brief(e["odds"].mean(), length(e)) for e in null])[::-1]
    out["ear alone"] = rows(t, loud, "ear alone, no labels", through)
    out["scrambled control"] = {}
    for rate in (0.1, 0.5, 2, 10):
        k = int(rate * S.HOURS)
        if k < len(quiet):
            f, n, _ = S.hits(N.ranked(t, loud), quiet[k])
            out["scrambled control"][f"{rate}/h"] = dict(cut=float(quiet[k]), heard_per_hour=round(n / S.HOURS, 1), **f)
            print(f"  {rate} scrambled events/h -> {n / S.HOURS:.1f} heard/h, marked calls {f}")
    for label, near in (("named by sound", False), ("named by sound and company", True)):
        s = N.held_out(N.matrix(t, near), t)
        np.save(T.ART / args.folder / f"{label.replace(' ', '_')}.npy", s)
        out[label] = rows(t, s, label, through)
    path = data.HERE / "results" / f"{args.folder.replace('/', '_')}.json"
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
