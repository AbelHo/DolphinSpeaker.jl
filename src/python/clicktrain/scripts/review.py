"""Review lists for a human listener: the places where this method is known to be weakest.

Reads the label files written by stage3.py (and work/trains_debug.csv, work/rejected_chains.csv). Writes, in
<out_dir>/review/, Audacity label files (import them on top of the audio) plus a CSV per list, and summary.md /
summary.json with the counts. Nothing here changes the labels.

  01_close_copies        a train with a second, regular sequence of detections at a locked lag of 0.3-1.5 ms that
                         the method labelled echo/multipath, at most 6 dB louder than the train. Echo, or a second
                         animal? In the comparison a human listener marked such copies as a second train in 4 of 12
                         windows (and doubted 2 of them). make_reading.py --copies-as-trains turns them into trains.
  02_low_evidence_trains trains accepted on timing alone (no direction support, no echo family).
  03_same_interval_overlaps  overlapping trains with the same interval (within 10 %): an unlinked echo copy (locked
                         lag) or two animals clicking at the same rate (drifting lag).
  04_weak_pieces_near_trains rejected chains that continue or sit next to an accepted train at a similar interval:
                         possibly missed clicks of that train (e.g. a weak burst masked by louder clicks).
  05_missing_clicks      expected click times inside trains (gaps of 2-6 intervals) where the detector found nothing.
  06_louder_later_arrivals  the same as 01, but the copy is more than 6 dB louder than the train: the method kept a
                         weak first arrival as the click (its arrival rule). Not a second animal; listed so the
                         requester can see how often the loudest arrival differs from the first one.

Run:  python3 review.py --params <out_dir>/params.toml
"""
import os, sys, json
sys.dont_write_bytecode = True   # keep the skill folder free of __pycache__
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import load_params, load_features, columns, parser, read_labels, work
import numpy as np
import pandas as pd


def final_labels(path):
    lab = pd.read_csv(path, sep="\t", header=None, names=["a", "b", "c"], dtype=str, keep_default_na=False, quoting=3)
    c = lab.c.values
    train = np.array([int(x[6:]) if x.startswith("train_") else 0 for x in c])
    tag = np.array([x.split(" ", 1)[1] if (x.startswith("false ") and " " in x) else ("" if x.startswith("train_") else "false")
                    for x in c], dtype=object)
    return train, tag


def tdoa_med(df, cols, idx, thr=0.6):
    """median TDOA per TDOA channel over the reliable clicks (samples at the recording's rate)"""
    out = []
    for td, xc in zip(cols["td"], cols["xc"]):
        ok = df[xc].values[idx] >= thr
        out.append(round(float(np.median(df[td].values[idx][ok])), 1) if ok.sum() >= 2 else np.nan)
    return out


def write_audacity(path, rows):
    """rows: (start, end, label)"""
    with open(path, "w") as f:
        for s, e, l in rows:
            f.write(f"{s:.6f}\t{e:.6f}\t{l}\n")


# ---------------------------------------------------------------- 01 close copies
COPY_COLUMNS = ["train", "side", "n_train", "n_copy", "share", "longest_run", "lag_ms", "lag_min_ms", "lag_max_ms",
                "lag_iqr_ms", "level_diff_db", "t0", "t1", "idx"]


def close_copies(t, L, train, tag, members, cc):
    """For each train and each side (copy after / before the train's clicks), match one free echo/multipath detection
    per click at a lag that stays locked (segment-wise mode over 20 clicks, residual within 0.1 ms). A train can have
    a copy on each side; the same copy found on both sides (steady bursts) is kept once, at the shorter lag."""
    lo, hi = cc["min_lag_ms"] / 1e3, cc["max_lag_ms"] / 1e3
    free = (train == 0) & np.isin(tag, ["echo", "multipath"])
    out = []
    for k, nodes in members.items():
        tt = t[nodes]
        found = []
        for side in (1, -1):
            cand = []            # (click position, detection, lag)
            for p, tk in enumerate(tt):
                a, b = (tk + lo, tk + hi) if side == 1 else (tk - hi, tk - lo)
                j0, j1 = np.searchsorted(t, a), np.searchsorted(t, b, "right")
                for j in range(j0, j1):
                    if free[j]:
                        cand.append((p, j, (t[j] - tk) * side))
            if len(cand) < cc["min_clicks"]:
                continue
            cand = np.array(cand)
            pos, det, lag = cand[:, 0].astype(int), cand[:, 1].astype(int), cand[:, 2]
            chosen = {}
            centres_used = []
            for s0 in range(0, len(tt), 20):
                m = (pos >= s0) & (pos < s0 + 20)
                if m.sum() < 3:
                    continue
                lg = lag[m]
                centres = np.unique(np.round(lg * 2e4) / 2e4)        # 0.05 ms grid
                score = [(np.abs(lg - c) <= 1e-4).sum() for c in centres]
                c = centres[int(np.argmax(score))]
                centres_used.append(c)
                for q in np.where(m)[0]:
                    if abs(lag[q] - c) <= 1e-4:
                        p_ = pos[q]
                        if p_ not in chosen or abs(lag[q] - c) < abs(chosen[p_][1] - c):
                            chosen[p_] = (det[q], lag[q], c)
            if len(chosen) < cc["min_clicks"]:
                continue
            ps = np.array(sorted(chosen))
            dets = np.array([chosen[p][0] for p in ps])
            if len(np.unique(dets)) < len(dets):                     # one detection may serve one click only
                _, first = np.unique(dets, return_index=True)
                keep = np.zeros(len(dets), bool); keep[first] = True
                ps, dets = ps[keep], dets[keep]
            lags = np.array([chosen[p][1] for p in ps]); resid = lags - np.array([chosen[p][2] for p in ps])
            share = len(ps) / len(tt)
            run = np.max(np.diff(np.r_[0, np.flatnonzero(np.diff(ps) != 1) + 1, len(ps)])) if len(ps) else 0
            iqr = float(np.subtract(*np.percentile(resid, [75, 25]))) * 1e3
            dL = float(np.median(L[dets]) - np.median(L[nodes[ps]]))
            if (share >= cc["min_share"] or run >= 10) and iqr <= cc["max_lag_iqr_ms"] and dL >= -cc["max_level_drop_db"]:
                used = np.array([chosen[p][2] for p in ps]) * 1e3
                r = dict(train=k, side="after" if side == 1 else "before", n_train=len(tt), n_copy=len(ps),
                         share=round(share, 2), longest_run=int(run), lag_ms=round(float(np.median(lags)) * 1e3 * side, 3),
                         lag_min_ms=round(float(used.min()), 2), lag_max_ms=round(float(used.max()), 2),
                         lag_iqr_ms=round(iqr, 3), level_diff_db=round(dL, 1), t0=float(t[dets].min()),
                         t1=float(t[dets].max()), idx=" ".join(str(int(x) + 1) for x in np.sort(dets)))
                found.append((r, set(dets.tolist())))
        if len(found) == 2:
            # in a steady burst the same copy can sit d after one click and ICI-d before the next: keep it once
            (r1, s1), (r2, s2) = found
            if len(s1 & s2) > 0.5 * min(len(s1), len(s2)):
                found = [min(found, key=lambda x: abs(x[0]["lag_ms"]))]
        out.extend(r for r, _ in found)
    return pd.DataFrame(out, columns=COPY_COLUMNS)     # header kept when there is no copy (make_reading reads it)


# ---------------------------------------------------------------- 03 same-interval overlaps (light's check_overlap)
def same_interval_overlaps(t, L, tr, members, df, cols):
    rows = []
    T0, T1, K = tr.t0.values, tr.t1.values, tr.train.values
    for i in range(len(tr)):
        for j in range(i + 1, min(i + 30, len(tr))):
            if T0[j] > T1[i]:
                break
            ov = min(T1[i], T1[j]) - max(T0[i], T0[j])
            short = min(T1[i] - T0[i], T1[j] - T0[j])
            if ov < 0.5 * short:
                continue
            A, B = members[K[i]], members[K[j]]
            lo_, hi_ = max(T0[i], T0[j]), min(T1[i], T1[j])
            sa = t[A][(t[A] >= lo_) & (t[A] <= hi_)]; sb = t[B][(t[B] >= lo_) & (t[B] <= hi_)]
            if len(sa) < 4 or len(sb) < 4:
                continue
            r = np.median(np.diff(sb)) / np.median(np.diff(sa))
            if not 0.9 < r < 1.1:
                continue
            pos = np.searchsorted(sa, sb, side="right") - 1
            d = (sb[pos >= 0] - sa[pos[pos >= 0]]) * 1e3
            if len(d) < 3:
                continue
            iqr = float(np.subtract(*np.quantile(d, [0.75, 0.25])))
            rows.append(dict(train_a=K[i], train_b=K[j], t0=lo_, t1=hi_, overlap_s=round(ov, 3),
                             ici_a_ms=round(np.median(np.diff(sa)) * 1e3, 2), ici_b_ms=round(np.median(np.diff(sb)) * 1e3, 2),
                             lag_ms=round(float(np.median(d)), 2), lag_iqr_ms=round(iqr, 2),
                             kind="locked lag (echo copy?)" if iqr <= 0.25 else "drifting lag (two animals?)",
                             level_a=round(float(np.median(L[A])), 1), level_b=round(float(np.median(L[B])), 1),
                             tdoa_a=tdoa_med(df, cols, A), tdoa_b=tdoa_med(df, cols, B)))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- 04 weak pieces next to trains
def weak_pieces(t, tr, members, rej):
    if rej is None or not len(rej):
        return pd.DataFrame()
    rows = []
    T0, T1, ICI = tr.t0.values, tr.t1.values, tr.ici_med.values / 1e3
    for r in rej.itertuples():
        if r.kind not in ("weak", "short_piece") or r.n < 3 or not np.isfinite(r.ici_med_ms):
            continue
        ici = r.ici_med_ms / 1e3
        best = None
        reach = np.maximum(4 * ICI, 0.02)              # 4 intervals, at least 20 ms (loud clicks can mask a burst)
        for k in np.where((T0 <= r.t1 + reach) & (T1 >= r.t0 - reach))[0]:
            ratio = ici / ICI[k]
            # same interval, or a chain that took every other click (ratio 2) or the train did (ratio 0.5)
            rel = ("same interval" if 0.8 <= ratio <= 1.25 else "every other click" if 1.6 <= ratio <= 2.5
                   else "train at every other click" if 0.4 <= ratio <= 0.625 else "")
            if not rel:
                continue
            gap = max(r.t0 - T1[k], T0[k] - r.t1, 0.0)
            if gap > reach[k]:
                continue
            inside = T0[k] <= r.t0 and r.t1 <= T1[k]
            cand = (gap, abs(np.log(ratio)), int(tr.train.values[k]), inside, rel)
            if best is None or cand[:2] < best[:2]:
                best = cand
        if best:
            rows.append(dict(kind=r.kind, n=int(r.n), t0=r.t0, t1=r.t1, ici_ms=round(r.ici_med_ms, 2),
                             near_train=best[2], gap_ms=round(best[0] * 1e3, 1), inside_train_span=bool(best[3]),
                             relation=best[4], idx=r.idx))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- 05 missing clicks
def missing_clicks(t, members):
    rows = []
    for k, nodes in members.items():
        tt = t[nodes]
        g = np.diff(tt)
        for q in range(len(g)):
            lo_, hi_ = max(0, q - 3), min(len(g), q + 4)
            nb = np.r_[g[lo_:q], g[q + 1:hi_]]
            I = np.median(nb) if len(nb) else g[q]
            if I <= 0 or g[q] / I < 1.6:
                continue
            m = int(round(g[q] / I)) - 1
            if m < 1 or m > 5:
                continue
            for u in range(1, m + 1):
                te = tt[q] + u * g[q] / (m + 1)
                tol = max(0.12 * g[q] / (m + 1), 1e-4)
                j0, j1 = np.searchsorted(t, te - tol), np.searchsorted(t, te + tol)
                if j1 == j0:
                    rows.append(dict(train=k, t=round(float(te), 6), interval_ms=round(I * 1e3, 2)))
    return pd.DataFrame(rows)


def main():
    cfg = load_params(parser(__doc__).parse_args().params)
    os.makedirs(cfg["review_dir"], exist_ok=True)
    R = lambda name: os.path.join(cfg["review_dir"], name)
    df = load_features(cfg)
    cols = columns(cfg)
    t = df.peak_time_s.values.astype(float)
    L = df.pp_db.values.astype(float)
    train, tag = final_labels(os.path.join(cfg["inputs"]["out_dir"], "impulses_relabeled__audacity.txt"))
    lab = read_labels(cfg)
    order = np.argsort(t, kind="stable")
    members = {}
    for i in order[train[order] > 0]:
        members.setdefault(int(train[i]), []).append(i)
    members = {k: np.array(v) for k, v in members.items()}
    trp = work(cfg, "trains_debug.csv")
    tr = pd.read_csv(trp) if os.path.isfile(trp) else pd.DataFrame(
        [dict(train=k, n=len(v), t0=t[v[0]], t1=t[v[-1]], why="", ici_med=np.median(np.diff(t[v])) * 1e3)
         for k, v in sorted(members.items())])
    rejp = work(cfg, "rejected_chains.csv")
    rej = pd.read_csv(rejp) if os.path.isfile(rejp) else None
    summ = {}

    RV = cfg["review"]
    ccp = dict(min_lag_ms=RV["copy_lag_ms"][0], max_lag_ms=RV["copy_lag_ms"][1], max_level_drop_db=RV["copy_max_level_drop_db"],
               max_lag_iqr_ms=RV["copy_max_lag_iqr_ms"], min_share=RV["copy_min_share"], min_clicks=RV["copy_min_clicks"])
    allc = close_copies(t, L, train, tag, members, ccp)
    gain = float(RV["copy_max_level_gain_db"])
    louder = allc[allc.level_diff_db > gain] if len(allc) else allc
    cc = allc[allc.level_diff_db <= gain] if len(allc) else allc
    cc.to_csv(R("01_close_copies.csv"), index=False)
    lagtxt = lambda r: (f"{'after' if r.side == 'after' else 'before'} it by {r.lag_min_ms:.2f}"
                        + (f"-{r.lag_max_ms:.2f}" if r.lag_max_ms > r.lag_min_ms else "") + " ms")
    write_audacity(R("01_close_copies__audacity.txt"),
                   [(r.t0, r.t1, f"copy of train_{r.train:03d}: {r.n_copy} clicks {lagtxt(r)}, "
                                 f"{r.level_diff_db:+.1f} dB vs the train; echo or second animal?") for r in cc.itertuples()])
    summ["close_copies"] = dict(trains=len(cc), copy_clicks=int(cc.n_copy.sum()) if len(cc) else 0,
                                after=int((cc.side == "after").sum()) if len(cc) else 0,
                                before=int((cc.side == "before").sum()) if len(cc) else 0)
    louder.to_csv(R("06_louder_later_arrivals.csv"), index=False)
    write_audacity(R("06_louder_later_arrivals__audacity.txt"),
                   [(r.t0, r.t1, f"train_{r.train:03d} kept the first arrival; {r.n_copy} arrivals {lagtxt(r)} are "
                                 f"{r.level_diff_db:+.1f} dB louder") for r in louder.itertuples()])
    summ["louder_later_arrivals"] = dict(trains=len(louder), clicks=int(louder.n_copy.sum()) if len(louder) else 0)

    low = tr[tr.why.isin(["timing", "regular"])] if "why" in tr else tr.iloc[0:0]
    write_audacity(R("02_low_evidence_trains__audacity.txt"),
                   [(r.t0, r.t1, f"train_{int(r.train):03d} n={int(r.n)} accepted on {r.why} only "
                                 f"(interval {r.ici_med:.1f} ms)") for r in low.itertuples()])
    low.to_csv(R("02_low_evidence_trains.csv"), index=False)
    summ["low_evidence_trains"] = dict(trains=len(low), clicks=int(low.n.sum()) if len(low) else 0)

    ov = same_interval_overlaps(t, L, tr, members, df, cols)
    ov.to_csv(R("03_same_interval_overlaps.csv"), index=False)
    write_audacity(R("03_same_interval_overlaps__audacity.txt"),
                   [(r.t0, r.t1, f"train_{int(r.train_a):03d} + train_{int(r.train_b):03d}: same interval "
                                 f"({r.ici_a_ms} ms), lag {r.lag_ms} ms (IQR {r.lag_iqr_ms}): {r.kind}")
                    for r in ov.itertuples()])
    summ["same_interval_overlaps"] = dict(pairs=len(ov), overlap_s=round(float(ov.overlap_s.sum()), 1) if len(ov) else 0.0,
                                          locked=int((ov.kind.str.startswith("locked")).sum()) if len(ov) else 0)

    wp = weak_pieces(t, tr, members, rej)
    wp.to_csv(R("04_weak_pieces_near_trains.csv"), index=False)
    write_audacity(R("04_weak_pieces_near_trains__audacity.txt"),
                   [(r.t0, r.t1, f"rejected piece n={r.n} (interval {r.ici_ms} ms, {r.relation}) "
                                 f"{'inside' if r.inside_train_span else str(r.gap_ms) + ' ms from'} train_{r.near_train:03d}: "
                                 f"missed clicks of it?") for r in wp.itertuples()])
    summ["weak_pieces_near_trains"] = dict(pieces=len(wp), clicks=int(wp.n.sum()) if len(wp) else 0)

    mc = missing_clicks(t, members)
    mc.to_csv(R("05_missing_clicks.csv"), index=False)
    write_audacity(R("05_missing_clicks__audacity.txt"),
                   [(r.t, r.t, f"missing? train_{int(r.train):03d}") for r in mc.itertuples()])
    summ["missing_clicks"] = dict(positions=len(mc), trains=int(mc.train.nunique()) if len(mc) else 0)

    json.dump(summ, open(R("summary.json"), "w"), indent=1)
    lines = ["# Review lists (for a human listener)", "",
             "Import the audio in Audacity, then each `*__audacity.txt` file as a label track. Nothing here changed "
             "the labels; see the skill's references/review_guide.md for what to listen for.", "",
             "| List | Count | What to check |", "|---|---|---|",
             f"| 01_close_copies | {summ['close_copies']['trains']} copies ({summ['close_copies']['after']} behind their train, "
             f"{summ['close_copies']['before']} ahead of it), {summ['close_copies']['copy_clicks']} copy clicks | "
             "a second regular sequence 0.3-1.5 ms from a train, labelled echo: echo or second animal? |",
             f"| 02_low_evidence_trains | {summ['low_evidence_trains']['trains']} trains, {summ['low_evidence_trains']['clicks']} clicks | "
             "accepted on timing alone: real train, echo path or chance? |",
             f"| 03_same_interval_overlaps | {summ['same_interval_overlaps']['pairs']} pairs ({summ['same_interval_overlaps']['locked']} locked), "
             f"{summ['same_interval_overlaps']['overlap_s']} s | locked lag: echo copy; drifting lag: two animals |",
             f"| 04_weak_pieces_near_trains | {summ['weak_pieces_near_trains']['pieces']} pieces, {summ['weak_pieces_near_trains']['clicks']} clicks | "
             "rejected clicks next to a train at its interval: missed clicks of that train? |",
             f"| 05_missing_clicks | {summ['missing_clicks']['positions']} positions in {summ['missing_clicks']['trains']} trains | "
             "a click the detector did not catch (below its threshold)? |",
             f"| 06_louder_later_arrivals | {summ['louder_later_arrivals']['trains']} trains, {summ['louder_later_arrivals']['clicks']} arrivals | "
             "the method kept a weak first arrival; a later one is >6 dB louder (arrival rule, not a second animal) |", ""]
    open(R("summary.md"), "w").write("\n".join(lines))
    print("\n".join(lines))


if __name__ == "__main__":
    main()
