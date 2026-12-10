#!/usr/bin/env python3
"""Score the five runs and the consensus against the user's click-to-train marks (spec section 14.3).

usage: python3 -I assoc_score.py [--user review/user/user_assoc_<date>.json] [--config config.json] [--out DIR]

The user's JSON export from the annotator (audio_annotatorv2.html) holds:
  points tagged with one letter (a, b, c, ...; not j, o or u) = clicks of one train; letters are per window
  points tagged u                                           = a click whose train the user cannot tell
  ranges tagged u                                           = the user's marks are incomplete here (e.g. a loud click
                                                              hides the other train): run clicks inside that match no
                                                              user point do not count against click precision
  ranges or points tagged o                                 = the user's comments (assoc_user_comments.csv); a window
                                                              with a comment is 'flagged' (scores also without them)
  ranges tagged j                                           = phase-B judgement, e.g. "best R3 R5; R1 merge; R2 split"
Imported rows (tags W, det, 'A R1', ...) and untagged points are ignored. A window counts as reviewed if it holds any
letter or u point. The user's points are not sample-precise: each is matched one-to-one to the detections with the
same tolerance as the runs; a point with no detection in reach is a click the detector missed. No run can label such a
click, so these are reported per window (n_user_undetected) and left out of every score.

Per run and window: tolerant one-to-one matching of the run's train clicks to the user's points (compare_core.match,
tau = min(T_MAX, alpha * min local interval)); click recall and precision; on matched clicks with a letter: pairwise
co-membership precision/recall/F1, B-cubed and ARI; the headline share of the user's train clicks assigned to the
right train (user trains and run trains paired one-to-one by shared clicks, largest first; missed clicks are wrong);
the same restricted to overlap times (two or more user trains active); the rest of the user's train clicks split into
missed (no run click) and wrong train. Totals are summed over reviewed windows, with
95 % intervals from a bootstrap over windows. Writes assoc_user_clicks.csv (with `detected`), assoc_user_unsure.csv,
assoc_user_comments.csv, assoc_scores_by_window.csv, assoc_scores.csv, assoc_scores_unflagged.csv (windows without an
o comment), assoc_paired_diffs.csv (run minus run, paired bootstrap over windows), assoc_judgements.csv and
assoc_judgement_summary.csv. --echo-reading writes the same files to data/assoc_echo_reading/ with the later-arrival
trains of config core.assoc_echo_reading_drop left out.
"""
import argparse, glob, json, os, re, sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import compare_core as cc  # noqa: E402

ERROR_WORDS = ("merge", "split", "swap", "miss", "extra", "arrival")


class Pts:
    """The attributes compare_core.match needs."""

    def __init__(self, t, idx, ell):
        self.t, self.idx, self.ell = np.asarray(t, float), np.asarray(idx, int), np.asarray(ell, float)


def nearest_detection(t, t_all):
    j = np.clip(np.searchsorted(t_all, t), 1, len(t_all) - 1)
    left_closer = np.abs(t - t_all[j - 1]) <= np.abs(t_all[j] - t)
    k = np.where(left_closer, j - 1, j)
    return k, (t - t_all[k]) * 1e3


def window_of(t, win):
    k = np.searchsorted(win.start.values, t, "right") - 1
    ok = (k >= 0) & (t < win.end.values[np.maximum(k, 0)])
    return np.where(ok, win["rank"].values[np.maximum(k, 0)], -1)


def load_user(path, win, t_all):
    doc = json.load(open(path))
    ms = pd.DataFrame([dict(type=m.get("type"), start=float(m["start"]), end=float(m.get("end", m["start"])),
                            tag=str(m.get("tag") or "").strip(), label=str(m.get("label") or ""))
                       for m in doc["markers"]])
    one = (ms.tag.str.len() == 1) & (ms.tag != "W")          # W = the imported window ranges
    ms["letter"] = np.where(one, ms.tag.str.lower(), "")
    ms["rank"] = window_of(((ms.start + ms.end) / 2).values, win)
    train = ms.letter.str.match(r"^[a-z]$") & ~ms.letter.isin(["j", "o"])
    pts = ms[train & (ms.type == "point")].copy()
    unsure = ms[(ms.letter == "u") & (ms.type != "point")][["rank", "start", "end", "label"]].reset_index(drop=True)
    stray = ms[train & (ms.type != "point") & (ms.letter != "u")]
    comments = ms[ms.letter == "o"][["rank", "start", "end", "label"]].sort_values("start").reset_index(drop=True)
    pts["rank"] = window_of(pts.start.values, win)
    outside = int((pts["rank"] < 0).sum())
    pts = pts[pts["rank"] >= 0].sort_values(["rank", "start"]).reset_index(drop=True)
    pts["idx"], pts["dist_ms"] = nearest_detection(pts.start.values, t_all)
    judg = ms[(ms.letter == "j") & (ms.type == "time_range")].copy()
    info = dict(points=len(pts), outside_windows=outside, letter_ranges_ignored=len(stray), unsure_ranges=len(unsure),
                comments=len(comments), untagged_points=int(((ms.tag == "") & (ms.type == "point")).sum()),
                judgements=len(judg))
    return (pts.rename(columns={"start": "t"})[["rank", "t", "letter", "idx", "dist_ms"]], judg, info, unsure,
            comments)


def mark_detected(pts, t_all, tmax, alpha):
    """Match the user's points of each window one-to-one to the detections (detection tolerance set by the user's
    own click interval only). Adds `detected` and `det_idx` (0-based, -1 if none)."""
    pts = pts.copy()
    pts["detected"], pts["det_idx"] = False, -1
    for rk, U in pts.groupby("rank"):
        ut, ul = U.t.values, U.letter.values
        a, b = np.searchsorted(t_all, ut.min() - tmax), np.searchsorted(t_all, ut.max() + tmax, "right")
        det = Pts(t_all[a:b], np.arange(a, b), np.full(b - a, np.inf))
        mi, mj = cc.match(Pts(ut, U.idx.values, user_ell(ut, ul)), det, tmax, alpha)
        rows = U.index.values[np.asarray(mi, int)]
        pts.loc[rows, "detected"] = True
        pts.loc[rows, "det_idx"] = det.idx[np.asarray(mj, int)]
    return pts


def user_ell(t, letters):
    """Local interval of each user point: within its train; u points and single-click trains: nearest other point."""
    codes = pd.factorize(np.where(letters == "u", ["u%d" % i for i in range(len(letters))], letters))[0]
    ell = cc.local_interval(t, codes)
    if len(t) > 1:
        o = np.argsort(t)
        g = np.diff(t[o])
        near = np.empty(len(t))
        near[o] = np.minimum(np.r_[np.inf, g], np.r_[g, np.inf])
        ell = np.where(np.isfinite(ell), ell, near)
    return ell


def ari(a, b):
    ct = pd.crosstab(a, b).values
    comb = lambda x: x * (x - 1) / 2
    n = ct.sum()
    if n < 2:
        return np.nan
    s_ij, s_a, s_b = comb(ct).sum(), comb(ct.sum(1)).sum(), comb(ct.sum(0)).sum()
    exp = s_a * s_b / comb(n)
    mx = (s_a + s_b) / 2
    return float((s_ij - exp) / (mx - exp)) if mx != exp else np.nan


def pair_counts(u, r):
    """Co-membership pair counts over clicks with user train u and run train r."""
    ct = pd.crosstab(u, r).values
    comb = lambda x: x * (x - 1) // 2
    tp = int(comb(ct).sum())
    return tp, int(comb(ct.sum(0)).sum()) - tp, int(comb(ct.sum(1)).sum()) - tp     # tp, fp, fn


def paired_correct(u, r):
    """User trains and run trains paired one-to-one by shared clicks, largest first; returns a bool per click."""
    ct = pd.crosstab(u, r)
    pairs, used_u, used_r = {}, set(), set()
    for (uu, rr), n in ct.stack().sort_values(ascending=False, kind="stable").items():
        if n > 0 and uu not in used_u and rr not in used_r:
            pairs[uu] = rr
            used_u.add(uu)
            used_r.add(rr)
    return np.array([pairs.get(uu) == rr for uu, rr in zip(u, r)])


def overlap_mask(t, letters):
    """True where two or more user trains (letters, first to last click) are active."""
    spans = [(t[letters == L].min(), t[letters == L].max()) for L in np.unique(letters)]
    act = np.array([sum(a <= x <= b for a, b in spans) for x in t])
    return act >= 2


def score_window(w, U, R, tmax, alpha, margin, unsure=()):
    """U: the user's detected points of window w (DataFrame); R: a compare_core.Run; unsure: (start, end) ranges
    where the user's marks are incomplete (unmatched run clicks there are left out of click precision)."""
    s, e = w.start, w.end
    ut, ul = U.t.values, U.letter.values
    ra, rb = np.searchsorted(R.t, s - margin), np.searchsorted(R.t, e + margin)
    rt, rtr, ridx, rell = R.t[ra:rb], R.tr[ra:rb], R.idx[ra:rb], R.ell[ra:rb]
    inside = (rt >= s) & (rt < e)
    mi, mj = cc.match(Pts(ut, U.idx.values, user_ell(ut, ul)), Pts(rt, ridx, rell), tmax, alpha)
    in_unsure = np.zeros(len(rt), bool)
    for a, b in unsure:
        in_unsure |= (rt >= a) & (rt <= b)
    run_matched = np.zeros(len(rt), bool)
    run_matched[np.asarray(mj, int)] = True
    counted = inside & (run_matched | ~in_unsure)
    lettered = ul != "u"
    n_l = int(lettered.sum())
    row = dict(n_user=len(ut), n_user_lettered=n_l, n_run=int(counted.sum()), n_run_unsure=int((inside & ~counted).sum()),
               matched=len(mi), click_recall=len(mi) / len(ut) if len(ut) else np.nan,
               click_precision=int(counted[mj].sum()) / counted.sum() if counted.sum() else np.nan)
    keep = lettered[mi]
    u, r = ul[mi][keep], rtr[mj][keep]
    tp, fp, fn = pair_counts(u, r) if len(u) else (0, 0, 0)
    row.update(pair_tp=tp, pair_fp=fp, pair_fn=fn)
    # B-cubed over matched lettered clicks
    if len(u):
        df = pd.DataFrame({"u": u, "r": r})
        nur = df.groupby(["u", "r"]).u.transform("size").values
        nu = df.groupby("u").u.transform("size").values
        nr = df.groupby("r").r.transform("size").values
        row.update(b3_p_sum=float((nur / nr).sum()), b3_r_sum=float((nur / nu).sum()), b3_n=len(u), ari=ari(u, r))
    else:
        row.update(b3_p_sum=0.0, b3_r_sum=0.0, b3_n=0, ari=np.nan)
    # headline: user train clicks assigned to the right train (unmatched = wrong)
    correct = np.zeros(len(ut), bool)
    if len(u):
        ok = paired_correct(u, r)
        correct[np.asarray(mi)[keep][ok]] = True
    ov = overlap_mask(ut, ul) & lettered if n_l else np.zeros(len(ut), bool)
    matched_user = np.zeros(len(ut), bool)
    matched_user[np.asarray(mi, int)] = True
    row.update(correct=int(correct[lettered].sum()), n_overlap=int(ov.sum()), correct_overlap=int(correct[ov].sum()),
               matched_lettered=int((matched_user & lettered).sum()), matched_overlap=int((matched_user & ov).sum()))
    # pair counts restricted to overlap clicks
    ovm = ov[mi][keep]
    tpo, fpo, fno = pair_counts(u[ovm], r[ovm]) if ovm.sum() else (0, 0, 0)
    row.update(pair_tp_overlap=tpo, pair_fp_overlap=fpo, pair_fn_overlap=fno)
    return row


def totals(df):
    """Micro totals over the windows of one run (rows of assoc_scores_by_window)."""
    f = lambda p, r: 2 * p * r / (p + r) if p + r else np.nan
    s = df.sum(numeric_only=True)
    pp = s.pair_tp / (s.pair_tp + s.pair_fp) if s.pair_tp + s.pair_fp else np.nan
    pr = s.pair_tp / (s.pair_tp + s.pair_fn) if s.pair_tp + s.pair_fn else np.nan
    ppo = s.pair_tp_overlap / (s.pair_tp_overlap + s.pair_fp_overlap) if s.pair_tp_overlap + s.pair_fp_overlap else np.nan
    pro = s.pair_tp_overlap / (s.pair_tp_overlap + s.pair_fn_overlap) if s.pair_tp_overlap + s.pair_fn_overlap else np.nan
    b3p = s.b3_p_sum / s.b3_n if s.b3_n else np.nan
    b3r = s.b3_r_sum / s.b3_n if s.b3_n else np.nan
    return dict(windows=len(df), user_clicks_all=int(s.get("n_user_all", s.n_user)),
                user_clicks_undetected=int(s.get("n_user_undetected", 0)),
                user_clicks=int(s.n_user), user_train_clicks=int(s.n_user_lettered),
                run_clicks=int(s.n_run), click_recall=s.matched / s.n_user if s.n_user else np.nan,
                click_precision=np.nan if not s.n_run else df.eval("click_precision * n_run").sum() / s.n_run,
                right_train_share=s.correct / s.n_user_lettered if s.n_user_lettered else np.nan,
                right_train_share_overlap=s.correct_overlap / s.n_overlap if s.n_overlap else np.nan,
                wrong_train_share=(s.matched_lettered - s.correct) / s.n_user_lettered if s.n_user_lettered else np.nan,
                missed_share=1 - s.matched_lettered / s.n_user_lettered if s.n_user_lettered else np.nan,
                wrong_train_share_overlap=(s.matched_overlap - s.correct_overlap) / s.n_overlap if s.n_overlap else np.nan,
                missed_share_overlap=1 - s.matched_overlap / s.n_overlap if s.n_overlap else np.nan,
                pair_precision=pp, pair_recall=pr, pair_f1=f(pp, pr), pair_f1_overlap=f(ppo, pro),
                bcubed_precision=b3p, bcubed_recall=b3r, bcubed_f1=f(b3p, b3r), ari_median=df.ari.median())


def parse_judgements(judg, key):
    rows = []
    for j in judg.itertuples():
        for part in j.label.split(";"):
            part = part.strip()
            rs = re.findall(r"\bR(\d+)\b", part, flags=re.I)
            if not rs:
                continue
            best = part.lower().startswith("best")
            words = [w for w in ERROR_WORDS if re.search(r"\b" + w, part, flags=re.I)]
            for k in rs:
                hit = key[(key["rank"] == j.rank) & (key.R.str.upper() == "R" + k)]
                rows.append(dict(rank=j.rank, R="R" + k, run=hit.run.iloc[0] if len(hit) else "",
                                 best=best, errors=" ".join(words), label=j.label))
    return pd.DataFrame(rows, columns=["rank", "R", "run", "best", "errors", "label"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default=os.path.join(HERE, "config.json"))
    ap.add_argument("--user", help="user JSON export (default: newest review/user_assoc_*.json)")
    ap.add_argument("--out", help="output folder (default: <out_dir>/data)")
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--drop", default="", help="sensitivity: user trains to leave out as echoes, e.g. '8:a,10:b'")
    ap.add_argument("--echo-reading", action="store_true",
                    help="--drop from config core.assoc_echo_reading_drop; output to data/assoc_echo_reading/")
    args = ap.parse_args()
    cfg = json.load(open(args.config))["core"]
    out = cfg["out_dir"]
    if args.echo_reading:
        args.drop = args.drop or cfg["assoc_echo_reading_drop"]
        args.out = args.out or os.path.join(out, "data", "assoc_echo_reading")
    od = args.out or os.path.join(out, "data")
    os.makedirs(od, exist_ok=True)
    found = glob.glob(os.path.join(out, "review", "user_assoc_*.json")) + \
        glob.glob(os.path.join(out, "review", "user", "user_assoc_*.json"))
    user = args.user or (sorted(found, key=os.path.getmtime) or [None])[-1]
    if not user:
        sys.exit("no review/user_assoc_*.json or review/user/user_assoc_*.json yet")
    src_path = os.path.join(cfg["data_dir"], cfg["detections"])
    src = pd.read_csv(src_path, sep="\t", header=None, dtype=str)
    t_all = src[0].astype(float).values
    win = pd.read_csv(os.path.join(out, "data", "assoc_windows.csv")).sort_values("start").reset_index(drop=True)
    runs = {r: cc.Run(r, cc.read_col3(os.path.join(cfg["data_dir"], d, cc.LABEL_FILES[0]), len(t_all), src[0].values),
                      t_all) for r, d in cfg["runs"].items()}
    runs["consensus"] = cc.Run("consensus", cc.read_col3(os.path.join(out, "labels",
                               "consensus__impulses_relabeled__audacity.txt"), len(t_all), src[0].values), t_all)
    tmax, alpha = cfg["tmax_main_ms"] / 1e3, cfg["tau_alpha"]
    pts, judg, info, unsure, comments = load_user(user, win, t_all)
    pts = mark_detected(pts, t_all, tmax, alpha)
    info["undetected"] = int((~pts.detected).sum())
    for item in filter(None, args.drop.split(",")):
        rk, letter = item.split(":")
        gone = (pts["rank"] == int(rk)) & (pts.letter == letter.strip().lower())
        info.setdefault("dropped", {})[item] = int(gone.sum())
        pts = pts[~gone].reset_index(drop=True)
    print("user file:", user, info, flush=True)
    pts.assign(idx=pts.idx + 1, det_idx=np.where(pts.det_idx >= 0, pts.det_idx + 1, 0)).to_csv(
        os.path.join(od, "assoc_user_clicks.csv"), index=False)
    unsure.to_csv(os.path.join(od, "assoc_user_unsure.csv"), index=False)
    comments.to_csv(os.path.join(od, "assoc_user_comments.csv"), index=False)
    reviewed = sorted(pts["rank"].unique())
    rows = []
    for w in win[win["rank"].isin(reviewed)].sort_values("rank").itertuples():
        U = pts[(pts["rank"] == w.rank) & pts.detected]
        un = [(a, b) for a, b in unsure.loc[unsure["rank"] == w.rank, ["start", "end"]].itertuples(index=False)]
        n_all = int((pts["rank"] == w.rank).sum())
        for name, R in runs.items():
            rows.append(dict(rank=w.rank, category=w.category, run=name, flagged=bool((comments["rank"] == w.rank).any()),
                             n_user_all=n_all, n_user_undetected=n_all - len(U),
                             **score_window(w, U, R, tmax, alpha, tmax, un)))
    bw = pd.DataFrame(rows)
    bw.to_csv(os.path.join(od, "assoc_scores_by_window.csv"), index=False)

    def score_table(bw):
        rng = np.random.default_rng(0)
        res = []
        for name, g in bw.groupby("run", sort=False):
            row = dict(run=name, **totals(g))
            ranks = g["rank"].values
            boots = {k: [] for k in ("right_train_share", "pair_f1", "click_recall", "right_train_share_overlap")}
            for _ in range(args.boot if len(ranks) > 1 else 0):
                pick = rng.choice(ranks, len(ranks))
                tt = totals(pd.concat([g[g["rank"] == k] for k in pick]))
                for k in boots:
                    boots[k].append(tt[k])
            for k, v in boots.items():
                v = np.array([x for x in v if np.isfinite(x)])
                row[k + "_lo"], row[k + "_hi"] = ((np.percentile(v, 2.5), np.percentile(v, 97.5)) if len(v)
                                                  else (np.nan, np.nan))
            res.append(row)
        return pd.DataFrame(res)

    def paired_table(bw, subset):
        """Differences between runs (row run minus column run), bootstrap over windows, both runs on the same
        resampled windows; p_a_better / p_b_better = share of resamples where run_a / run_b is higher."""
        rng = np.random.default_rng(0)
        names = list(bw.run.unique())
        ranks = bw["rank"].unique()
        metrics = ("right_train_share", "right_train_share_overlap", "pair_f1")
        full = {r: totals(bw[bw.run == r]) for r in names}
        boots = []
        for _ in range(args.boot if len(ranks) > 1 else 0):
            g = pd.concat([bw[bw["rank"] == k] for k in rng.choice(ranks, len(ranks))])
            boots.append({r: totals(g[g.run == r]) for r in names})
        rows = []
        for m in metrics:
            for i, r1 in enumerate(names):
                for r2 in names[i + 1:]:
                    v = np.array([b[r1][m] - b[r2][m] for b in boots], float)
                    v = v[np.isfinite(v)]
                    rows.append(dict(set=subset, metric=m, run_a=r1, run_b=r2, diff=full[r1][m] - full[r2][m],
                                     lo=np.percentile(v, 2.5) if len(v) else np.nan,
                                     hi=np.percentile(v, 97.5) if len(v) else np.nan,
                                     p_a_better=(v > 0).mean() if len(v) else np.nan,
                                     p_b_better=(v < 0).mean() if len(v) else np.nan))
        return pd.DataFrame(rows)

    res = score_table(bw)
    res.to_csv(os.path.join(od, "assoc_scores.csv"), index=False)
    pairs = [paired_table(bw, "all")]
    if bw.flagged.any() and not bw.flagged.all():
        score_table(bw[~bw.flagged]).to_csv(os.path.join(od, "assoc_scores_unflagged.csv"), index=False)
        pairs.append(paired_table(bw[~bw.flagged], "unflagged"))
    pd.concat(pairs).to_csv(os.path.join(od, "assoc_paired_diffs.csv"), index=False)
    key_p = os.path.join(out, "data", "assoc_judge_key.csv")
    if len(judg) and os.path.isfile(key_p):
        jd = parse_judgements(judg, pd.read_csv(key_p))
        jd.to_csv(os.path.join(od, "assoc_judgements.csv"), index=False)
        summ = jd.groupby("run").agg(windows_judged=("rank", "nunique"), best=("best", "sum"))
        for wd in ERROR_WORDS:
            summ[wd] = jd.groupby("run").errors.apply(lambda s, wd=wd: int(s.str.contains(wd).sum()))
        summ.reset_index().to_csv(os.path.join(od, "assoc_judgement_summary.csv"), index=False)
    cols = ["run", "windows", "user_train_clicks", "right_train_share", "right_train_share_lo", "right_train_share_hi",
            "right_train_share_overlap", "pair_f1", "pair_f1_overlap", "bcubed_f1", "click_recall", "click_precision"]
    print(res[cols].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
