#!/usr/bin/env python3
"""REPORT section 5 tables (association listening set, spec 14.3) from assoc_score.py's outputs.

    python3 -I report_assoc.py

Reads from data/: assoc_scores.csv, assoc_scores_by_window.csv, assoc_user_clicks.csv, assoc_user_unsure.csv,
assoc_user_comments.csv, assoc_scores_unflagged.csv, assoc_paired_diffs.csv, assoc_judgement_summary.csv and the
same files in data/assoc_echo_reading/. Writes data/report_section5_tables.md (markdown, pasted into REPORT.md
section 5). The counts of ignored marks (points outside the windows, letter ranges, untagged points) are not stored by
assoc_score.py; they are recounted here with its own load_user() on the newest user file. Skips cleanly when the scores
do not exist yet. Every number in the tables is a column of those files or a sum over reviewed windows.
"""
import glob, os, sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from common import core, ordered_runs, out_dir, read_detection_times  # noqa: E402


def f3(v):
    return "" if pd.isna(v) else f"{v:.3f}"


def ci(row, c):
    lo, hi = row.get(f"{c}_lo", np.nan), row.get(f"{c}_hi", np.nan)
    s = f3(row[c])
    return s + (f" [{f3(lo)}, {f3(hi)}]" if pd.notna(lo) and pd.notna(hi) else "")


def table(header, rows):
    out = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    out += ["| " + " | ".join(str(x) for x in r) + " |" for r in rows]
    return "\n".join(out)


def wname(rank):
    return f"A{int(rank):02d}"


def read(d, name):
    p = os.path.join(d, f"{name}.csv")
    return pd.read_csv(p) if os.path.exists(p) else None


def is_true(s):
    return s.astype(str).str.lower() == "true"


def mark_counts():
    """load_user()'s info dict for the newest user file (None if it cannot be read, e.g. in a test folder)."""
    try:
        import assoc_score
        o = out_dir()
        found = glob.glob(os.path.join(o, "review", "user_assoc_*.json")) + \
            glob.glob(os.path.join(o, "review", "user", "user_assoc_*.json"))
        if not found:
            return None
        win = pd.read_csv(os.path.join(o, "data", "assoc_windows.csv")).sort_values("start").reset_index(drop=True)
        return assoc_score.load_user(max(found, key=os.path.getmtime), win, read_detection_times())[2]
    except Exception as e:  # the tables do not depend on these counts
        print("mark counts skipped:", e)
        return None


def echo_drop():
    """config core.assoc_echo_reading_drop as 'A08 a, A10 b, A14 b'."""
    items = [x.split(":") for x in filter(None, str(core().get("assoc_echo_reading_drop", "")).split(","))]
    return ", ".join(f"{wname(r)} {l.strip()}" for r, l in items)


def light_minus(ps, other):
    """light minus `other` on right_train_share from assoc_paired_diffs rows (stored as run_a minus run_b)."""
    s = ps[ps.metric == "right_train_share"]
    a = s[(s.run_a == "light") & (s.run_b == other)]
    if len(a):
        r = a.iloc[0]
        return r["diff"], r["lo"], r["hi"], r["p_a_better"]
    b = s[(s.run_a == other) & (s.run_b == "light")]
    if len(b):
        r = b.iloc[0]
        return -r["diff"], -r["hi"], -r["lo"], 1 - r["p_a_better"]
    return (np.nan,) * 4


def main():
    d = out_dir("data")
    de = os.path.join(d, "assoc_echo_reading")
    sc = read(d, "assoc_scores")
    if sc is None:
        print("no assoc_scores.csv: section 5 tables skipped")
        return
    bw, uc = read(d, "assoc_scores_by_window"), read(d, "assoc_user_clicks")
    uns, com = read(d, "assoc_user_unsure"), read(d, "assoc_user_comments")
    js = read(d, "assoc_judgement_summary")
    runs = ordered_runs(sc["run"])
    sc = sc.set_index("run").loc[runs]
    win = bw.drop_duplicates("rank").set_index("rank").sort_index()
    ov = bw.groupby("run")["n_overlap"].sum()
    info = mark_counts()
    parts = []

    # --- intro: what the user marked and what the scores leave out
    nwin = int(sc["windows"].max())
    det = is_true(uc["detected"]) if "detected" in uc else pd.Series(True, uc.index)
    nu, nund = len(uc), int((~det).sum())
    nl = int((uc["letter"] != "u").sum())
    ntr = uc[uc["letter"] != "u"].groupby("rank")["letter"].nunique().sum()
    und = uc[~det].groupby("rank").size().sort_values(ascending=False)
    s = (f"**Phase A** (blind marking): {nwin} of 20 windows reviewed. The user marked {nu} clicks inside the windows: "
         f"{nl} in a train ({ntr} trains, letters counted per window) and {nu - nl} marked `u` (train unknown). ")
    if nund:
        s += (f"{nund} of them have no detection within reach "
              f"({', '.join(f'{wname(r)} {n}' for r, n in und.items())}): clicks the detector missed. No run can "
              f"label these, so they are left out of every score; the scores use the other {nu - nund}. ")
    s += f"Of the scored clicks, {int(ov.max())} fall at overlap times (two or more of the user's trains active)."
    parts.append(s)
    notes = []
    if uns is not None and len(uns):
        lab = uns.assign(label=uns["label"].fillna("")).groupby(["rank", "label"], sort=True).size()
        txt = "; ".join(f"{wname(r)} ×{n}" + (f" \"{l}\"" if l else "") for (r, l), n in lab.items())
        notes.append(f"- {len(uns)} `u` ranges, where the user's marks are incomplete ({txt}). Run clicks inside that "
                     f"match no user mark do not count against click precision.")
    if com is not None and len(com):
        txt = "; ".join(f"{wname(r.rank)} \"{r.label}\"" for r in com.sort_values("rank").itertuples())
        notes.append(f"- {len(com)} `o` comments; their windows are **flagged** (scores also shown without them): "
                     f"{txt}.")
    if info:
        notes.append(f"- Ignored: points outside the windows {info.get('outside_windows', 0)}, "
                     f"letter ranges {info.get('letter_ranges_ignored', 0)} (letters belong on points), "
                     f"untagged points {info.get('untagged_points', 0)}.")
    if js is None or not len(js):
        notes.append("- **Phase B** (judging the runs under shuffled names) is not done yet: no `j` ranges.")
    if notes:
        parts.append("\n".join(notes))

    # --- headline with wrong train and missed
    parts.append("**Headline: where the user's train clicks end up** (share of the scored train clicks; 95 % interval "
                 "from a bootstrap over windows). Right + wrong train + missed = 1.\n\n" + table(
                     ["Run", "Right train", "Wrong train", "Missed", "Right train at overlap",
                      "Wrong train at overlap", "Missed at overlap"],
                     [[r, ci(sc.loc[r], "right_train_share"), f3(sc.loc[r, "wrong_train_share"]),
                       f3(sc.loc[r, "missed_share"]), ci(sc.loc[r], "right_train_share_overlap"),
                       f3(sc.loc[r, "wrong_train_share_overlap"]), f3(sc.loc[r, "missed_share_overlap"])]
                      for r in runs]))

    parts.append("**Association and click scores**\n\n" + table(
        ["Run", "Pair precision", "Pair recall", "Pair F1", "Pair F1 at overlap", "B-cubed F1", "ARI (median)",
         "Click recall", "Click precision", "Run clicks"],
        [[r, f3(sc.loc[r, "pair_precision"]), f3(sc.loc[r, "pair_recall"]), ci(sc.loc[r], "pair_f1"),
          f3(sc.loc[r, "pair_f1_overlap"]), f3(sc.loc[r, "bcubed_f1"]), f3(sc.loc[r, "ari_median"]),
          ci(sc.loc[r], "click_recall"), f3(sc.loc[r, "click_precision"]), int(sc.loc[r, "run_clicks"])]
         for r in runs]))

    # --- sensitivity: three readings of the same marks
    pdiff = read(d, "assoc_paired_diffs")
    sets = [("As marked", sc.reset_index(), pdiff, "all"),
            ("Without flagged windows", read(d, "assoc_scores_unflagged"), pdiff, "unflagged"),
            ("Echo reading", read(de, "assoc_scores"), read(de, "assoc_paired_diffs"), "all")]
    sets = [(n, s_.set_index("run"), p_, k) for n, s_, p_, k in sets if s_ is not None]
    if len(sets) > 1:
        rows = []
        for name, s_, _, _ in sets:
            for i, r in enumerate([r for r in runs if r in s_.index]):
                rows.append([f"{name} ({int(s_['windows'].max())} windows)" if i == 0 else "", r,
                             ci(s_.loc[r], "right_train_share"), ci(s_.loc[r], "right_train_share_overlap"),
                             ci(s_.loc[r], "pair_f1")])
        es, drop, enote = dict((n, s_) for n, s_, _, _ in sets).get("Echo reading"), echo_drop(), ""
        if es is not None and drop:
            enote = (f" Echo reading: the user's later-arrival trains {drop} (same interval as an earlier train, "
                     f"under 1 ms behind it) are left out as echoes ({nu - int(es['user_clicks_all'].max())} clicks).")
        parts.append("**Sensitivity: the same scores for three readings of the marks.**" + enote + "\n\n" + table(
            ["Set", "Run", "Right train", "Right train at overlap", "Pair F1"], rows))

    # --- paired differences: light minus each other run
    psets = [(n, p_[p_.set == k]) for n, _, p_, k in sets if p_ is not None and (p_.set == k).any()]
    if "light" in runs and psets:
        rows = []
        for o in [r for r in runs if r != "light"]:
            row = [o]
            for _, p_ in psets:
                df, lo, hi, pb = light_minus(p_, o)
                row += [f"{df:+.3f} [{lo:+.3f}, {hi:+.3f}]" if np.isfinite(df) else "", f3(pb)]
            rows.append(row)
        hdr = ["light minus"] + [x for n, _ in psets for x in (n, "P(light higher)")]
        parts.append("**Paired differences: light minus each other run, share of train clicks in the right train** "
                     "(both runs on the same resampled windows, 1,000 resamples, 95 % interval; P = share of "
                     "resamples where light is higher, ties counted for light where the pair is stored the other way "
                     "round).\n\n" + table(hdr, rows))

    # --- per window
    b = bw.copy()
    b["share"] = b["correct"] / b["n_user_lettered"].where(b["n_user_lettered"] > 0)
    M = b.pivot(index="rank", columns="run", values="share").reindex(columns=runs)
    flag = is_true(win["flagged"]) if "flagged" in win else pd.Series(False, win.index)
    nall = win["n_user_all"] if "n_user_all" in win else win["n_user"]
    nund_w = win["n_user_undetected"] if "n_user_undetected" in win else pd.Series(0, win.index)
    rows = [[wname(r) + (" (o)" if flag.get(r, False) else ""), win.loc[r, "category"], int(nall.loc[r]),
             int(nund_w.loc[r]), int(win.loc[r, "n_user_lettered"])] + [f3(M.loc[r, c]) for c in runs]
            for r in M.index]
    parts.append("**Per window: share of the user's scored train clicks in the right train** ((o) = flagged by a "
                 "comment)\n\n" + table(["Window", "Category", "User clicks", "Undetected", "Scored train clicks"]
                                        + runs, rows))

    if js is not None and len(js):
        js = js.set_index("run").reindex([r for r in runs if r != "consensus"]).fillna(0)
        cols = ["windows_judged", "best", "merge", "split", "swap", "miss", "extra", "arrival"]
        parts.append("**Phase B: the user's judgement under shuffled names, with the key applied**\n\n" + table(
            ["Run", "Windows judged", "Best", "merge", "split", "swap", "miss", "extra", "arrival"],
            [[r] + [int(js.loc[r, c]) for c in cols] for r in js.index]))

    text = "\n\n".join(parts) + "\n"
    out = os.path.join(d, "report_section5_tables.md")
    with open(out, "w") as f:
        f.write(text)
    print(text)
    print(f"-> {out}")


if __name__ == "__main__":
    main()
