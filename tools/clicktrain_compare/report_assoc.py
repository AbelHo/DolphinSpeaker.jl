#!/usr/bin/env python3
"""REPORT section 5 tables (association listening set, spec 14.3) from assoc_score.py's outputs.

    python3 -I report_assoc.py

Reads data/assoc_scores.csv, assoc_scores_by_window.csv, assoc_user_clicks.csv and assoc_judgement_summary.csv and
writes data/report_section5_tables.md (markdown, pasted into REPORT.md section 5). Skips cleanly when the scores do not
exist yet. Every number in the tables is a column of those files or a sum over reviewed windows.
"""
import os, sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import ordered_runs, out_dir  # noqa: E402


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


def main():
    d = out_dir("data")
    p = {k: os.path.join(d, f"{k}.csv") for k in ("assoc_scores", "assoc_scores_by_window", "assoc_user_clicks",
                                                  "assoc_judgement_summary")}
    if not os.path.exists(p["assoc_scores"]):
        print("no assoc_scores.csv: section 5 tables skipped")
        return
    sc = pd.read_csv(p["assoc_scores"])
    bw = pd.read_csv(p["assoc_scores_by_window"])
    uc = pd.read_csv(p["assoc_user_clicks"])
    runs = ordered_runs(sc["run"])
    sc = sc.set_index("run").loc[runs]
    ov = bw.groupby("run")["n_overlap"].sum()
    parts = []

    nwin = int(sc["windows"].max())
    nu, nl = len(uc), int((uc["letter"] != "u").sum())
    ntr = uc[uc["letter"] != "u"].groupby("rank")["letter"].nunique().sum()
    parts.append(f"Reviewed windows: {nwin}. Your marks: {nu} clicks, {nl} of them in a train ({ntr} trains, letters "
                 f"counted per window), {nu - nl} marked u (train unknown). Clicks at overlap times (two or more of "
                 f"your trains active): {int(ov.max())}.")

    parts.append("**Headline: share of your train clicks put in the right train** (95 % interval, bootstrap over "
                 "windows)\n\n" + table(
                     ["Run", "All your train clicks", "At overlap times"],
                     [[r, ci(sc.loc[r], "right_train_share"), ci(sc.loc[r], "right_train_share_overlap")]
                      for r in runs]))

    parts.append("**Association and click scores**\n\n" + table(
        ["Run", "Pair precision", "Pair recall", "Pair F1", "Pair F1 at overlap", "B-cubed F1", "ARI (median)",
         "Click recall", "Click precision", "Run clicks"],
        [[r, f3(sc.loc[r, "pair_precision"]), f3(sc.loc[r, "pair_recall"]), ci(sc.loc[r], "pair_f1"),
          f3(sc.loc[r, "pair_f1_overlap"]), f3(sc.loc[r, "bcubed_f1"]), f3(sc.loc[r, "ari_median"]),
          ci(sc.loc[r], "click_recall"), f3(sc.loc[r, "click_precision"]), int(sc.loc[r, "run_clicks"])]
         for r in runs]))

    b = bw.copy()
    b["share"] = b["correct"] / b["n_user_lettered"].where(b["n_user_lettered"] > 0)
    M = b.pivot(index="rank", columns="run", values="share").reindex(columns=runs)
    meta = b.drop_duplicates("rank").set_index("rank")
    rows = [[f"A{r:02d}", meta.loc[r, "category"], int(meta.loc[r, "n_user_lettered"])] + [f3(M.loc[r, c]) for c in runs]
            for r in M.index]
    parts.append("**Per window: share of your train clicks in the right train**\n\n" +
                 table(["Window", "Category", "Your train clicks"] + runs, rows))

    if os.path.exists(p["assoc_judgement_summary"]):
        js = pd.read_csv(p["assoc_judgement_summary"]).set_index("run")
        js = js.reindex([r for r in runs if r != "consensus"]).fillna(0)
        cols = ["windows_judged", "best", "merge", "split", "swap", "miss", "extra", "arrival"]
        parts.append("**Phase B: your judgement under shuffled names, with the key applied**\n\n" + table(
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
