#!/usr/bin/env python3
"""Build small FAKE tables in the spec section-9 formats, for testing lead2's figure and report code before
compare_core.py has written the real ones. Never point this at the data folder.

    CLICKTRAIN_COMPARE_OUT=/some/test/folder python3 -I tests/make_fake_tables.py [--t0 300 --t1 420]

idx is 1-based, as in compare_core.py. Train clicks are the runs' real train clicks in [t0, t1]; everything derived from them (matches, links, events,
consensus, windows, Eszter evaluation) is a crude stand-in with the right columns, not the spec's method.
"""
import argparse, os, sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from common import (INTERVAL_CLASSES, data_path, out_dir, paths, read_detection_times,  # noqa: E402
                    read_label_column)


def interval_class(ms):
    edges = [2, 5, 20, 100]
    return INTERVAL_CLASSES[int(np.searchsorted(edges, ms, side="right"))]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--t0", type=float, default=300.0)
    ap.add_argument("--t1", type=float, default=420.0)
    a = ap.parse_args()
    if not os.environ.get("CLICKTRAIN_COMPARE_OUT"):
        sys.exit("set CLICKTRAIN_COMPARE_OUT to a test folder; this script never writes into the data folder")
    rng = np.random.default_rng(0)
    cfg = paths()
    t = read_detection_times()
    feat = pd.read_csv(data_path(cfg["features"]), usecols=["idx", "pp_db", "bout_id"])
    pp = feat["pp_db"].to_numpy()
    bout = feat["bout_id"].to_numpy()
    win = np.flatnonzero((t >= a.t0) & (t < a.t1))
    d = out_dir("data")

    # train_clicks.csv: run, idx, t, train, ell_ms, pp_db, bout_id
    rows = []
    for run, folder in cfg["runs"].items():
        lab = read_label_column(data_path(os.path.join(folder, "impulses_relabeled__audacity.txt")))
        sub = pd.DataFrame({"idx": win + 1, "t": t[win], "train": [lab[i].split()[0] for i in win]})  # 1-based
        sub = sub[sub["train"].str.startswith("train_")].sort_values(["train", "t"])
        gp = sub.groupby("train")["t"].diff()
        gn = -sub.groupby("train")["t"].diff(-1)
        sub["ell_ms"] = np.fmin(gp, gn) * 1e3
        sub["run"] = run
        sub["pp_db"] = pp[sub["idx"] - 1]
        sub["bout_id"] = bout[sub["idx"] - 1]
        rows.append(sub.sort_values("t"))
    tc = pd.concat(rows)[["run", "idx", "t", "train", "ell_ms", "pp_db", "bout_id"]]
    tc.to_csv(os.path.join(d, "train_clicks.csv"), index=False)
    runs = list(cfg["runs"])
    by = {r: tc[tc["run"] == r] for r in runs}

    # matches_tmax6.csv and pairwise_click.csv (crude: same idx, plus nearest other click within tmax)
    pc, link, tm = [], [], []
    for tmax in (1, 3, 6):
        mrows = []
        for i, x in enumerate(runs):
            for y in runs[i + 1:]:
                X, Y = by[x], by[y]
                same = np.intersect1d(X["idx"], Y["idx"])
                ty = np.sort(Y["t"].to_numpy())
                rest = X[~X["idx"].isin(same)]
                j = np.clip(np.searchsorted(ty, rest["t"]), 1, len(ty) - 1)
                near = np.where(np.abs(ty[j] - rest["t"]) < np.abs(ty[j - 1] - rest["t"]), ty[j], ty[j - 1])
                dt = (near - rest["t"].to_numpy()) * 1e3
                ok = np.abs(dt) <= tmax
                yidx = Y.set_index("t")["idx"]
                m = pd.concat([
                    pd.DataFrame({"run_x": x, "run_y": y, "idx_x": same, "idx_y": same, "dt_ms": 0.0,
                                  "same_detection": True}),
                    pd.DataFrame({"run_x": x, "run_y": y, "idx_x": rest["idx"].to_numpy()[ok],
                                  "idx_y": yidx.reindex(near[ok]).to_numpy(), "dt_ms": dt[ok],
                                  "same_detection": False})])
                m = m.drop_duplicates("idx_y")
                mrows.append(m)
                n = len(m)
                P, R = n / len(X), n / len(Y)
                pc.append(dict(run_x=x, run_y=y, tmax_ms=tmax, n_x=len(X), n_y=len(Y), matched=n, P=P, R=R,
                               F1=2 * P * R / (P + R), same_detection_share=m["same_detection"].mean(),
                               kappa_strict=rng.uniform(0.4, 0.8)))
        if tmax == 6:
            pd.concat(mrows).to_csv(os.path.join(d, "matches_tmax6.csv"), index=False)
    pd.DataFrame(pc).to_csv(os.path.join(d, "pairwise_click.csv"), index=False)

    for x in runs:
        nx_tr = by[x].groupby("train").size()
        for y in runs:
            if x == y:
                continue
            links = int((nx_tr - 1).clip(lower=0).sum())
            sup = int(links * rng.uniform(0.6, 0.95))
            spl = int((links - sup) * rng.uniform(0.2, 0.6))
            link.append(dict(run_x=x, run_y=y, links_x=links, supported=sup, split=spl,
                             undecided=links - sup - spl, agreement=sup / max(sup + spl, 1)))
            ytr = by[y]["train"].unique()
            for tr, n in nx_tr.items():
                sh = int(n * rng.uniform(0, 1))
                tm.append(dict(run_x=x, train_x=tr, n_x=n, run_y=y, best_train_y=rng.choice(ytr), shared=sh,
                               jaccard=sh / n, n_split=int(rng.choice([0, 1, 1, 1, 2, 3]))))
    pd.DataFrame(link).to_csv(os.path.join(d, "pairwise_link.csv"), index=False)
    pd.DataFrame(tm).to_csv(os.path.join(d, "train_matches.csv"), index=False)

    # events.csv / event_members.csv (crude: one event per distinct idx; consensus train = run A's train)
    mem = tc[["run", "idx"]].copy()
    ev_idx = np.sort(mem["idx"].unique())
    eid = {k: f"e{n:06d}" for n, k in enumerate(ev_idx)}
    mem["event_id"] = mem["idx"].map(eid)
    g = mem.groupby("event_id")
    ell = tc.groupby("idx")["ell_ms"].median()
    a_train = by["A"].set_index("idx")["train"]
    ev = pd.DataFrame({"event_id": [eid[k] for k in ev_idx], "t_median": t[ev_idx - 1], "rep_idx": ev_idx,
                       "votes": g["run"].nunique().reindex([eid[k] for k in ev_idx]).to_numpy(),
                       "runs": g["run"].agg(lambda s: ";".join(sorted(s))).reindex([eid[k] for k in ev_idx]).to_numpy(),
                       "interval_ms": ell.reindex(ev_idx).to_numpy()})
    ev["interval_class"] = [interval_class(v) if np.isfinite(v) else "" for v in ev["interval_ms"]]
    ev["pp_db"] = pp[ev_idx - 1]
    ev["bout_id"] = bout[ev_idx - 1]
    ct = a_train.reindex(ev_idx).to_numpy()
    ev["consensus_train"] = np.where((ev["votes"] >= 3) & pd.notna(ct), pd.Series(ct).str.replace("train_", "T"), "")
    ev.to_csv(os.path.join(d, "events.csv"), index=False)
    mem[["event_id", "run", "idx"]].to_csv(os.path.join(d, "event_members.csv"), index=False)

    # windows_ranked.csv
    cats = ["burst_vs_echo", "weak_train", "split_merge", "two_animals", "control"]
    starts = np.sort(rng.choice(np.arange(a.t0, a.t1 - 3, 3.0), 8, replace=False))
    pd.DataFrame({"rank": range(1, 9), "start": starts, "end": starts + 2.5,
                  "bout_id": bout[np.searchsorted(t, starts)], "category": [cats[k % 5] for k in range(8)],
                  "D": rng.uniform(5, 50, 8).round(1), "disputed_events": rng.integers(1, 30, 8),
                  "disputed_links": rng.integers(0, 10, 8), "runs_disagreeing": "A,E|C,D,light",
                  "question": "fake question"}).to_csv(os.path.join(d, "windows_ranked.csv"), index=False)
    print(f"fake tables for {a.t0}-{a.t1} s -> {d}: {len(tc)} train clicks, {len(ev)} events")


if __name__ == "__main__":
    main()
