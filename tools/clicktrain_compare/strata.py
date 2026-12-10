#!/usr/bin/env python3
"""Stratified tables with bootstrap intervals over bouts (spec 4.6). Reads lead1's data/events.csv, train_clicks.csv
and matches_tmax<T>.csv; writes

  data/stratified_vs_consensus.csv  run, stratifier, stratum, n_consensus, n_run, recall, recall_lo, recall_hi,
                                    precision, precision_lo, precision_hi
      recall    = consensus events in the stratum that the run includes / consensus events in the stratum
      precision = the run's events in the stratum that are consensus events / the run's events in the stratum
      stratifier: overall, level (pp_db of the representative detection), interval_class, bout (no interval)
  data/pairwise_click_ci.csv        run_x, run_y, tmax_ms, F1, F1_lo, F1_hi, P, P_lo, P_hi, R, R_lo, R_hi

    python3 -I strata.py

95 % intervals: percentile bootstrap over bouts, 1,000 resamples, seed 0 (config "strata"); the same resampled bout
sets are used for every row, so intervals are comparable across runs.
"""
import os, sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import INTERVAL_CLASSES, LEVEL_BINS, core, level_bin, load_config, ordered_runs, out_dir  # noqa: E402

DEFAULTS = {"consensus_min_votes": 3, "n_boot": 1000, "seed": 0, "tmax_ms": 6}


def settings():
    s = dict(DEFAULTS)
    c = core()
    s.update({k: c[k2] for k, k2 in (("consensus_min_votes", "consensus_min_votes"), ("tmax_ms", "tmax_main_ms"))
              if k2 in c})
    s.update(load_config().get("strata", {}))
    return s


def boot_weights(bouts, n_boot, seed):
    """(n_boot x n_bouts) multiplicity of each bout in each resample."""
    rng = np.random.default_rng(seed)
    k = len(bouts)
    draws = rng.integers(0, k, size=(n_boot, k))
    return np.stack([np.bincount(d, minlength=k) for d in draws])


def ratio_ci(num, den, W):
    """num, den: per-bout counts (aligned with W's columns). Returns (point, lo, hi)."""
    num, den = np.asarray(num, float), np.asarray(den, float)
    point = num.sum() / den.sum() if den.sum() else np.nan
    bn, bd = W @ num, W @ den
    with np.errstate(invalid="ignore", divide="ignore"):
        b = bn / bd
    b = b[np.isfinite(b)]
    if not len(b):
        return point, np.nan, np.nan
    return point, *np.percentile(b, [2.5, 97.5])


def f1_ci(m, nx, ny, W):
    """Bootstrap F1 from per-bout matched, |X|, |Y| counts."""
    def f1(a, b, c):
        with np.errstate(invalid="ignore", divide="ignore"):
            return 2 * a / (b + c)
    point = f1(m.sum(), nx.sum(), ny.sum())
    b = f1(W @ m, W @ nx, W @ ny)
    b = b[np.isfinite(b)]
    return point, *np.percentile(b, [2.5, 97.5])


def stratified_vs_consensus(ev, mem, W, bouts, min_votes):
    ev = ev.copy()
    ev["level"] = ev["level_class"] if "level_class" in ev else ev["pp_db"].map(level_bin)
    ev["is_cons"] = ev["votes"] >= min_votes
    runs = ordered_runs(r for r in mem["run"].unique() if r != "consensus")
    m = mem[mem["run"].isin(runs)].drop_duplicates(["event_id", "run"]).merge(
        ev[["event_id", "is_cons", "level", "interval_class", "bout_id"]], on="event_id")
    bpos = {b: i for i, b in enumerate(bouts)}
    strata = [("overall", None, ["all"]), ("level", "level", [n for _, _, n in LEVEL_BINS]),
              ("interval_class", "interval_class", INTERVAL_CLASSES)]
    rows = []

    def per_bout(df):
        v = np.zeros(len(bouts))
        c = df.groupby("bout_id").size()
        v[[bpos[b] for b in c.index]] = c.to_numpy()
        return v

    for run in runs:
        mr = m[m["run"] == run]
        for name, col, values in strata:
            for val in values:
                e_s = ev if col is None else ev[ev[col] == val]
                r_s = mr if col is None else mr[mr[col] == val]
                cons = e_s[e_s["is_cons"]]
                rec = ratio_ci(per_bout(r_s[r_s["is_cons"]]), per_bout(cons), W)
                pre = ratio_ci(per_bout(r_s[r_s["is_cons"]]), per_bout(r_s), W)
                rows.append(dict(run=run, stratifier=name, stratum=val, n_consensus=len(cons), n_run=len(r_s),
                                 recall=rec[0], recall_lo=rec[1], recall_hi=rec[2],
                                 precision=pre[0], precision_lo=pre[1], precision_hi=pre[2]))
        cons_b = ev[ev["is_cons"]].groupby("bout_id").size()
        hit_b = mr[mr["is_cons"]].groupby("bout_id").size()
        run_b = mr.groupby("bout_id").size()
        for b in bouts:
            nc, nh, nr = cons_b.get(b, 0), hit_b.get(b, 0), run_b.get(b, 0)
            rows.append(dict(run=run, stratifier="bout", stratum=b, n_consensus=nc, n_run=nr,
                             recall=nh / nc if nc else np.nan, recall_lo=np.nan, recall_hi=np.nan,
                             precision=nh / nr if nr else np.nan, precision_lo=np.nan, precision_hi=np.nan))
    return pd.DataFrame(rows)


def pairwise_ci(tc, matches, W, bouts, tmax):
    bpos = {b: i for i, b in enumerate(bouts)}
    bout_of = tc.drop_duplicates("idx").set_index("idx")["bout_id"]

    def per_bout(idx):
        v = np.zeros(len(bouts))
        c = bout_of.reindex(idx).value_counts()
        v[[bpos[b] for b in c.index]] = c.to_numpy()
        return v

    rows = []
    for (x, y), g in matches.groupby(["run_x", "run_y"], sort=False):
        mb = per_bout(g["idx_x"].to_numpy())  # a match is counted in the bout of its X click
        nx = per_bout(tc.loc[tc["run"] == x, "idx"].to_numpy())
        ny = per_bout(tc.loc[tc["run"] == y, "idx"].to_numpy())
        f = f1_ci(mb, nx, ny, W)
        p = ratio_ci(mb, nx, W)
        r = ratio_ci(mb, ny, W)
        rows.append(dict(run_x=x, run_y=y, tmax_ms=tmax, F1=f[0], F1_lo=f[1], F1_hi=f[2], P=p[0], P_lo=p[1],
                         P_hi=p[2], R=r[0], R_lo=r[1], R_hi=r[2]))
    return pd.DataFrame(rows)


def main():
    s = settings()
    d = out_dir("data")
    ev = pd.read_csv(os.path.join(d, "events.csv"), keep_default_na=False, na_values=[""])
    mem = pd.read_csv(os.path.join(d, "event_members.csv"))
    tc = pd.read_csv(os.path.join(d, "train_clicks.csv"))
    bouts = np.sort(pd.unique(pd.concat([ev["bout_id"], tc["bout_id"]])))
    W = boot_weights(bouts, s["n_boot"], s["seed"])
    st = stratified_vs_consensus(ev, mem, W, bouts, s["consensus_min_votes"])
    st.to_csv(os.path.join(d, "stratified_vs_consensus.csv"), index=False, float_format="%.6g")
    print(f"stratified_vs_consensus.csv: {len(st)} rows ({len(bouts)} bouts, {s['n_boot']} resamples)")
    mp = os.path.join(d, f"matches_tmax{s['tmax_ms']:g}.csv")
    if os.path.exists(mp):
        pci = pairwise_ci(tc, pd.read_csv(mp), W, bouts, s["tmax_ms"])
        pci.to_csv(os.path.join(d, "pairwise_click_ci.csv"), index=False, float_format="%.6g")
        print(f"pairwise_click_ci.csv: {len(pci)} rows")
    else:
        print(f"no {mp}: pairwise intervals skipped")


if __name__ == "__main__":
    main()
