"""Null test for the timing-acceptance threshold (run by run_pipeline.sh when acceptance.timing_threshold = "auto").

A train without direction support and without an echo family is accepted when its timing-evidence sum reaches
acceptance.timing_threshold (3.0 on the recording the method was built on). This test shifts every detection time by
a random U(-J, +J) (null_test.jitter_ms; features kept, so real trains are destroyed but the detection density and
features stay), runs the stage-1 tracker again, and looks at the chance chains of min_train_clicks or more clicks that
have no direction support. The recommended threshold is the smallest null_test.base + k x null_test.step that at most
null_test.max_share of those chance chains reach.

Run:  python3 null_test.py --params <out_dir>/params.toml
Writes work/null_test.json (stage3.py reads it when the threshold is "auto") and prints "RECOMMENDED timing threshold
= X". Takes about as long as the tracker.
"""
import os, sys, json
sys.dont_write_bytecode = True   # keep the skill folder free of __pycache__
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import load_params, load_features, parser, work   # sets NUMBA_CACHE_DIR first
import numpy as np, pandas as pd
import tracker, chainstats


def recommend(tsum, base=3.0, step=0.5, share=0.002):
    tsum = np.sort(np.asarray(tsum, float))
    thr = base
    while len(tsum) and (tsum >= thr).mean() > share:
        thr += step
    return thr


def main():
    P = load_params(parser(__doc__).parse_args().params, write_resolved=False)
    NT = P["null_test"]
    df = load_features(P).copy()
    rng = np.random.default_rng(int(NT["seed"]))
    J = float(NT["jitter_ms"]) / 1e3
    df["peak_time_s"] = df.peak_time_s.values + rng.uniform(-J, J, len(df))
    df = df.sort_values("peak_time_s").reset_index(drop=True)
    a = tracker.prepare(df, P)
    chains, lam = tracker.extract_chains(a, P, verbose=False)
    tb = chainstats.table(a, chains, P)
    tb = tb[tb.n >= int(P["species"]["min_train_clicks"])].copy() if len(tb) else pd.DataFrame(columns=["n", "score", "feat_mean", "sup_any"])
    tb["tsum"] = tb.score - tb.feat_mean * (tb.n - 1)
    nod = tb[tb.sup_any < float(P["acceptance"]["direction_support_share"])]
    thr = recommend(nod.tsum.values, base=float(NT["base"]), step=float(NT["step"]), share=float(NT["max_share"]))
    cur = P["acceptance"]["timing_threshold"]
    res = dict(jitter_ms=float(NT["jitter_ms"]), seed=int(NT["seed"]), chance_chains=int(len(tb)),
               chance_chains_without_direction=int(len(nod)), tsum_max=round(float(nod.tsum.max()), 2) if len(nod) else None,
               tsum_q99=round(float(nod.tsum.quantile(0.99)), 2) if len(nod) else None,
               reaching_current=int((nod.tsum >= float(cur)).sum()),
               current_threshold=float(cur), recommended_threshold=thr)
    json.dump(res, open(work(P, "null_test.json"), "w"), indent=1)
    for k, v in res.items():
        print(f"  {k}: {v}")
    print(f"RECOMMENDED timing threshold = {thr}")
    if thr != float(cur) and P["_d"]["timing_threshold_source"] == "parameter file":
        print(f"The parameter file fixes acceptance.timing_threshold = {cur}; set it to {thr} (or \"auto\") and rerun "
              "bash run_pipeline.sh <params> --from stage3")


if __name__ == "__main__":
    main()
