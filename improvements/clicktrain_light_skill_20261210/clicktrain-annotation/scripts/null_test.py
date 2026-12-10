"""Null test for the timing-acceptance threshold (optional; do it once per new recording type or device).

A train without direction support and without an echo family is accepted when its timing-evidence sum reaches
`accept_timing_threshold` (3.0 on the recording the method was built on). This test shifts every detection time by a
random U(-J, +J) (features kept, so real trains are destroyed but the detection density and features stay), runs the
stage-1 tracker again, and looks at the chance chains of 5+ clicks that have no direction support. The recommended
threshold is the smallest multiple of 0.5, at least 3.0, that at most 0.2 % of those chance chains reach.

Run:  python3 null_test.py --config <out_dir>/config.json [--jitter-ms 20] [--seed 0]
Writes work/null_test.json and prints "RECOMMENDED accept_timing_threshold = X". Takes about as long as the tracker.
If X differs from the config value, set it in the config and rerun:  bash run_pipeline.sh <config> --from stage3
"""
import os, sys, json
sys.dont_write_bytecode = True   # keep the skill folder free of __pycache__
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import load_config, load_features, parser, work   # sets NUMBA_CACHE_DIR first
import numpy as np
import tracker, chainstats


def recommend(tsum, base=3.0, share=0.002):
    tsum = np.sort(np.asarray(tsum, float))
    thr = base
    while len(tsum) and (tsum >= thr).mean() > share:
        thr += 0.5
    return thr


def main():
    ap = parser(__doc__)
    ap.add_argument("--jitter-ms", type=float, default=20.0)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()
    cfg = load_config(args.config)
    df = load_features(cfg).copy()
    rng = np.random.default_rng(args.seed)
    J = args.jitter_ms / 1e3
    df["peak_time_s"] = df.peak_time_s.values + rng.uniform(-J, J, len(df))
    df = df.sort_values("peak_time_s").reset_index(drop=True)
    a = tracker.prepare(df, cfg)
    chains, lam = tracker.extract_chains(a, verbose=False)
    tb = chainstats.table(a, chains)
    tb = tb[tb.n >= int(cfg["min_train_clicks"])].copy()
    tb["tsum"] = tb.score - tb.feat_mean * (tb.n - 1)
    nod = tb[tb.sup_any < 0.5]
    thr = recommend(nod.tsum.values)
    res = dict(jitter_ms=args.jitter_ms, seed=args.seed, chance_chains=int(len(tb)),
               chance_chains_without_direction=int(len(nod)), tsum_max=round(float(nod.tsum.max()), 2) if len(nod) else None,
               tsum_q99=round(float(nod.tsum.quantile(0.99)), 2) if len(nod) else None,
               reaching_current=int((nod.tsum >= float(cfg["accept_timing_threshold"])).sum()),
               current_threshold=float(cfg["accept_timing_threshold"]), recommended_threshold=thr)
    json.dump(res, open(work(cfg, "null_test.json"), "w"), indent=1)
    for k, v in res.items():
        print(f"  {k}: {v}")
    print(f"RECOMMENDED accept_timing_threshold = {thr}")
    if thr != float(cfg["accept_timing_threshold"]):
        print("The config uses a different value: set it there and rerun  bash run_pipeline.sh <config> --from stage3")


if __name__ == "__main__":
    main()
