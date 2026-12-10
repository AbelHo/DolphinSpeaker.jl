"""Check the inputs before labelling, and describe the recording.

Stops the work (prints "INPUT FAIL: ..." and exits 1) when:
  - a file is missing, or the feature table lacks a column the method needs;
  - the label file and the feature table differ in length, or `idx` is not 1..n in order;
  - the label file has spectral-selection lines (starting with a backslash) or is not in time order;
  - a feature row's peak time is more than 1 ms from its label's start time (the two files do not line up).

Otherwise prints "INPUT OK" and the facts the method depends on, also saved to work/profile.json and
work/profile.md (report.py copies the warnings into notes.md):
  - detections, duration, rate, interval and level distribution;
  - per minute: how far the TDOA channels sit below the reference channel and the share of detections whose
    TDOA is usable (xcorr >= 0.6 on both channels). Minutes where direction is unusable are listed: there the
    method falls back on timing and level, so trains there are less certain;
  - TDOA values outside the physical limit or at the edge of the lag search (failed estimates).

Run:  python3 profile_input.py --config <out_dir>/config.json
"""
import os, sys, json
sys.dont_write_bytecode = True   # keep the skill folder free of __pycache__
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import load_config, required_columns, columns, parser, work, REF_FS
import numpy as np
import pandas as pd


def fail(msgs):
    for m in msgs:
        print("INPUT FAIL:", m)
    sys.exit(1)


def main():
    cfg = load_config(parser(__doc__).parse_args().config)
    msgs = []
    for k in ("features_csv", "labels_txt"):
        if not os.path.isfile(cfg[k]):
            msgs.append(f"{k} not found: {cfg[k]}")
    if msgs:
        fail(msgs)
    head = pd.read_csv(cfg["features_csv"], nrows=5)
    miss = [c for c in required_columns(cfg) if c not in head.columns]
    bands = [c for c in head.columns if c.startswith("bp_")]
    if miss:
        msgs.append(f"feature table lacks columns {miss}; make it with extract_click_features "
                    f"(references/feature_table.md) or fix ref_channel / tdoa_channels in the config")
    if len(bands) < 4:
        msgs.append(f"feature table has {len(bands)} band-power columns (bp_*); the method needs the band spectrum")
    if msgs:
        fail(msgs)
    df = pd.read_csv(cfg["features_csv"])
    with open(cfg["labels_txt"]) as f:
        lines = [l for l in f.read().split("\n")]
    if lines and lines[-1] == "":
        lines.pop()
    if any(l.startswith("\\") for l in lines):
        msgs.append("the label file has spectral-selection lines (starting with a backslash): remove them and "
                    "rebuild the feature table, so that every line is one detection")
    if len(lines) != len(df):
        msgs.append(f"label file has {len(lines)} lines, feature table {len(df)} rows")
    if msgs:
        fail(msgs)
    start = np.array([float(l.split("\t")[0]) for l in lines])
    if not np.array_equal(df.idx.values, np.arange(1, len(df) + 1)):
        msgs.append("feature column idx is not 1..n in file order")
    if np.any(np.diff(start) < 0):
        msgs.append(f"the label file is not in time order ({int((np.diff(start) < 0).sum())} steps back); sort it and "
                    "rebuild the feature table")
    off = np.abs(df.peak_time_s.values - start)
    if np.nanmax(off) > 1e-3:
        msgs.append(f"feature peak times differ from the label start times by up to {np.nanmax(off) * 1e3:.2f} ms: "
                    "the feature table was not made from this label file")
    if msgs:
        fail(msgs)

    c = columns(cfg)
    t = df.peak_time_s.values
    s = REF_FS / float(cfg["sample_rate_hz"])
    tda, tdb = df[c["td_a"]].values * s, df[c["td_b"]].values * s
    xa, xb = df[c["xc_a"]].values, df[c["xc_b"]].values
    usable = (xa >= 0.6) & (xb >= 0.6)
    maxt = float(cfg["max_tdoa_samples"]) * s
    beyond = usable & ((np.abs(tda) > maxt + 1) | (np.abs(tdb) > maxt + 1))     # among reliable estimates only
    edge = (np.abs(tda) >= 28.9) | (np.abs(tdb) >= 28.9)
    ici = np.diff(t) * 1e3
    minute = (t // 60).astype(int)
    per = pd.DataFrame(dict(minute=minute, da=df[c["L_a"]].values - df[c["L_ref"]].values,
                            db=df[c["L_b"]].values - df[c["L_ref"]].values, usable=usable))
    pm = per.groupby("minute").agg(detections=("usable", "size"), usable_share=("usable", "mean"),
                                   level_a_minus_ref_db=("da", "median"), level_b_minus_ref_db=("db", "median"))
    bad = pm[(pm.usable_share < 0.1) | (pm.level_a_minus_ref_db < -15) | (pm.level_b_minus_ref_db < -15)]
    warnings = []
    if len(bad):
        spans, s0, prev = [], None, None
        for m in bad.index:
            if s0 is None:
                s0 = prev = m
            elif m == prev + 1:
                prev = m
            else:
                spans.append((s0, prev)); s0 = prev = m
        spans.append((s0, prev))
        txt = ", ".join(f"{a * 60}-{(b + 1) * 60} s" for a, b in spans)
        warnings.append(f"direction (TDOA) is unusable in {txt}: the TDOA channels are more than 15 dB below the "
                        f"reference there or fewer than 10 % of detections have xcorr >= 0.6. Trains there rest on "
                        f"timing and level only.")
    if usable.sum() and beyond.sum() / usable.sum() > 0.1:
        warnings.append(f"{beyond.sum() / usable.sum():.0%} of the detections with reliable TDOA (xcorr >= 0.6) lie "
                        f"beyond the physical limit ({cfg['max_tdoa_samples']} samples): check max_tdoa_samples, "
                        f"sample_rate_hz and the channel numbers in the config")
    if np.median(ici) < 2.0:
        warnings.append(f"median interval between detections is {np.median(ici):.2f} ms: many detections are later "
                        f"arrivals (echoes) of the same clicks, as expected in a pool")
    prof = dict(detections=int(len(df)), duration_s=round(float(t[-1] - t[0]), 1),
                rate_per_s=round(float(len(df) / max(t[-1] - t[0], 1e-9)), 1),
                interval_ms_quartiles=[round(float(x), 2) for x in np.percentile(ici, [25, 50, 75])],
                level_db_quartiles=[round(float(x), 1) for x in np.percentile(df.pp_db, [25, 50, 75])],
                tdoa_usable_share=round(float(usable.mean()), 3),
                tdoa_beyond_limit_share_of_usable=round(float(beyond.sum() / max(usable.sum(), 1)), 4),
                tdoa_failed_share=round(float(edge.mean()), 4), band_columns=len(bands), warnings=warnings,
                unusable_minutes=[int(m) for m in bad.index])
    json.dump(prof, open(work(cfg, "profile.json"), "w"), indent=1)
    with open(work(cfg, "profile.md"), "w") as f:
        f.write("# Input profile\n\n" + "\n".join(f"- {k}: {v}" for k, v in prof.items() if k != "warnings") +
                "\n\n## Warnings\n\n" + ("\n".join(f"- {w}" for w in warnings) or "none") +
                "\n\n## Per minute\n\n" + pm.round(3).to_markdown() + "\n")
    print("INPUT OK")
    for k, v in prof.items():
        if k not in ("warnings", "unusable_minutes"):
            print(f"  {k}: {v}")
    for w in warnings:
        print("  WARNING:", w)
    print(f"  details: {work(cfg, 'profile.md')}")


if __name__ == "__main__":
    main()
