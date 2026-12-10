"""Check the inputs and the parameter file before labelling, and describe the recording.

Stops the work (prints "INPUT FAIL: ..." and exits 1) when:
  - the parameter file is invalid (unknown key, wrong type, missing required value; see params.py);
  - a file is missing, or the feature table lacks a column the method needs (per sensor: pp_db_ch<c>, and per TDOA
    channel tdoa_ch<c>_smp and xcorr_ch<c>), or has fewer than 4 usable band-power columns;
  - there are fewer than inputs.min_detections detections;
  - the label file and the feature table differ in length, or `idx` is not 1..n in order;
  - the label file has spectral-selection lines (starting with a backslash) or is not in time order;
  - a feature row's peak time is more than 1 ms from its label's start time (the two files do not line up).

Otherwise prints "INPUT OK" and the facts the method depends on, also saved to work/profile.json and
work/profile.md (report.py copies the warnings into notes.md):
  - detections, duration, rate, interval and level distribution;
  - per TDOA channel: the physical TDOA limit from the geometry, the observed 99th percentile of |TDOA| among
    reliable estimates (xcorr >= features.reliable_xcorr), and a warning with a suggested fix when they disagree
    (positions, channel numbers, sample rate or sound speed are probably wrong);
  - per minute: how far each TDOA channel sits below the reference and the share of detections whose TDOA is usable
    (reliable on most channels). Minutes where direction is unusable are listed: there the method falls back on
    timing and level, so trains there are less certain;
  - TDOA values at the edge of the lag search (failed estimates).

Run:  python3 profile_input.py --params <out_dir>/params.toml
"""
import os, sys, json
sys.dont_write_bytecode = True   # keep the skill folder free of __pycache__
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import load_params, required_columns, columns, parser, work, ParamError
import numpy as np
import pandas as pd


def fail(msgs):
    for m in msgs:
        print("INPUT FAIL:", m)
    sys.exit(1)


def main():
    args = parser(__doc__).parse_args()
    try:
        cfg = load_params(args.params, use_calibration=False)   # the input check comes before the calibration
    except ParamError as e:
        print(str(e).replace("PARAMS FAIL:", "INPUT FAIL: the parameter file is not valid:"))
        sys.exit(1)
    I = cfg["inputs"]; d = cfg["_d"]; thr = float(cfg["features"]["reliable_xcorr"])
    msgs = []
    for k in ("features_csv", "labels_txt"):
        if not os.path.isfile(I[k]):
            msgs.append(f"inputs.{k} not found: {I[k]}")
    if msgs:
        fail(msgs)
    head = pd.read_csv(I["features_csv"], nrows=5)
    miss = [c for c in required_columns(cfg) if c not in head.columns]
    if miss:
        have = sorted({c.split("_ch")[-1].split("_")[0] for c in head.columns if "_ch" in c})
        msgs.append(f"feature table lacks columns {miss} (it has channels {have}); make it with extract_click_features "
                    f"on all sensors (references/feature_table.md) or fix array.ref_channel / array.sensors")
    if msgs:
        fail(msgs)
    df = pd.read_csv(I["features_csv"])
    bands = [c for c in df.columns if c.startswith("bp_")]
    B = df[bands].values.astype(float) if bands else np.zeros((len(df), 0))
    nb = int(np.isfinite(B).any(axis=0).sum()) - int(cfg["features"]["skip_first_bands"])
    if nb < 4:
        msgs.append(f"feature table has {nb} usable band-power columns (bp_*, after dropping empty ones and the first "
                    f"{cfg['features']['skip_first_bands']}); the method needs at least 4 (band edges below fs/2)")
    if len(df) < int(I["min_detections"]):
        msgs.append(f"only {len(df)} detections (inputs.min_detections = {I['min_detections']}): too few to find "
                    "trains or calibrate the cues; check the detector threshold or use a longer recording")
    with open(I["labels_txt"]) as f:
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
    K = d["K"]; s = d["tdoa_scale"]; tch = d["tdoa_channels"]
    t = df.peak_time_s.values
    TD = np.c_[[df[x].values * s for x in c["td"]]].T            # samples at 192 kHz
    XC = np.c_[[df[x].values for x in c["xc"]]].T
    rel = XC >= thr
    usable = rel.sum(axis=1) >= K // 2 + 1                       # reliable on most TDOA channels (2 channels: both)
    M = np.asarray(d["max_tdoa"])
    if np.any(M + d["slack"] >= d["edge"]):
        k = int(np.argmax(M))
        fail([f"ch{tch[k]}: the physical TDOA limit ({M[k] / s:.1f} samples) reaches the feature extractor's lag-search "
              f"edge ({d['edge'] / s:.1f} samples, features.max_tdoa_ms = {cfg['features']['max_tdoa_ms']}): rebuild the "
              f"feature table with extract_click_features(...; max_tdoa_s = {1.3 * M[k] / 192000.0 * 1e3:.3f}e-3) "
              f"and set features.max_tdoa_ms to the same value (or fix the sensor positions)"])
    warnings = []
    big = np.nanmax(np.abs(TD))
    if big > d["edge"] + 1.0:
        warnings.append(f"the feature table has |TDOA| up to {big / s:.1f} samples, beyond the lag-search edge implied by "
                        f"features.max_tdoa_ms = {cfg['features']['max_tdoa_ms']} ({d['edge'] / s:.1f} samples): set "
                        f"features.max_tdoa_ms to the max_tdoa_s (in ms) the feature table was made with")
    edge = np.abs(TD) >= d["edge"]
    chan = []
    for k in range(K):
        ok = rel[:, k] & ~edge[:, k]
        q99 = float(np.quantile(np.abs(TD[ok, k]), 0.99)) if ok.sum() >= 50 else np.nan
        beyond = float((np.abs(TD[ok, k]) > M[k] + d["slack"]).mean()) if ok.sum() else np.nan
        chan.append(dict(channel=tch[k], limit_samples=round(float(M[k] / s), 2), observed_q99_samples=round(q99 / s, 2),
                         beyond_limit_share=round(beyond, 4), reliable_share=round(float(rel[:, k].mean()), 3),
                         failed_share=round(float(edge[:, k].mean()), 4),
                         level_below_ref_db=round(float(np.median(df[c["L"][k]].values - df[c["L_ref"]].values)), 1)))
        if np.isfinite(beyond) and beyond > 0.1:
            warnings.append(f"ch{tch[k]}: {beyond:.0%} of the reliable TDOAs lie beyond the physical limit "
                            f"({M[k] / s:.1f} samples; the 99th percentile is {q99 / s:.1f}): check this sensor's position, "
                            f"its channel number, array.sample_rate_hz and array.sound_speed_m_s (a limit of about "
                            f"{q99 / s:.1f} samples would fit)")
        elif np.isfinite(q99) and q99 < 0.5 * M[k] and ok.sum() >= 500:
            warnings.append(f"ch{tch[k]}: the reliable TDOAs stay within {q99 / s:.1f} samples, half the physical limit "
                            f"({M[k] / s:.1f}): fine if the animals stay in a narrow sector; otherwise check this "
                            f"sensor's position")
        if rel[:, k].mean() < 0.1:
            warnings.append(f"ch{tch[k]}: only {rel[:, k].mean():.0%} of detections have xcorr >= {thr} on this channel "
                            f"(dead, noisy or miswired sensor?); direction relies on the other channels")
    ici = np.diff(t) * 1e3
    minute = (t // 60).astype(int)
    per = pd.DataFrame(dict(minute=minute, usable=usable))
    for k in range(K):
        per[f"ch{tch[k]}_minus_ref_db"] = df[c["L"][k]].values - df[c["L_ref"]].values
    agg = dict(detections=("usable", "size"), usable_share=("usable", "mean"))
    agg.update({f"ch{tch[k]}_minus_ref_db": (f"ch{tch[k]}_minus_ref_db", "median") for k in range(K)})
    pm = per.groupby("minute").agg(**agg)
    low = (pm[[f"ch{x}_minus_ref_db" for x in tch]] < -15).sum(axis=1)
    bad = pm[(pm.usable_share < 0.1) | (low >= (K + 1) // 2)]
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
                        f"reference there or fewer than 10 % of detections have xcorr >= {thr} on most channels. Trains "
                        f"there rest on timing and level only.")
    if np.median(ici) < 2.0:
        warnings.append(f"median interval between detections is {np.median(ici):.2f} ms: many detections are later "
                        f"arrivals (echoes) of the same clicks, as expected in a reverberant space")
    prof = dict(detections=int(len(df)), duration_s=round(float(t[-1] - t[0]), 1),
                rate_per_s=round(float(len(df) / max(t[-1] - t[0], 1e-9)), 1),
                interval_ms_quartiles=[round(float(x), 2) for x in np.percentile(ici, [25, 50, 75])],
                level_db_quartiles=[round(float(x), 1) for x in np.percentile(df.pp_db, [25, 50, 75])],
                ref_level_db_median=round(float(np.median(df[c["L_ref"]].values)), 1),
                sensors=d["N"], tdoa_channels=tch, baseline_rank=d["baseline_rank"],
                direction_weight=round(d["direction_weight"], 3),
                tdoa_usable_share=round(float(usable.mean()), 3),
                tdoa_failed_share=round(float(edge.any(axis=1).mean()), 4), band_columns=nb, channels=chan,
                warnings=warnings, unusable_minutes=[int(m) for m in bad.index])
    json.dump(prof, open(work(cfg, "profile.json"), "w"), indent=1)
    with open(work(cfg, "profile.md"), "w") as f:
        f.write("# Input profile\n\n" + "\n".join(f"- {k}: {v}" for k, v in prof.items()
                                                 if k not in ("warnings", "channels", "unusable_minutes")) +
                "\n\n## TDOA channels\n\n" + pd.DataFrame(chan).to_markdown(index=False) +
                "\n\n## Warnings\n\n" + ("\n".join(f"- {w}" for w in warnings) or "none") +
                "\n\n## Per minute\n\n" + pm.round(3).to_markdown() + "\n")
    print("INPUT OK")
    for k, v in prof.items():
        if k not in ("warnings", "unusable_minutes", "channels"):
            print(f"  {k}: {v}")
    for ch in chan:
        print("  ", ch)
    for w in warnings:
        print("  WARNING:", w)
    print(f"  details: {work(cfg, 'profile.md')}")


if __name__ == "__main__":
    main()
