#!/usr/bin/env python3
"""Internal consistency of each train in an association window: the user's marks against each run's trains.

usage: python3 -I train_consistency.py [--rank 4 [--rank 9 ...]] [--all] [--chan 5] [--hp-khz 5] [--half-ms 0.2]

A train that is one animal on one path should be regular in time, steady in direction and similar in waveform from
click to click. Per train with at least 3 clicks inside the window (the user's letters, using the detection each mark
was matched to; each run's trains; the consensus trains):
  ici_med_ms       median interval
  ici_jitter       median |log(ICI_k+1 / ICI_k)| over consecutive intervals (0.05 = 5 % change per click)
  ici_breaks       share of consecutive interval ratios outside [0.8, 1.25] (a missed click or a wrong click)
  tdoa_med         median TDOA ch3 (samples) over clicks with xcorr_ch3 >= --xc-min
  tdoa_step        median |TDOA change| between consecutive such clicks
  tdoa_off         share of those clicks more than --tdoa-off samples from the train's median TDOA
  wave_next        median waveform correlation of consecutive clicks (channel --chan, high-passed, peak-aligned
                   snippets of +-half-ms, best lag within +-lag-ms, signed)
  wave_all         median waveform correlation over all click pairs of the train
Window baselines: median correlation over all detection pairs in the window, and over time-neighbour detections.
Writes data/train_consistency.csv and data/train_consistency_clicks.csv (one row per click per train: its TDOA,
level, and correlation with the previous and next click of that train). Reads the WAV and the tables only.
"""
import argparse, json, os, sys

import numpy as np
import pandas as pd
import soundfile as sf

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import compare_core as cc  # noqa: E402

WAV = "combined__251006_001_0001.WAV_251006_001_0002.WAV_251006_001_0003.WAV.WAV"


def snippets(wav, times, chan, hp_hz, half_s, lag_s):
    """High-passed, peak-centred snippets (length 2*(half+lag)+1 samples) of one channel around each time."""
    info = sf.info(wav)
    sr = info.samplerate
    pad = 0.02
    s0 = max(0, int((times.min() - pad) * sr))
    s1 = int((times.max() + pad) * sr)
    x = sf.read(wav, start=s0, stop=s1, dtype="float64", always_2d=True)[0][:, chan - 1]
    X = np.fft.rfft(x)
    f = np.fft.rfftfreq(len(x), 1 / sr)
    ramp = np.clip((f - 0.6 * hp_hz) / (0.8 * hp_hz), 0, 1)        # raised-cosine edge 0.6-1.4 x hp
    X *= 0.5 - 0.5 * np.cos(np.pi * ramp)
    x = np.fft.irfft(X, len(x))
    h, L = int(round(half_s * sr)), int(round(lag_s * sr))
    c = np.round((times - s0 / sr) * sr).astype(int)
    seg = np.stack([x[k - h - L:k + h + L + 1] for k in c])
    return seg, h, L


def corr_matrix(seg, h, L):
    """Signed normalized cross-correlation, best lag within +-L, between the central parts of every pair."""
    core = seg[:, L:L + 2 * h + 1]
    core = core - core.mean(1, keepdims=True)
    nc = np.linalg.norm(core, axis=1)
    n = len(seg)
    best = np.full((n, n), -1.0)
    for lag in range(-L, L + 1):
        sh = seg[:, L + lag:L + lag + 2 * h + 1]
        sh = sh - sh.mean(1, keepdims=True)
        ns = np.linalg.norm(sh, axis=1)
        r = (core @ sh.T) / np.outer(nc, ns)
        best = np.maximum(best, r)
    best = np.maximum(best, best.T)
    np.fill_diagonal(best, 1.0)
    return best


def train_stats(pos, t, feat, C, xc_min, tdoa_off):
    """pos: positions (into the window's detection list) of one train's clicks, sorted by time."""
    tt = t[pos]
    ici = np.diff(tt) * 1e3
    rat = ici[1:] / ici[:-1] if len(ici) > 1 else np.array([])
    good = feat.xcorr_ch3.values[pos] >= xc_min
    td = feat.tdoa_ch3_smp.values[pos]
    tdg = td[good]
    steps = []
    for k in range(len(pos) - 1):
        if good[k] and good[k + 1]:
            steps.append(abs(td[k + 1] - td[k]))
    nxt = [C[pos[k], pos[k + 1]] for k in range(len(pos) - 1)]
    iu = np.triu_indices(len(pos), 1)
    allp = C[np.ix_(pos, pos)][iu]
    med = np.median(tdg) if len(tdg) else np.nan
    return dict(n=len(pos), t_first=tt[0], t_last=tt[-1], ici_med_ms=np.median(ici) if len(ici) else np.nan,
                ici_jitter=np.median(np.abs(np.log(rat))) if len(rat) else np.nan,
                ici_breaks=float(np.mean((rat < 0.8) | (rat > 1.25))) if len(rat) else np.nan,
                n_tdoa=int(good.sum()), tdoa_med=med, tdoa_step=np.median(steps) if steps else np.nan,
                tdoa_off=float(np.mean(np.abs(tdg - med) > tdoa_off)) if len(tdg) else np.nan,
                level_db=float(np.median(feat.pp_db.values[pos])),
                wave_next=np.median(nxt) if nxt else np.nan, wave_all=np.median(allp) if len(allp) else np.nan)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default=os.path.join(HERE, "config.json"))
    ap.add_argument("--rank", type=int, action="append", help="association window rank (A04 = 4); repeatable")
    ap.add_argument("--all", action="store_true", help="every window the user reviewed")
    ap.add_argument("--chan", type=int, default=5, help="channel, 1-based (5 = the detection channel)")
    ap.add_argument("--hp-khz", type=float, default=5.0)
    ap.add_argument("--half-ms", type=float, default=0.2)
    ap.add_argument("--lag-ms", type=float, default=0.05)
    ap.add_argument("--xc-min", type=float, default=0.5)
    ap.add_argument("--tdoa-off", type=float, default=2.0)
    ap.add_argument("--min-clicks", type=int, default=3)
    ap.add_argument("--out", help="output folder (default: <out_dir>/data)")
    args = ap.parse_args()
    cfg = json.load(open(args.config))["core"]
    out = cfg["out_dir"]
    od = args.out or os.path.join(out, "data")
    os.makedirs(od, exist_ok=True)
    src = pd.read_csv(os.path.join(cfg["data_dir"], cfg["detections"]), sep="\t", header=None, dtype=str)
    t_all = src[0].astype(float).values
    feat_all = pd.read_csv(os.path.join(cfg["data_dir"], cfg["features"]),
                           usecols=["idx", "pp_db", "tdoa_ch3_smp", "xcorr_ch3"]).set_index("idx")
    win = pd.read_csv(os.path.join(out, "data", "assoc_windows.csv")).set_index("rank")
    uc = pd.read_csv(os.path.join(out, "data", "assoc_user_clicks.csv"))
    ranks = sorted(uc["rank"].unique()) if args.all else (args.rank or [4])
    labs = {r: cc.read_col3(os.path.join(cfg["data_dir"], d, cc.LABEL_FILES[0]), len(t_all), src[0].values)
            for r, d in cfg["runs"].items()}
    labs["consensus"] = cc.read_col3(os.path.join(out, "labels", "consensus__impulses_relabeled__audacity.txt"),
                                     len(t_all), src[0].values)
    wav = os.path.join(cfg["data_dir"], WAV)
    rows, crow = [], []
    for rk in ranks:
        w = win.loc[rk]
        a, b = np.searchsorted(t_all, w.start), np.searchsorted(t_all, w.end)
        t = t_all[a:b]
        feat = feat_all.loc[np.arange(a, b) + 1]
        seg, h, L = snippets(wav, t, args.chan, args.hp_khz * 1e3, args.half_ms / 1e3, args.lag_ms / 1e3)
        C = corr_matrix(seg, h, L)
        iu = np.triu_indices(len(t), 1)
        base_all = float(np.median(C[iu]))
        base_next = float(np.median([C[k, k + 1] for k in range(len(t) - 1)]))
        trains = {}
        U = uc[(uc["rank"] == rk) & uc.detected & (uc.letter != "u")]
        for L_, g in U.groupby("letter"):
            trains[("user", L_)] = np.sort(g.det_idx.values - 1 - a)
        for run, lab in labs.items():
            x = lab[a:b]
            codes = np.array([c.split(" ")[0] if c.startswith("train") else "" for c in x])
            for code in np.unique(codes[codes != ""]):
                trains[(run, code)] = np.flatnonzero(codes == code)
        for (who, name), pos in trains.items():
            if len(pos) < args.min_clicks:
                continue
            st = train_stats(pos, t, feat, C, args.xc_min, args.tdoa_off)
            rows.append(dict(window=f"A{rk:02d}", category=w.category, who=who, train=name, **st,
                             base_corr_all=base_all, base_corr_next=base_next))
            for k, p in enumerate(pos):
                crow.append(dict(window=f"A{rk:02d}", who=who, train=name, t=t[p], idx=a + p + 1,
                                 level_db=feat.pp_db.values[p], tdoa=feat.tdoa_ch3_smp.values[p],
                                 xcorr=feat.xcorr_ch3.values[p],
                                 corr_prev=C[pos[k - 1], p] if k else np.nan,
                                 corr_next=C[p, pos[k + 1]] if k + 1 < len(pos) else np.nan))
        print(f"A{rk:02d}: {len(t)} detections, baseline correlation all pairs {base_all:.2f}, "
              f"time neighbours {base_next:.2f}", flush=True)
    res = pd.DataFrame(rows)
    res.to_csv(os.path.join(od, "train_consistency.csv"), index=False)
    pd.DataFrame(crow).to_csv(os.path.join(od, "train_consistency_clicks.csv"), index=False)
    pd.set_option("display.width", 250, "display.max_rows", 500)
    cols = ["window", "who", "train", "n", "t_first", "t_last", "ici_med_ms", "ici_jitter", "ici_breaks", "n_tdoa",
            "tdoa_med", "tdoa_step", "tdoa_off", "level_db", "wave_next", "wave_all"]
    print(res[cols].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
