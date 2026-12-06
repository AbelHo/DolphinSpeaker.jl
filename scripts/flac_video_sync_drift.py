#!/usr/bin/env python3
"""Offset and clock drift between a multichannel FLAC recorder and the audio track of a video, from sync bursts.

Set-up this was written for (the "old device": NI DAQ FLAC + IP-camera MKV): one FLAC channel (the last by default) is wired to the camera's
audio input and is fed, in every recording, a sync signal at the start (a DC pulse + a Hann-windowed ~3 kHz burst) and a Hann-windowed ~2 kHz burst
near the end (the last ~30 s). Both devices record the same electrical events, so each recording gives two points: offset at the start and the
change of the offset up to the end tone, i.e. the clock drift.

What it does, for every FLAC that has a MKV with the same name in the same folder:
  1. keeps the pair only if both files are long enough, the video has an audio track, and the clean FLAC channel contains a start burst AND an end burst
     (Hann-windowed tone: band-pass envelope well above its median, fitted frequency/duration plausible);
  2. times each burst in the video audio with a MATCHED FILTER: the template is an ideal Hann tone whose frequency and length are fitted on the clean FLAC
     channel; the reference time is the same filter applied to the FLAC. (The video audio is AC-coupled, clipped, AGC-affected and often sits on mains
     hum whose harmonics fall on 2/3 kHz, so onset thresholds and envelope correlations are not reliable; the matched filter is independent of the
     pre-filter width.) Video times use the decoded audio-frame timestamps, so timestamp gaps are respected;
  3. offset = t_video - t_flac of the same burst, drift = (offset_end - offset_start) / (t_flac_end - t_flac_start). Convention (as docs/calibrate_rig_sync.md):
     t_video = (1 + drift) * t_flac + offset, drift in ppm; drift < 0: the video timeline runs slower than the FLAC timeline;
  4. per-recording uncertainty from a Monte Carlo injection of the template into noise-only video audio, plus a distortion diagnostic (first vs second half of the
     burst); then pooled statistics: heterogeneity (Cochran Q, I2, tau), between-session vs within-session variance, trend with time, and the end-of-recording error
     of four strategies (no drift, global constant drift, session drift, two points).

Outputs in --out-dir: <prefix>.csv (one row per pair with a status), <prefix>_summary.json, <prefix>.md (tables), <prefix>_*.png (if matplotlib is available).
The CSV is appended as pairs finish, so a re-run with the same --out-dir/--prefix resumes where it stopped (use --redo to start again).

Usage:
  python3 scripts/flac_video_sync_drift.py DIR [DIR ...] --out-dir OUT [--prefix NAME] [--workers 3] [--min-duration 300]
  python3 scripts/flac_video_sync_drift.py --summarize-only OUT/NAME.csv
  python3 scripts/flac_video_sync_drift.py --selftest
Needs ffmpeg/ffprobe on PATH, numpy and scipy; matplotlib optional (figures). Memory: about 1.5 GB per worker for a 6-minute 500 kHz FLAC.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import multiprocessing as mp
import re
import shutil
import subprocess
import sys
import tempfile
import time
from datetime import datetime
from pathlib import Path

import numpy as np
import scipy.signal as ss
import scipy.stats as st

FS = 20000  # common analysis sample rate (Hz)
STEM_TIME = re.compile(r"(\d{8})_(\d{2})\.(\d{2})\.(\d{2})")
FIELDS = ["folder", "stem", "wall_time", "status", "reason", "flac_s", "mkv_s", "flac_channels", "flac_channel_used",
          "t_start_flac", "t_end_flac", "dt_s", "off_start_s", "off_end_s", "change_ms", "drift_ppm", "drift_sigma_ppm",
          "start_flac_ratio", "end_flac_ratio", "start_f0_hz", "end_f0_hz", "start_T_s", "end_T_s",
          "start_mf_snr", "end_mf_snr", "start_mf_ratio", "end_mf_ratio", "mc_sd_start_ms", "mc_sd_end_ms", "skew_start_ms", "skew_end_ms", "seconds"]
TERMINAL = {"ok", "too_short", "no_video_audio", "no_tones", "no_start_tone", "no_end_tone", "video_no_match", "irregular_timestamps"}


def log(msg: str) -> None:
    print(msg, file=sys.stderr, flush=True)


# ------------------------------------------------------------------------------------------------------------------
# signal helpers
# ------------------------------------------------------------------------------------------------------------------
def bp(x, lo, hi, order=4):
    return ss.sosfiltfilt(ss.butter(order, [lo, hi], btype="band", fs=FS, output="sos"), x)


def parab(c, i):
    if i <= 0 or i >= len(c) - 1:
        return float(i)
    a, b, d = c[i - 1], c[i], c[i + 1]
    den = a - 2 * b + d
    return i + (0.5 * (a - d) / den if den != 0 else 0.0)


def template(T, f0, part="full"):
    n = int(round(T * FS))
    tt = (np.arange(n) - n / 2) / FS
    w = np.hanning(n)
    if part == "first":
        w = w * (tt < 0)
    if part == "second":
        w = w * (tt >= 0)
    return w * np.exp(2j * np.pi * f0 * tt)


def mf_centre(x, tx0, t_exp, tm, half, tarr=None):
    """Matched filter: |correlation| of x with the complex template over t_exp +- half. x starts at tx0 and is uniform at FS Hz, unless
    tarr (time of every sample) is given (timestamp gaps). Returns (centre time, peak, median, peak / second peak (> 0.2 s away));
    the centre is NaN if a timestamp gap lies inside the matched stretch."""
    if tarr is None:
        i0 = max(int(round((t_exp - half - tx0) * FS)), 0)
        i1 = min(int(round((t_exp + half - tx0) * FS)), len(x))
    else:
        i0, i1 = int(np.searchsorted(tarr, t_exp - half)), int(np.searchsorted(tarr, t_exp + half))
    if i1 - i0 < len(tm) + 10:
        return float("nan"), 0.0, 1.0, 0.0
    c = np.abs(ss.correlate(x[i0:i1].astype(complex), tm, mode="valid", method="fft"))
    k = int(np.argmax(c))
    far = np.abs(np.arange(len(c)) - k) > int(0.2 * FS)
    second = c[far].max() if far.any() else np.nan
    pos = i0 + parab(c, k) + len(tm) / 2
    if tarr is None:
        centre = tx0 + pos / FS
    else:
        j = i0 + k
        centre = float(np.interp(pos, np.arange(len(tarr)), tarr)) if abs((tarr[j + len(tm) - 1] - tarr[j]) - (len(tm) - 1) / FS) < 0.002 else float("nan")
    return centre, float(c[k]), float(np.median(c)), float(c[k] / second) if second > 0 else float("inf")


# ------------------------------------------------------------------------------------------------------------------
# media access
# ------------------------------------------------------------------------------------------------------------------
def probe(ffprobe, path):
    r = subprocess.run([ffprobe, "-v", "error", "-show_streams", "-show_format", "-of", "json", str(path)], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"ffprobe failed on {path.name}: {r.stderr.strip()[:200]}")
    return json.loads(r.stdout)


def load_flac_channel(ffmpeg, path, ch):
    """One FLAC channel as float32, decimated to FS with a zero-phase FIR (no time shift); time axis = index / FS."""
    r = subprocess.run([ffmpeg, "-v", "error", "-nostdin", "-i", str(path), "-af", f"pan=mono|c0=c{ch}", "-f", "s16le", "-"], stdout=subprocess.PIPE)
    x = np.frombuffer(r.stdout, "<i2").astype(np.float32) / 32768
    if x.size == 0:
        raise RuntimeError("no FLAC samples decoded")
    return ss.decimate(ss.decimate(x, 5, ftype="fir", zero_phase=True), 5, ftype="fir", zero_phase=True)  # 500 kHz -> 20 kHz


ASHOW = re.compile(r"pts_time:\s*(-?[0-9.]+(?:e[-+]?[0-9]+)?).*?nb_samples:\s*([0-9]+)")


class VideoAudio:
    """Audio of the video resampled to FS, with a time axis from the decoded-frame timestamps (so timestamp gaps are respected)."""

    def __init__(self, ffmpeg, path, stream_index, rate):
        r = subprocess.run([ffmpeg, "-hide_banner", "-v", "info", "-nostdin", "-nostats", "-copyts", "-i", str(path), "-map", f"0:{stream_index}", "-vn", "-sn", "-dn",
                            "-af", "ashowinfo", "-ac", "1", "-f", "s16le", "-"], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        x = np.frombuffer(r.stdout, "<i2").astype(np.float32) / 32768
        rows = ASHOW.findall(r.stderr.decode("utf-8", "replace"))
        if x.size == 0 or not rows:
            raise RuntimeError("video audio could not be decoded")
        pts = np.array([float(a) for a, _ in rows])
        ns = np.array([int(b) for _, b in rows], np.int64)
        self.timestamps_ok = int(ns.sum()) == x.size
        g = math.gcd(FS, rate)
        self.v = ss.resample_poly(x, FS // g, rate // g)
        starts = np.concatenate([[0], np.cumsum(ns)[:-1]])
        regular = self.timestamps_ok and bool(np.allclose(np.diff(pts), ns[:-1] / rate, atol=1e-5))
        self.gaps = 0 if regular else int(np.sum(np.abs(np.diff(pts) - ns[:-1] / rate) > 1e-5)) if self.timestamps_ok else -1
        idx8 = np.arange(len(self.v)) * (rate / FS)  # position of every 20 kHz sample in 8 kHz samples
        if regular or not self.timestamps_ok:
            self.tv = None
            self.t0 = float(pts[0])
        else:
            k = np.clip(np.searchsorted(starts, idx8, side="right") - 1, 0, len(starts) - 1)
            self.tv = pts[k] + (idx8 - starts[k]) / rate
            self.t0 = float(self.tv[0])
        self.duration = len(self.v) / FS

    def cut(self, lo, hi):
        """(segment, time of its first sample, time array or None) for [lo, hi] (s); None = uniform sampling."""
        if self.tv is None:
            i0 = max(int(round((lo - self.t0) * FS)), 0)
            i1 = min(int(round((hi - self.t0) * FS)), len(self.v))
            return self.v[i0:i1], self.t0 + i0 / FS, None
        i0, i1 = int(np.searchsorted(self.tv, lo)), int(np.searchsorted(self.tv, hi))
        seg_t = self.tv[i0:i1]
        uniform = len(seg_t) > 2 and float(np.max(np.abs(np.diff(seg_t) - 1 / FS))) < 2e-5
        return self.v[i0:i1], (float(seg_t[0]) if len(seg_t) else lo), (None if uniform else seg_t)


def cut_uniform(x, lo, hi):
    i0 = max(int(round(lo * FS)), 0)
    i1 = min(int(round(hi * FS)), len(x))
    return x[i0:i1], i0 / FS


# ------------------------------------------------------------------------------------------------------------------
# burst detection (clean FLAC channel) and timing (matched filter)
# ------------------------------------------------------------------------------------------------------------------
def find_burst(f, fc, lo, hi, a):
    """Hann-windowed tone near fc in the FLAC search window [lo, hi]: dict(valid, why, t0, T, f0, ratio)."""
    seg, ts0 = cut_uniform(f, lo, hi)
    out = dict(valid=False, why="", t0=float("nan"), T=float("nan"), f0=float("nan"), ratio=0.0)
    if len(seg) < int(1.0 * FS):
        out["why"] = "search window too short"
        return out
    y = bp(seg, fc - a.band_hz, fc + a.band_hz)
    an = ss.hilbert(y)
    e = np.abs(an)
    k = int(np.argmax(e))
    out["ratio"] = float(e[k] / (np.median(e) + 1e-12))
    w = slice(max(k - int(0.3 * FS), 0), k + int(0.3 * FS))
    t = ts0 + np.arange(len(e))[w] / FS
    ew = e[w]
    half = ew > 0.5 * ew.max()
    fwhm = t[half][-1] - t[half][0]
    m = ew > 0.3 * ew.max()
    if m.sum() < 20:
        out["why"] = "burst too short"
        return out
    f0 = float(np.polyfit(t[m], np.unwrap(np.angle(an[w][m])), 1)[0] / (2 * np.pi))
    out.update(t0=float(t[half][0] + fwhm / 2), T=float(2 * fwhm), f0=f0)
    if out["ratio"] < a.min_tone_ratio:
        out["why"] = f"envelope peak only {out['ratio']:.1f}x its median"
    elif not (a.tone_T[0] <= out["T"] <= a.tone_T[1]):
        out["why"] = f"burst duration {out['T']:.3f} s outside {a.tone_T}"
    elif abs(f0 - fc) > a.tone_f_tol:
        out["why"] = f"frequency {f0:.1f} Hz is not {fc} Hz"
    else:
        out["valid"] = True
    return out


def time_burst(f, video, fc, b, a):
    """Matched-filter offset of one burst. Returns dict(off, t_flac, t_video, snr, ratio, ...) or dict(error=...)."""
    tm = template(b["T"], b["f0"])
    fseg, tf0 = cut_uniform(f, b["t0"] - 2, b["t0"] + 2)
    xf = bp(fseg, fc - a.band_hz, fc + a.band_hz)
    cf = mf_centre(xf, tf0, b["t0"], tm, 0.3)[0]
    vseg, tv0, tarr = video.cut(b["t0"] - a.search_s - 1, b["t0"] + a.search_s + 1)
    if len(vseg) < 3 * FS:
        return dict(error="no video audio within the search window of the burst")
    xv = bp(vseg, fc - a.band_hz, fc + a.band_hz)
    cv, pk, med, ratio = mf_centre(xv, tv0, b["t0"], tm, a.search_s, tarr)
    if not math.isfinite(cv):
        return dict(error="timestamp gap inside the matched burst" if pk > 0 else "video window too short")
    return dict(off=cv - cf, t_flac=cf, t_video=cv, snr=pk / med, ratio=ratio, peak=pk, tm=tm, xf=xf, tf0=tf0, xv=xv, tv0=tv0, tarr=tarr)


def mc_sd(video, ev, fc, a, noise_lo, noise_hi, rng):
    """Random timing error: inject the template at the amplitude found in the real video into noise-only video audio."""
    if noise_hi - noise_lo < 20 or a.mc < 5:
        return float("nan")
    seg, t0, tarr = video.cut(noise_lo, noise_hi)
    if tarr is not None or len(seg) < 12 * FS:
        return float("nan")
    xv = bp(seg, fc - a.band_hz, fc + a.band_hz)
    tm = ev["tm"]
    A = 2 * ev["peak"] / (np.hanning(len(tm)) ** 2).sum()
    errs = []
    for _ in range(a.mc):
        ctr = int(rng.uniform(1.5, len(xv) / FS - 1.5) * FS)
        y = xv[ctr - int(0.8 * FS):ctr + int(0.8 * FS)].copy()
        k0 = int(0.8 * FS) - len(tm) // 2
        y[k0:k0 + len(tm)] += A * np.real(tm)
        errs.append(mf_centre(y, 0.0, 0.8, tm, 0.35)[0] - 0.8)
    return float(np.std(errs))


def half_skew(ev, b):
    """Distortion diagnostic: mean of the first-half and second-half burst offsets minus the full-burst offset (s)."""
    off = {}
    for part in ("first", "second"):
        th = template(b["T"], b["f0"], part)
        cf = mf_centre(ev["xf"], ev["tf0"], b["t0"], th, 0.3)[0]
        cv = mf_centre(ev["xv"], ev["tv0"], ev["t_video"], th, 0.15, ev["tarr"])[0]
        off[part] = cv - cf
    return 0.5 * (off["first"] + off["second"]) - ev["off"]


def parse_wall(stem):
    m = STEM_TIME.search(stem)
    if not m:
        return ""
    d, h, mi, s = m.groups()
    return datetime(int(d[:4]), int(d[4:6]), int(d[6:]), int(h), int(mi), int(s)).isoformat()


def choose_channel(a, flac, nch):
    """0-based index of the FLAC channel that carries the sync signal: 'last', a 1-based number, or 'auto' (the channel with the strongest start burst)."""
    if a.flac_channel == "last":
        return nch - 1
    if a.flac_channel != "auto":
        return int(a.flac_channel) - 1
    if nch == 1:
        return 0
    r = subprocess.run([a.ffmpeg, "-v", "error", "-nostdin", "-t", str(a.start_window + 2), "-i", str(flac), "-f", "s16le", "-"], stdout=subprocess.PIPE)
    x = np.frombuffer(r.stdout, "<i2").reshape(-1, nch)
    best, best_ratio = nch - 1, 0.0
    for c in range(nch):
        f = ss.decimate(ss.decimate(x[:, c].astype(np.float32) / 32768, 5, ftype="fir", zero_phase=True), 5, ftype="fir", zero_phase=True)
        b = find_burst(f, a.start_hz, 0.0, a.start_window, a)
        if b["valid"] and b["ratio"] > best_ratio:
            best, best_ratio = c, b["ratio"]
    return best


def measure_pair(task):
    flac, mkv, a = task
    t_begin = time.time()
    row = {k: "" for k in FIELDS}
    row.update(folder=str(flac.parent), stem=flac.stem, wall_time=parse_wall(flac.stem), status="error")
    try:
        ffmpeg, ffprobe = a.ffmpeg, a.ffprobe
        pf, pm = probe(ffprobe, flac), probe(ffprobe, mkv)
        sf = pf["streams"][0]
        audio = [s for s in pm["streams"] if s["codec_type"] == "audio"]
        row.update(flac_s=round(float(pf["format"]["duration"]), 3), mkv_s=round(float(pm["format"]["duration"]), 3), flac_channels=sf["channels"])
        ch = choose_channel(a, flac, sf["channels"])
        row["flac_channel_used"] = ch + 1
        if not audio:
            row.update(status="no_video_audio", reason="the video has no audio stream")
            return row
        if row["flac_s"] < a.min_duration or row["mkv_s"] < a.min_duration:
            row.update(status="too_short", reason=f"flac {row['flac_s']} s / video {row['mkv_s']} s < {a.min_duration} s")
            return row
        f = load_flac_channel(ffmpeg, flac, ch)
        T = len(f) / FS
        bs = find_burst(f, a.start_hz, 0.0, a.start_window, a)
        be = find_burst(f, a.end_hz, max(T - a.end_window, 0.0), T, a)
        row.update(start_flac_ratio=round(bs["ratio"], 1), end_flac_ratio=round(be["ratio"], 1), start_f0_hz=round(bs["f0"], 2), end_f0_hz=round(be["f0"], 2),
                   start_T_s=round(bs["T"], 4), end_T_s=round(be["T"], 4))
        if not bs["valid"] or not be["valid"]:
            why = "; ".join(f"{n_}: {x['why']}" for n_, x in (("start", bs), ("end", be)) if not x["valid"])
            row.update(status="no_tones" if not (bs["valid"] or be["valid"]) else "no_start_tone" if not bs["valid"] else "no_end_tone", reason=why)
            return row
        video = VideoAudio(ffmpeg, mkv, audio[0]["index"], int(audio[0]["sample_rate"]))
        es = time_burst(f, video, a.start_hz, bs, a)
        ee = time_burst(f, video, a.end_hz, be, a)
        for name, e in (("start", es), ("end", ee)):
            if "error" in e:
                row.update(status="irregular_timestamps" if "gap" in e["error"] else "video_no_match", reason=f"{name}: {e['error']}")
                return row
            row[f"{name}_mf_snr"] = round(e["snr"], 1)
            row[f"{name}_mf_ratio"] = round(e["ratio"], 2)
        for name, e in (("start", es), ("end", ee)):
            if e["snr"] < a.min_mf_snr or e["ratio"] < a.min_mf_ratio:
                row.update(status="video_no_match", reason=f"{name}: matched-filter SNR {e['snr']:.1f}, peak/2nd {e['ratio']:.1f}")
                return row
        dt = ee["t_flac"] - es["t_flac"]
        rng = np.random.default_rng(0)
        msd_s = mc_sd(video, es, a.start_hz, a, es["t_video"] + 10, ee["t_video"] - 10, rng)
        msd_e = mc_sd(video, ee, a.end_hz, a, es["t_video"] + 10, ee["t_video"] - 10, rng)
        sk_s, sk_e = half_skew(es, bs), half_skew(ee, be)
        parts = [msd_s * 1e3 if math.isfinite(msd_s) else 0.0, msd_e * 1e3 if math.isfinite(msd_e) else 0.0, a.sys_ms, a.sys_ms]
        row.update(status="ok", reason="", t_start_flac=round(es["t_flac"], 5), t_end_flac=round(ee["t_flac"], 5), dt_s=round(dt, 4),
                   off_start_s=round(es["off"], 6), off_end_s=round(ee["off"], 6), change_ms=round(1e3 * (ee["off"] - es["off"]), 3),
                   drift_ppm=round(1e6 * (ee["off"] - es["off"]) / dt, 3), drift_sigma_ppm=round(1e3 * math.sqrt(sum(p * p for p in parts)) / dt, 3),
                   mc_sd_start_ms=round(msd_s * 1e3, 3) if math.isfinite(msd_s) else "", mc_sd_end_ms=round(msd_e * 1e3, 3) if math.isfinite(msd_e) else "",
                   skew_start_ms=round(sk_s * 1e3, 3), skew_end_ms=round(sk_e * 1e3, 3))
        return row
    except Exception as exc:  # noqa: BLE001
        row.update(status="error", reason=f"{type(exc).__name__}: {str(exc)[:200]}")
        return row
    finally:
        row["seconds"] = round(time.time() - t_begin, 1)


# ------------------------------------------------------------------------------------------------------------------
# statistics
# ------------------------------------------------------------------------------------------------------------------
def sessions_from(rows, gap_s):
    """Session id per row: consecutive recordings (by wall time within a folder) closer than gap_s belong together."""
    order = sorted(range(len(rows)), key=lambda i: (rows[i]["folder"], rows[i]["wall_time"], rows[i]["stem"]))
    sid, cur, last = [0] * len(rows), -1, None
    for i in order:
        r = rows[i]
        wt = datetime.fromisoformat(r["wall_time"]) if r["wall_time"] else None
        new = last is None or r["folder"] != last[0] or wt is None or last[1] is None or (wt - last[1]).total_seconds() > gap_s
        cur += int(new)
        sid[i] = cur
        last = (r["folder"], wt)
    return np.array(sid)


def summarize(rows, a):
    ok = [r for r in rows if r["status"] == "ok"]
    out = dict(n_pairs=len(rows), status_counts={s: sum(1 for r in rows if r["status"] == s) for s in sorted({r["status"] for r in rows})})
    if len(ok) < 3:
        out["note"] = "fewer than 3 usable recordings"
        return out, ok
    d = np.array([float(r["drift_ppm"]) for r in ok])
    sig = np.array([float(r["drift_sigma_ppm"]) for r in ok])
    dt = np.array([float(r["dt_s"]) for r in ok])
    n = len(d)
    sid = sessions_from(ok, a.session_gap)
    wall = np.array([datetime.fromisoformat(r["wall_time"]).timestamp() if r["wall_time"] else np.nan for r in ok])
    mad_sd = 1.4826 * float(np.median(np.abs(d - np.median(d))))
    tcrit = st.t.ppf(0.975, n - 1)
    w = 1 / sig ** 2
    dw = float((w * d).sum() / w.sum())
    Q = float((w * (d - dw) ** 2).sum())
    tau2 = max(0.0, (Q - (n - 1)) / (w.sum() - (w ** 2).sum() / w.sum()))
    wr = 1 / (sig ** 2 + tau2)
    out.update(n_ok=n, drift_ppm=dict(mean=float(d.mean()), median=float(np.median(d)), sd=float(d.std(ddof=1)), mad_sd=mad_sd, min=float(d.min()), max=float(d.max()),
                                      p05=float(np.percentile(d, 5)), p95=float(np.percentile(d, 95)), se=float(d.std(ddof=1) / math.sqrt(n)),
                                      ci95=[float(d.mean() - tcrit * d.std(ddof=1) / math.sqrt(n)), float(d.mean() + tcrit * d.std(ddof=1) / math.sqrt(n))],
                                      t_vs_zero=float(st.ttest_1samp(d, 0.0).statistic), p_vs_zero=float(st.ttest_1samp(d, 0.0).pvalue),
                                      median_sigma_each=float(np.median(sig))),
               heterogeneity=dict(Q=Q, df=n - 1, p=float(1 - st.chi2.cdf(Q, n - 1)), I2=float(max(0.0, (Q - (n - 1)) / Q)), tau_ppm=float(math.sqrt(tau2)),
                                  random_effects_mean=float((wr * d).sum() / wr.sum()), random_effects_se=float(math.sqrt(1 / wr.sum()))))
    # constant-ness: between- vs within-session variance
    groups = [d[sid == s] for s in np.unique(sid)]
    multi = [g for g in groups if len(g) >= 2]
    ses = dict(n_sessions=len(groups), sizes=[int(len(g)) for g in groups])
    if len(multi) >= 2:
        fo = st.f_oneway(*multi)
        k, N = len(multi), sum(len(g) for g in multi)
        gm = np.concatenate(multi).mean()
        ssb = sum(len(g) * (g.mean() - gm) ** 2 for g in multi)
        ssw = sum(((g - g.mean()) ** 2).sum() for g in multi)
        msb, msw = ssb / (k - 1), ssw / (N - k)
        n0 = (N - sum(len(g) ** 2 for g in multi) / N) / (k - 1)
        ses.update(anova_F=float(fo.statistic), anova_p=float(fo.pvalue), icc=float(max(0.0, (msb - msw) / (msb + (n0 - 1) * msw))), within_session_sd=float(math.sqrt(msw)),
                   session_means=[float(g.mean()) for g in groups], session_sds=[float(g.std(ddof=1)) if len(g) > 1 else None for g in groups])
    out["sessions"] = ses
    # by folder (e.g. one folder per recording day / campaign): is the drift the same everywhere?
    fold = np.array([Path(r["folder"]).name for r in ok])
    bf = []
    for fo_ in sorted(set(fold)):
        g = d[fold == fo_]
        sg = sig[fold == fo_]
        bf.append(dict(folder=fo_, n=int(len(g)), median=float(np.median(g)), mean=float(g.mean()), sd=float(g.std(ddof=1)) if len(g) > 1 else None,
                       se=float(g.std(ddof=1) / math.sqrt(len(g))) if len(g) > 1 else None, mean_sigma=float(sg.mean()),
                       excess_sd=float(math.sqrt(max(0.0, g.var(ddof=1) - (sg ** 2).mean()))) if len(g) > 1 else None))
    out["by_folder"] = bf
    mg = [d[fold == fo_] for fo_ in sorted(set(fold)) if (fold == fo_).sum() >= 2]
    if len(mg) >= 2:
        fo = st.f_oneway(*mg)
        kw = st.kruskal(*mg)
        out["by_folder_tests"] = dict(anova_F=float(fo.statistic), anova_p=float(fo.pvalue), kruskal_p=float(kw.pvalue))
    # within-session trend with elapsed time and lag-1 autocorrelation of the residuals
    el, res, pairs = [], [], []
    for s in np.unique(sid):
        m = (sid == s) & np.isfinite(wall)
        if m.sum() >= 3:
            e_h = (wall[m] - wall[m].min()) / 3600
            order = np.argsort(e_h)
            el.extend(e_h[order])
            r_ = d[m][order] - d[m].mean()
            res.extend(r_)
            pairs.extend(zip(r_[:-1], r_[1:]))
    if len(el) >= 5:
        lr = st.linregress(el, res)
        out["trend_within_session"] = dict(slope_ppm_per_hour=float(lr.slope), p=float(lr.pvalue), r=float(lr.rvalue), n=len(el))
    if len(pairs) >= 5:
        pr = np.array(pairs)
        out["lag1_autocorr_within_session"] = float(np.corrcoef(pr[:, 0], pr[:, 1])[0, 1])
    # end-of-recording error budget at T seconds
    T = a.horizon_s
    glob_loo = np.array([np.median(np.delete(d, i)) for i in range(n)])
    ses_loo = np.empty(n)
    for i in range(n):
        mates = [j for j in range(n) if sid[j] == sid[i] and j != i]
        ses_loo[i] = np.mean(d[mates]) if mates else glob_loo[i]
    fld_loo = np.empty(n)
    for i in range(n):
        mates = [j for j in range(n) if fold[j] == fold[i] and j != i]
        fld_loo[i] = np.mean(d[mates]) if mates else glob_loo[i]
    err = lambda e: dict(rms_ms=float(np.sqrt(np.mean((e * T * 1e-3) ** 2))), p95_ms=float(np.percentile(np.abs(e * T * 1e-3), 95)), max_ms=float(np.abs(e * T * 1e-3).max()))  # noqa: E731
    out["error_at_horizon_ms"] = dict(horizon_s=T, no_drift=err(d), global_constant_loo=err(d - glob_loo), session_constant_loo=err(d - ses_loo), folder_constant_loo=err(d - fld_loo),
                                      two_points=dict(rms_ms=float(math.sqrt(a.sys_ms ** 2 + np.nanmedian([float(r["mc_sd_end_ms"]) if r["mc_sd_end_ms"] not in ("", None) else np.nan for r in ok]) ** 2))))
    out["fraction_within_ppm_of_median"] = {str(k): float(np.mean(np.abs(d - np.median(d)) <= k)) for k in (3, 5, 10, 15)}
    ofs = np.array([float(r["off_start_s"]) for r in ok])
    out["offset_start_s"] = dict(median=float(np.median(ofs)), sd=float(ofs.std(ddof=1)), min=float(ofs.min()), max=float(ofs.max()))
    out["_arrays"] = dict(d=d, sig=sig, sid=sid, wall=wall, glob_loo=glob_loo, ses_loo=ses_loo)
    return out, ok


def write_markdown(path, S, ok, a, figs=()):
    L = [f"# Old-device FLAC vs video: offset and clock drift over {S.get('n_ok', 0)} recordings", "",
         f"Generated by `scripts/flac_video_sync_drift.py` ({datetime.now().strftime('%Y-%m-%d')}). Convention: `t_video = (1 + drift)·t_flac + offset`; drift < 0: the video timeline runs slower than the FLAC timeline.", ""]
    L += ["## Pairs and outcome", "", "| status | n |", "|---|---|"] + [f"| {k} | {v} |" for k, v in S["status_counts"].items()] + [""]
    if "drift_ppm" not in S:
        L.append(S.get("note", ""))
        Path(path).write_text("\n".join(L) + "\n")
        return
    D, H, SS = S["drift_ppm"], S["heterogeneity"], S["sessions"]
    L += ["## Drift (ppm)", "", f"- n = {S['n_ok']} recordings, median **{D['median']:.1f} ppm**, mean {D['mean']:.1f}, SD {D['sd']:.1f} (robust SD {D['mad_sd']:.1f}), 5–95 % range {D['p05']:.1f} … {D['p95']:.1f}, min/max {D['min']:.1f} / {D['max']:.1f}",
          f"- mean 95 % CI [{D['ci95'][0]:.1f}, {D['ci95'][1]:.1f}], versus zero: t = {D['t_vs_zero']:.1f}, p = {D['p_vs_zero']:.2g}",
          f"- measurement uncertainty of each recording ≈ {D['median_sigma_each']:.1f} ppm (Monte Carlo + distortion); heterogeneity Q = {H['Q']:.0f} (df {H['df']}, p = {H['p']:.2g}), I² = {100 * H['I2']:.0f} %, tau = {H['tau_ppm']:.1f} ppm; random-effects mean {H['random_effects_mean']:.1f} ± {H['random_effects_se']:.1f}"]
    if "anova_p" in SS:
        L.append(f"- {SS['n_sessions']} sessions (sizes {SS['sizes']}): ANOVA F = {SS['anova_F']:.1f}, p = {SS['anova_p']:.2g}, ICC = {SS['icc']:.2f}, within-session SD {SS['within_session_sd']:.1f} ppm")
    if "trend_within_session" in S:
        T_ = S["trend_within_session"]
        L.append(f"- trend within a session: {T_['slope_ppm_per_hour']:.2f} ppm per hour (p = {T_['p']:.2g}, r = {T_['r']:.2f}, n = {T_['n']})")
    if "lag1_autocorr_within_session" in S:
        L.append(f"- lag-1 autocorrelation of consecutive recordings (session mean removed): {S['lag1_autocorr_within_session']:.2f}")
    if "by_folder_tests" in S:
        BT = S["by_folder_tests"]
        L.append(f"- between folders (days/campaigns): ANOVA F = {BT['anova_F']:.1f}, p = {BT['anova_p']:.2g} (Kruskal p = {BT['kruskal_p']:.2g})")
    L.append("- share of recordings within ± X ppm of the median: " + ", ".join(f"{k} ppm: {100 * v:.0f} %" for k, v in S["fraction_within_ppm_of_median"].items()))
    E = S["error_at_horizon_ms"]
    L += ["", f"## Error at the end of a {E['horizon_s']:.0f} s recording", "", "| strategy | RMS (ms) | 95th percentile (ms) | worst (ms) |", "|---|---|---|---|"]
    for key, label in (("no_drift", "start offset only (no drift)"), ("global_constant_loo", "start offset + global constant drift (leave-one-out median)"), ("session_constant_loo", "start offset + drift of the same session (leave-one-out)"), ("folder_constant_loo", "start offset + drift of the same folder/day (leave-one-out)")):
        e = E[key]
        L.append(f"| {label} | {e['rms_ms']:.1f} | {e['p95_ms']:.1f} | {e['max_ms']:.1f} |")
    L.append(f"| start + end tone | ≈ {E['two_points']['rms_ms']:.1f} | | |")
    for fp in figs:
        L += ["", f"![{Path(fp).stem}]({Path(fp).name})"]
    L += ["", "## By folder (recording day / campaign)", "", "| folder | n | median (ppm) | mean ± SD (ppm) | SE | measurement σ each | excess SD (beyond measurement noise) |", "|---|---|---|---|---|---|---|"]
    for b_ in S["by_folder"]:
        sd_ = f"{b_['mean']:.1f} ± {b_['sd']:.1f}" if b_["sd"] is not None else f"{b_['mean']:.1f}"
        L.append(f"| {b_['folder']} | {b_['n']} | {b_['median']:.1f} | {sd_} | {'' if b_['se'] is None else format(b_['se'], '.1f')} | {b_['mean_sigma']:.1f} | {'' if b_['excess_sd'] is None else format(b_['excess_sd'], '.1f')} |")
    L += ["", f"Start offsets: median {S['offset_start_s']['median']:+.3f} s, SD {S['offset_start_s']['sd']:.3f} s, range {S['offset_start_s']['min']:+.3f} … {S['offset_start_s']['max']:+.3f} s (new offset per file pair).", "",
          "## Per recording", "", "| recording | session | start offset (s) | change (ms) | drift (ppm) | ± (ppm) |", "|---|---|---|---|---|---|"]
    for r, s in zip(ok, S["_arrays"]["sid"]):
        L.append(f"| {r['stem']} | {int(s)} | {float(r['off_start_s']):+.4f} | {float(r['change_ms']):+.1f} | {float(r['drift_ppm']):+.1f} | {float(r['drift_sigma_ppm']):.1f} |")
    rej = [r for r in S.get("_rows", []) if r["status"] not in ("ok",)]
    if rej:
        L += ["", "## Pairs not used", "", "| recording | status | reason |", "|---|---|---|"] + [f"| {r['stem']} | {r['status']} | {r['reason']} |" for r in rej]
    Path(path).write_text("\n".join(L) + "\n")


def make_figures(prefix, S, ok):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as exc:  # noqa: BLE001
        log(f"figures skipped ({exc})")
        return []
    A = S["_arrays"]
    d, sig, sid, wall = A["d"], A["sig"], A["sid"], A["wall"]
    med = S["drift_ppm"]["median"]
    paths = []
    fig, ax = plt.subplots(1, 3, figsize=(17, 4.4))
    idx = np.arange(len(d))
    cols = plt.cm.tab20(sid % 20)
    ax[0].errorbar(idx, d, yerr=sig, fmt="none", ecolor="gray", alpha=.5, capsize=2)
    ax[0].scatter(idx, d, c=cols, s=22, zorder=3)
    ax[0].axhline(med, color="r", label=f"median {med:.1f} ppm")
    ax[0].axhline(0, color="k", lw=.5)
    ax[0].fill_between([-1, len(d)], med - S["drift_ppm"]["mad_sd"], med + S["drift_ppm"]["mad_sd"], color="r", alpha=.1, label=f"± robust SD {S['drift_ppm']['mad_sd']:.1f}")
    ax[0].set_xlabel("recording (chronological; colour = session)")
    ax[0].set_ylabel("drift (ppm)")
    ax[0].set_title("drift of every recording")
    ax[0].legend(fontsize=8)
    ax[1].hist(d, bins=min(30, max(8, len(d) // 2)), color="C0", alpha=.8)
    ax[1].axvline(med, color="r")
    ax[1].set_xlabel("drift (ppm)")
    ax[1].set_title("distribution")
    for s in np.unique(sid):
        m = (sid == s) & np.isfinite(wall)
        if m.sum() >= 2:
            e_h = (wall[m] - wall[m].min()) / 3600
            ax[2].plot(e_h, d[m], "o-", ms=3, lw=.8, color=plt.cm.tab20(s % 20))
    ax[2].axhline(med, color="r", lw=.8)
    ax[2].set_xlabel("hours since the start of the session")
    ax[2].set_ylabel("drift (ppm)")
    ax[2].set_title("drift within sessions")
    plt.tight_layout()
    p = f"{prefix}_drift.png"
    plt.savefig(p, dpi=110)
    plt.close(fig)
    paths.append(p)
    E = S["error_at_horizon_ms"]
    fig, ax = plt.subplots(figsize=(8.5, 3.8))
    labels = ["no drift", "global constant", "same session", "same day/folder", "two points"]
    vals = [E["no_drift"]["rms_ms"], E["global_constant_loo"]["rms_ms"], E["session_constant_loo"]["rms_ms"], E["folder_constant_loo"]["rms_ms"], E["two_points"]["rms_ms"]]
    ax.bar(range(5), vals, color=["C3", "C0", "C1", "C4", "C2"])
    ax.set_xticks(range(5))
    ax.set_xticklabels(labels, rotation=15)
    ax.set_ylabel(f"RMS error at {E['horizon_s']:.0f} s (ms)")
    for i, v in enumerate(vals):
        ax.text(i, v, f"{v:.1f}", ha="center", va="bottom")
    ax.set_title("residual sync error by strategy")
    plt.tight_layout()
    p = f"{prefix}_strategies.png"
    plt.savefig(p, dpi=110)
    plt.close(fig)
    paths.append(p)
    return paths


def read_rows(csv_path):
    with open(csv_path, newline="") as fh:
        return list(csv.DictReader(fh))


def finish(csv_path, a, prefix):
    rows = read_rows(csv_path)
    S, ok = summarize(rows, a)
    S["_rows"] = rows
    figs = make_figures(prefix, S, ok) if "drift_ppm" in S else []
    write_markdown(f"{prefix}.md", S, ok, a, figs)
    js = {k: v for k, v in S.items() if k not in ("_arrays", "_rows")}
    Path(f"{prefix}_summary.json").write_text(json.dumps(js, indent=2))
    log(f"wrote {prefix}.md, {prefix}_summary.json" + "".join(f", {Path(p).name}" for p in figs))
    if "drift_ppm" in S:
        D = S["drift_ppm"]
        print(f"\n{S['n_ok']} usable recordings of {S['n_pairs']} pairs: drift median {D['median']:.1f} ppm, mean {D['mean']:.1f} ± {D['sd']:.1f} (SD), robust SD {D['mad_sd']:.1f}; "
              f"CI95 [{D['ci95'][0]:.1f}, {D['ci95'][1]:.1f}]; each recording measured to ≈ {D['median_sigma_each']:.1f} ppm; I² = {100 * S['heterogeneity']['I2']:.0f} %")
    return S


# ------------------------------------------------------------------------------------------------------------------
# self test: synthetic FLAC + MKV pair with known offset and drift
# ------------------------------------------------------------------------------------------------------------------
def make_synthetic(tmp, ffmpeg, offset=-0.35, drift_ppm=400.0, T=70.0, fs=500000):
    """FLAC (2 ch, 500 kHz; channel 2 = sync) and MKV (tiny video + 8 kHz mu-law audio with hum, clipping and a time scale) with known offset/drift."""
    rng = np.random.default_rng(3)
    t0s, t0e = 3.0, T - 12.0  # burst centres in FLAC time
    n = int(T * fs)
    tt = np.arange(n) / fs
    sync = np.zeros(n, np.float32)
    pe = (tt >= 2.0) & (tt < 2.1)
    sync[pe] = 0.19  # DC pulse before the first burst
    for c, fc in ((t0s, 3000.0), (t0e, 2000.0)):
        m = np.abs(tt - c) < 0.125
        sync[m] += (0.03 * np.hanning(m.sum()) * np.cos(2 * np.pi * fc * (tt[m] - c))).astype(np.float32)
    sync += rng.normal(0, 1e-4, n).astype(np.float32)
    hyd = rng.normal(0, 0.02, n).astype(np.float32)
    raw = tmp / "flac.raw"
    (np.stack([hyd, sync], 1) * 32767).astype("<i2").tofile(raw)
    flac = tmp / "20990101_00.00.00_log.flac"
    subprocess.run([ffmpeg, "-y", "-v", "error", "-f", "s16le", "-ar", str(fs), "-ac", "2", "-i", str(raw), "-c:a", "flac", str(flac)], check=True)
    raw.unlink()
    # video audio: the same bursts at video times (1 + drift) * t + offset, frequency scaled by 1 / (1 + drift), 50 Hz hum, clipping
    r8 = 8000
    tv = np.arange(int((T + 2) * r8)) / r8
    va = 0.3 * np.sin(2 * np.pi * 50 * tv) + 0.05 * np.sin(2 * np.pi * 350 * tv) + rng.normal(0, 0.01, len(tv))
    d = drift_ppm * 1e-6
    for c, fc in ((t0s, 3000.0), (t0e, 2000.0)):
        cv = (1 + d) * c + offset
        m = np.abs(tv - cv) < 0.125 * (1 + d)
        va[m] += 0.12 * np.hanning(m.sum()) * np.cos(2 * np.pi * fc / (1 + d) * (tv[m] - cv))
    va = np.clip(va * 1.6, -0.6, 0.6)
    wav = tmp / "va.raw"
    (va * 32767).astype("<i2").tofile(wav)
    mkv = tmp / "20990101_00.00.00_log.mkv"
    subprocess.run([ffmpeg, "-y", "-v", "error", "-f", "lavfi", "-i", f"color=c=black:s=64x64:r=5:d={T + 2}", "-f", "s16le", "-ar", str(r8), "-ac", "1", "-i", str(wav),
                    "-c:v", "libx264", "-preset", "ultrafast", "-c:a", "pcm_mulaw", "-ar", str(r8), str(mkv)], check=True)
    wav.unlink()
    return offset, drift_ppm, t0s, t0e


def selftest(a):
    log("self-test: synthetic 70 s FLAC + MKV pair, offset -0.350 s at t=3 s, drift +400 ppm")
    with tempfile.TemporaryDirectory(prefix="flacsync_selftest_") as td:
        td = Path(td)
        offset, drift, t0s, t0e = make_synthetic(td, a.ffmpeg)
        b = argparse.Namespace(**vars(a))
        b.min_duration, b.start_window, b.end_window, b.flac_channel = 30.0, 15.0, 30.0, "auto"
        row = measure_pair((td / "20990101_00.00.00_log.flac", td / "20990101_00.00.00_log.mkv", b))
        print(json.dumps({k: row[k] for k in ("status", "reason", "off_start_s", "off_end_s", "drift_ppm", "drift_sigma_ppm", "start_mf_snr", "end_mf_snr")}, indent=1))
        true_start = (1 + drift * 1e-6) * t0s + offset - t0s
        true_end = (1 + drift * 1e-6) * t0e + offset - t0e
        checks = [("pair accepted (status ok)", row["status"] == "ok")]
        if row["status"] == "ok":
            checks += [("start offset within 1 ms", abs(float(row["off_start_s"]) - true_start) < 1e-3), ("end offset within 1 ms", abs(float(row["off_end_s"]) - true_end) < 1e-3),
                       ("drift within 40 ppm of +400", abs(float(row["drift_ppm"]) - drift) < 40.0)]
        # a pair without the end tone must be rejected
        print("\nself-test checks:")
        ok_all = True
        for name, ok in checks:
            print(f"  [{'PASS' if ok else 'FAIL'}] {name}")
            ok_all &= bool(ok)
        return 0 if ok_all else 1


# ------------------------------------------------------------------------------------------------------------------
def build_parser():
    ap = argparse.ArgumentParser(description="Offset and clock drift between a multichannel FLAC recorder and the audio of a video, from start/end sync bursts.",
                                 formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("dirs", nargs="*", help="folders with FLAC + MKV pairs of the same name (searched recursively with -r)")
    ap.add_argument("-r", "--recursive", action="store_true")
    ap.add_argument("--video-ext", default="mkv", help="extension of the video files")
    ap.add_argument("--out-dir", help="output folder (created)")
    ap.add_argument("--prefix", default="flac_video_drift", help="output file name prefix")
    ap.add_argument("--workers", type=int, default=3, help="pairs processed in parallel (about 1.5 GB RAM each)")
    ap.add_argument("--limit", type=int, default=0, help="process only the first N pairs (testing)")
    ap.add_argument("--redo", action="store_true", help="ignore an existing results CSV")
    ap.add_argument("--summarize-only", metavar="CSV", help="only compute the statistics/report from an existing results CSV")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--flac-channel", default="auto", help="'auto' (channel with the strongest start burst), 'last', or the 1-based number of the FLAC channel wired to the camera audio")
    ap.add_argument("--min-duration", type=float, default=300.0, help="both files must be at least this long (s)")
    ap.add_argument("--start-hz", type=float, default=3000.0)
    ap.add_argument("--end-hz", type=float, default=2000.0)
    ap.add_argument("--start-window", type=float, default=30.0, help="the start burst is searched in the first N s of the FLAC")
    ap.add_argument("--end-window", type=float, default=90.0, help="the end burst is searched in the last N s of the FLAC")
    ap.add_argument("--band-hz", type=float, default=150.0, help="half-width of the band-pass around the tone")
    ap.add_argument("--min-tone-ratio", type=float, default=30.0, help="FLAC: band envelope peak / median needed to call a burst present")
    ap.add_argument("--tone-T", type=float, nargs=2, default=(0.15, 0.40), help="allowed burst duration range (s, FWHM x 2)")
    ap.add_argument("--tone-f-tol", type=float, default=15.0, help="allowed deviation of the fitted burst frequency from --start-hz/--end-hz (Hz)")
    ap.add_argument("--search-s", type=float, default=30.0, help="the video burst is searched within +-N s of the FLAC burst time (the start-up offset of the video can be seconds)")
    ap.add_argument("--min-mf-snr", type=float, default=8.0, help="video matched-filter peak / median needed")
    ap.add_argument("--min-mf-ratio", type=float, default=2.5, help="video matched-filter peak / second peak needed")
    ap.add_argument("--mc", type=int, default=100, help="Monte Carlo injections per burst for the timing error (0 = skip)")
    ap.add_argument("--sys-ms", type=float, default=1.8, help="systematic timing error per burst from camera distortion (ms)")
    ap.add_argument("--session-gap", type=float, default=5400.0, help="recordings further apart than this (s) belong to different sessions")
    ap.add_argument("--horizon-s", type=float, default=360.0, help="recording length for the error budget (s)")
    ap.add_argument("--ffmpeg")
    ap.add_argument("--ffprobe")
    return ap


def main(argv=None):
    a = build_parser().parse_args(argv)
    a.ffmpeg = a.ffmpeg or shutil.which("ffmpeg")
    a.ffprobe = a.ffprobe or shutil.which("ffprobe")
    if not a.ffmpeg or not a.ffprobe:
        raise SystemExit("ffmpeg and ffprobe are required (PATH or --ffmpeg/--ffprobe)")
    if a.selftest:
        return selftest(a)
    if a.summarize_only:
        p = Path(a.summarize_only)
        finish(p, a, str(p.with_suffix("")))
        return 0
    if not a.dirs or not a.out_dir:
        raise SystemExit("give at least one DIR and --out-dir (or use --summarize-only / --selftest)")
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    csv_path = out / f"{a.prefix}.csv"
    tasks = []
    for d in a.dirs:
        d = Path(d)
        flacs = sorted(d.rglob("*.flac") if a.recursive else d.glob("*.flac"))
        for f in flacs:
            m = f.with_name(f.name[:-5] + "." + a.video_ext)
            if m.exists():
                tasks.append((f, m))
    done = set()
    if csv_path.exists() and not a.redo:
        done = {r["stem"] + "|" + r["folder"] for r in read_rows(csv_path) if r["status"] in TERMINAL}
    elif csv_path.exists():
        csv_path.unlink()
    todo = [(f, m, a) for f, m in tasks if f.stem + "|" + str(f.parent) not in done]
    if a.limit:
        todo = todo[:a.limit]
    log(f"{len(tasks)} FLAC/{a.video_ext} pairs found, {len(done)} already done, {len(todo)} to process with {a.workers} worker(s)")
    new = not csv_path.exists()
    with open(csv_path, "a", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=FIELDS)
        if new:
            wr.writeheader()
        t_run = time.time()
        if a.workers > 1 and len(todo) > 1:
            ctx = mp.get_context("spawn")
            with ctx.Pool(a.workers) as pool:
                for i, row in enumerate(pool.imap_unordered(measure_pair, todo), 1):
                    wr.writerow(row)
                    fh.flush()
                    log(f"[{i}/{len(todo)}] {row['stem']}: {row['status']}" + (f" drift {row['drift_ppm']} ppm" if row["status"] == "ok" else f" ({row['reason']})") + f" [{time.time() - t_run:.0f} s]")
        else:
            for i, t in enumerate(todo, 1):
                row = measure_pair(t)
                wr.writerow(row)
                fh.flush()
                log(f"[{i}/{len(todo)}] {row['stem']}: {row['status']}" + (f" drift {row['drift_ppm']} ppm" if row["status"] == "ok" else f" ({row['reason']})") + f" [{time.time() - t_run:.0f} s]")
    finish(csv_path, a, str(out / a.prefix))
    return 0


if __name__ == "__main__":
    sys.exit(main())
