#!/usr/bin/env python3
"""Audio/video offset and clock drift of a video file, from audio clicks and the pixels that react to them.

What it does
  1. Finds short loud transients ("clicks") in the audio track and places them on the container timeline through the
     audio packet timestamps (lost packets / timestamp gaps are respected, unlike plain sample counting).
  2. Finds the video pixels whose frame-to-frame change is time-locked to those clicks: event-locked average of the
     normalised |frame difference| over a range of lags, with a null distribution from random control times.
  3. Times the video reaction of every click with sub-frame resolution (centroid of the change over the related
     pixels) and fits  t_video = (1 + drift) * t_audio + offset  with a robust line.

Sign convention (same as docs/calibrate_rig_sync.md): offset = t_video - t_audio of the SAME physical event, so a
positive offset means the picture event shows up later than the sound in the file. drift > 0 means the video
timestamps run faster than the audio timestamps (the offset grows with time).

Outputs (default <video folder>/<stem>_avsync/): avsync_result.json, events.csv, avsync_summary.png, avsync_pixels.png
(full-resolution before/after crops of the related pixels) and a summary on stdout. Long videos are not decoded as a
whole: only short windows around the clicks (plus a few quiet control windows) are decoded.

Usage:
  python3 scripts/av_sync_offset_drift.py VIDEO [--out-dir DIR] [--max-lag 1.0] [--width 480]
  python3 scripts/av_sync_offset_drift.py --selftest

Needs ffmpeg and ffprobe (PATH, or --ffmpeg/--ffprobe), numpy and scipy; matplotlib for the figures (optional).
Precision note: video times are quantised by the frame period, so a single click is good to about +-half a frame;
the offset averages this out over the clicks, and the drift needs clicks spread over a long time. Offsets are measured
on the decoded streams as stored in the file (codec delays such as the ~30 ms MPEG-1 Layer II filterbank delay are
part of the result, not removed).
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import math
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
from scipy import ndimage, signal, stats

SHOWINFO_RE = re.compile(r"pts_time:\s*(-?[0-9.]+(?:e[-+]?[0-9]+)?)")
FPS_FLAGS = {"flags": ["-fps_mode", "passthrough"]}  # replaced by ["-vsync", "0"] on ffmpeg older than 5.1
T0 = time.time()


def log(msg: str) -> None:
    print(f"[{time.time() - T0:6.1f}s] {msg}", file=sys.stderr, flush=True)


# --------------------------------------------------------------------------------------------------------------------
# probing and decoding
# --------------------------------------------------------------------------------------------------------------------
def find_tool(name: str, given: str | None) -> str:
    path = given or shutil.which(name)
    if not path:
        raise SystemExit(f"{name} not found: put it on PATH or pass --{name}")
    return path


def _num(x, default=float("nan")) -> float:
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


def _rate(s) -> float:
    try:
        a, b = str(s).split("/")
        return float(a) / float(b) if float(b) else float("nan")
    except ValueError:
        return _num(s)


def probe_media(ffprobe: str, path: Path, video_sel: int, audio_sel: int) -> dict:
    r = subprocess.run([ffprobe, "-v", "error", "-show_streams", "-show_format", "-of", "json", str(path)],
                       capture_output=True, text=True)
    if r.returncode != 0:
        raise SystemExit(f"ffprobe failed on {path}: {r.stderr.strip()[:300]}")
    j = json.loads(r.stdout)
    streams = j.get("streams", [])
    vids = [s for s in streams if s.get("codec_type") == "video" and not s.get("disposition", {}).get("attached_pic")]
    auds = [s for s in streams if s.get("codec_type") == "audio"]
    if not vids:
        raise SystemExit("no video stream in the file")
    if not auds:
        raise SystemExit("no audio stream in the file")
    v, a = vids[video_sel], auds[audio_sel]
    rot = 0
    for sd in v.get("side_data_list") or []:
        if "rotation" in sd:
            rot = int(round(_num(sd["rotation"], 0)))
    if not rot and "rotate" in (v.get("tags") or {}):
        rot = int(round(_num(v["tags"]["rotate"], 0)))
    w, h = int(v["width"]), int(v["height"])
    if abs(rot) % 180 == 90:  # ffmpeg autorotates, so work with the displayed size
        w, h = h, w
    fmt = j.get("format", {})
    f_start = _num(fmt.get("start_time"), 0.0)
    duration = _num(fmt.get("duration"))
    if not math.isfinite(duration):
        duration = _num(v.get("duration"))
    return dict(
        video_index=int(v["index"]), audio_index=int(a["index"]), width=w, height=h, rotation=rot,
        v_codec=v.get("codec_name"), a_codec=a.get("codec_name"), fps=_rate(v.get("avg_frame_rate")),
        container_start=f_start, v_start=_num(v.get("start_time"), f_start), a_start=_num(a.get("start_time"), f_start),
        sample_rate=int(a["sample_rate"]), channels=int(a.get("channels", 1)), duration=duration,
        format=fmt.get("format_name"), bit_rate=_num(fmt.get("bit_rate")), size_bytes=int(_num(fmt.get("size"), 0)))


ASHOWINFO_RE = re.compile(r"pts_time:\s*(-?[0-9.]+(?:e[-+]?[0-9]+)?).*?nb_samples:\s*([0-9]+)")


def decode_audio(ffmpeg: str, path: Path, stream_index: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Whole audio track as mono int16 at the native rate, plus the container pts (s) and length of every decoded frame
    (ashowinfo: after the decoder has applied any priming-sample skip, so the mapping to time is exact)."""
    r = subprocess.run([ffmpeg, "-hide_banner", "-v", "info", "-nostdin", "-nostats", "-copyts", "-i", str(path), "-map",
                        f"0:{stream_index}", "-vn", "-sn", "-dn", "-af", "ashowinfo", "-ac", "1", "-f", "s16le", "-"],
                       stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if not r.stdout:
        raise SystemExit(f"could not decode the audio: {r.stderr.decode('utf-8', 'replace').strip()[-300:]}")
    rows = ASHOWINFO_RE.findall(r.stderr.decode("utf-8", "replace"))
    pts = np.array([float(a) for a, _ in rows])
    nsamp = np.array([int(b) for _, b in rows], np.int64)
    return np.frombuffer(r.stdout, dtype="<i2"), pts, nsamp


class AudioClock:
    """Maps a decoded sample index to container time through the pts of the decoded audio frames."""

    def __init__(self, pts: np.ndarray, nsamp: np.ndarray, fs: int, n_samples: int, warnings: list[str]):
        self.fs = fs
        self.mode = "frame-pts"
        if len(pts) == 0 or int(nsamp.sum()) != n_samples or not np.isfinite(pts).all():
            self.mode = "sample-count"
            self.starts = np.array([0])
            self.pts = np.array([float(pts[0]) if len(pts) and math.isfinite(pts[0]) else 0.0])
            warnings.append("decoded audio frames could not be matched to timestamps; click times come from sample counting "
                            "(timestamp gaps are NOT corrected)")
        else:
            self.starts = np.concatenate([[0], np.cumsum(nsamp)[:-1]])
            self.pts = pts

    def time(self, idx: int) -> float:
        k = int(np.searchsorted(self.starts, idx, side="right")) - 1
        return float(self.pts[k] + (idx - self.starts[k]) / self.fs)


# --------------------------------------------------------------------------------------------------------------------
# audio click detection
# --------------------------------------------------------------------------------------------------------------------
def detect_clicks(x: np.ndarray, fs: int, clock: AudioClock, ratio_db: float, min_db: float, min_sep: float) -> dict:
    """Short loud transients: peaks of the 2.5 ms block energy that stand out by >= ratio_db from their surroundings."""
    hop = max(1, int(round(0.0025 * fs)))
    nb = x.size // hop
    edb = np.empty(nb, np.float32)
    chunk = 1 << 18
    for i0 in range(0, nb, chunk):
        i1 = min(nb, i0 + chunk)
        seg = x[i0 * hop:i1 * hop].astype(np.float32).reshape(i1 - i0, hop) / 32768.0
        edb[i0:i1] = 10.0 * np.log10(np.mean(seg * seg, axis=1) + 1e-12)
    bt = hop / fs
    peaks, props = signal.find_peaks(edb, height=min_db, distance=max(1, int(min_sep / bt)), prominence=ratio_db,
                                     wlen=max(3, int(1.0 / bt)))
    t, pk_db, prom = [], [], []
    for b, pr in zip(peaks, props["prominences"]):
        s0, s1 = max(0, (int(b) - 1) * hop), min(x.size, (int(b) + 2) * hop)
        seg = np.abs(x[s0:s1].astype(np.int32))
        sp = s0 + int(np.argmax(seg))
        t.append(clock.time(sp))
        pk_db.append(20.0 * math.log10(max(int(seg.max()), 1) / 32768.0))
        prom.append(float(pr))
    order = np.argsort(t)
    return dict(t=np.array(t)[order], peak_dbfs=np.array(pk_db)[order], prominence_db=np.array(prom)[order],
                noise_floor_dbfs=float(np.percentile(edb, 50)))


def cluster_ids(t: np.ndarray, gap: float) -> np.ndarray:
    if len(t) == 0:
        return np.zeros(0, int)
    return np.concatenate([[0], np.cumsum(np.diff(t) > gap)]).astype(int)


def spread_subset(n: int, k: int) -> np.ndarray:
    """k indices spread evenly over range(n)."""
    if n <= k:
        return np.arange(n)
    return np.unique(np.round(np.linspace(0, n - 1, k)).astype(int))


# --------------------------------------------------------------------------------------------------------------------
# video windows
# --------------------------------------------------------------------------------------------------------------------
def merge_windows(wins: list[tuple[float, float]], gap: float) -> list[tuple[float, float]]:
    wins = sorted(wins)
    out = [list(wins[0])]
    for a, b in wins[1:]:
        if a <= out[-1][1] + gap:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return [(a, b) for a, b in out]


def pick_controls(v0: float, v1: float, ev_t: np.ndarray, n: int, length: float, margin: float,
                  rng: np.random.Generator) -> list[tuple[float, float]]:
    out: list[tuple[float, float]] = []
    if v1 - v0 < length + 4:
        return out
    for _ in range(600):
        if len(out) >= n:
            break
        a = rng.uniform(v0 + 2.0, v1 - length - 1.0)
        b = a + length
        if np.any((ev_t > a - margin) & (ev_t < b + margin)):
            continue
        if any(abs(a - c[0]) < length + 1.0 for c in out):
            continue
        out.append((a, b))
    return sorted(out)


def decode_segment(ffmpeg: str, path: Path, vindex: int, t0: float, t1: float, w: int, h: int
                   ) -> tuple[np.ndarray, np.ndarray]:
    """Gray frames (T,h,w) uint8 and their container timestamps for [t0, t1); no frame dropping or duplication."""
    for _ in range(2):
        cmd = [ffmpeg, "-hide_banner", "-v", "info", "-nostdin", "-nostats", "-copyts", "-ss", f"{max(t0, 0.0):.3f}",
               "-t", f"{t1 - max(t0, 0.0):.3f}", "-i", str(path), "-map", f"0:{vindex}", "-an", "-sn", "-dn",
               *FPS_FLAGS["flags"], "-vf", f"scale={w}:{h}:flags=area,format=gray,showinfo", "-f", "rawvideo",
               "-pix_fmt", "gray", "-"]
        r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        err = r.stderr.decode("utf-8", "replace")
        if r.returncode != 0 and "Unrecognized option" in err and FPS_FLAGS["flags"][0] == "-fps_mode":
            FPS_FLAGS["flags"] = ["-vsync", "0"]  # ffmpeg older than 5.1
            continue
        break
    ts = np.array([float(m) for m in SHOWINFO_RE.findall(err)])
    n = len(r.stdout) // (w * h)
    if n == 0:
        return np.zeros((0, h, w), np.uint8), np.zeros(0)
    if len(ts) != n:
        raise RuntimeError(f"window {t0:.1f}-{t1:.1f} s: {n} frames decoded but {len(ts)} timestamps parsed")
    return np.frombuffer(r.stdout, np.uint8, count=n * w * h).reshape(n, h, w), ts


def grab_frame(ffmpeg: str, path: Path, vindex: int, t: float, vf: str):
    """One frame at time t (RGB array) with an optional ffmpeg video filter, or None."""
    import matplotlib.image as mpimg
    cmd = [ffmpeg, "-v", "error", "-nostdin", "-ss", f"{max(t, 0.0):.3f}", "-i", str(path), "-map", f"0:{vindex}",
           "-frames:v", "1", "-vf", vf, "-f", "image2pipe", "-c:v", "png", "-"]
    r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if not r.stdout:
        return None
    return mpimg.imread(io.BytesIO(r.stdout), format="png")


# --------------------------------------------------------------------------------------------------------------------
# stage A: which pixels react to the clicks
# --------------------------------------------------------------------------------------------------------------------
def event_locked(z8, scale, ts, same, k_ev, t_ev, lags, dt_f):
    """A[lag, pixel] = mean over events of the clipped z-scored |frame difference| at (event time + lag)."""
    T, P = z8.shape
    A = np.zeros((len(lags), P), np.float32)
    n_ok = np.zeros(len(lags), int)
    for j, lag in enumerate(lags):
        idx = k_ev + lag
        idc = np.clip(idx, 0, T - 1)
        ok = (idx >= 1) & (idx < T) & same[idc] & (np.abs(ts[idc] - (t_ev + lag * dt_f)) <= 0.6 * dt_f)
        n = int(ok.sum())
        n_ok[j] = n
        if n:
            A[j] = z8[idc[ok]].sum(0, dtype=np.float32) / (n * scale)
    return A, n_ok


def localise(frames, ts, seg_id, ev_t, all_ev_t, dt_f, t_valid_from, args, rng, warnings) -> dict:
    T, H, W = frames.shape
    P = H * W
    flat = frames.reshape(T, P)
    same = np.zeros(T, bool)
    same[1:] = (seg_id[1:] == seg_id[:-1]) & ((ts[1:] - ts[:-1]) < 3.5 * dt_f)
    nl = int(round(args.max_lag / dt_f))
    lags = np.arange(-nl, nl + 1)

    # control frames: far from every click, inside a segment with room for all lags
    es = np.sort(all_ev_t)
    j = np.searchsorted(es, ts)
    dist = np.minimum(np.abs(ts - es[np.clip(j, 0, len(es) - 1)]), np.abs(ts - es[np.clip(j - 1, 0, len(es) - 1)]))
    far = dist > args.max_lag + 0.3
    idxs = np.arange(T)
    first = np.maximum.accumulate(np.where(np.r_[True, seg_id[1:] != seg_id[:-1]], idxs, 0))
    last = np.minimum.accumulate(np.where(np.r_[seg_id[1:] != seg_id[:-1], True], idxs, T)[::-1])[::-1]
    interior = (idxs - first >= nl + 2) & (last - idxs >= nl + 1)
    usable = far & same & (ts > t_valid_from)
    pool = np.where(usable & interior)[0]
    sig_pool = np.where(usable)[0]
    if sig_pool.size < 10:
        raise SystemExit("not enough quiet video frames to calibrate the pixel noise")
    n_ev = len(ev_t)
    if pool.size < max(2 * n_ev, 8):
        warnings.append(f"only {pool.size} control frames: the significance test is unreliable")

    # per-pixel robust noise scale from sampled control frames; z-scores stored as uint8 (zc * scale = 255)
    zc = args.z_clip
    scale = 255.0 / zc
    samp = rng.choice(sig_pool, size=min(600, sig_pool.size), replace=False)
    dsamp = np.abs(flat[samp].astype(np.int16) - flat[samp - 1].astype(np.int16))
    sig = np.maximum(1.4826 * np.median(dsamp, axis=0), 1.0).astype(np.float32)
    inv = (scale / sig).astype(np.float32)
    z8 = np.zeros((T, P), np.uint8)
    for i0 in range(1, T, 128):
        i1 = min(T, i0 + 128)
        d = np.abs(flat[i0:i1].astype(np.int16) - flat[i0 - 1:i1 - 1].astype(np.int16)).astype(np.float32)
        d *= inv
        np.minimum(d, 255.0, out=d)
        z8[i0:i1] = d.astype(np.uint8)
    z8[~same] = 0

    k_ev = np.clip(np.searchsorted(ts, ev_t), 1, T - 1)
    k_prev = k_ev - 1
    k_ev = np.where(np.abs(ts[k_prev] - ev_t) < np.abs(ts[k_ev] - ev_t), k_prev, k_ev)
    A, n_ok = event_locked(z8, scale, ts, same, k_ev, ev_t, lags, dt_f)
    A[n_ok == 0] = 0
    li, pi = np.unravel_index(int(np.argmax(A)), A.shape)
    peak = float(A[li, pi])

    # null: the same statistic for random control times (same number of events)
    cost = n_ev * len(lags) * P
    n_surr = int(min(args.n_surrogates, max(30, 1.5e11 / cost))) if pool.size >= max(2 * n_ev, 8) else 0
    null = []
    for _ in range(n_surr):
        kk = rng.choice(pool, size=n_ev, replace=False)
        As, _ = event_locked(z8, scale, ts, same, kk, ts[kk], lags, dt_f)
        null.append(float(As.max()))
    null = np.array(null)
    p_value = float((1 + np.sum(null >= peak)) / (len(null) + 1)) if len(null) else float("nan")
    null_q99 = float(np.quantile(null, 0.99)) if len(null) else 0.0

    # related pixels: connected region around the peak at the best lag (+-1 frame)
    thr = max(0.5 * peak, null_q99)
    amap = A[max(li - 1, 0):li + 2].max(0).reshape(H, W)
    lab, _ = ndimage.label(amap >= thr, structure=np.ones((3, 3)))
    r0, c0 = divmod(int(pi), W)
    mask = lab == lab[r0, c0] if lab[r0, c0] > 0 else np.zeros((H, W), bool)
    if not mask.any():
        mask[r0, c0] = True
    mask = ndimage.binary_dilation(mask, structure=np.ones((3, 3)))
    if mask.mean() > 0.25:
        warnings.append(f"the related region covers {100 * mask.mean():.0f}% of the frame: a global change (lighting, "
                        "exposure) rather than a local indicator")
    if abs(int(lags[li])) >= nl - 1:
        warnings.append("the best lag sits at the edge of the search range: increase --max-lag")
    return dict(A=A, lags=lags, best_lag=int(lags[li]), best_pixel=(int(r0), int(c0)), peak=peak, null=null,
                p_value=p_value, null_q99=null_q99, mask=mask, amap_max=A.max(0).reshape(H, W), thr=thr,
                n_events_used=int(n_ev), n_control_frames=int(pool.size))


# --------------------------------------------------------------------------------------------------------------------
# stage B: timing of every click in the related pixels
# --------------------------------------------------------------------------------------------------------------------
def mask_series(frames: np.ndarray, ts: np.ndarray, mask: np.ndarray, dt_f: float) -> dict:
    T = frames.shape[0]
    sel = frames.reshape(T, -1)[:, mask.ravel()].astype(np.int16)
    m = np.zeros(T, np.float32)
    if T > 1:
        m[1:] = np.abs(np.diff(sel, axis=0)).mean(1)
    valid = np.zeros(T, bool)
    valid[1:] = (ts[1:] - ts[:-1]) < 3.5 * dt_f
    m[~valid] = 0
    return dict(ts=ts.copy(), M=m, B=sel.mean(1).astype(np.float32), valid=valid)


def time_events(series: dict, ev_t: np.ndarray, lag_s: float, dt_f: float, m0: float, s0: float,
                fixed_h: float | None = None, min_amp: float = 2.0) -> dict:
    """Video time of the reaction to each event: centroid of the mask-averaged |frame diff| near event + lag."""
    ts, M, valid = series["ts"], series["M"], series["valid"]
    n = len(ev_t)
    t_v = np.full(n, np.nan)
    amp = np.zeros(n)
    ok = np.zeros(n, bool)
    pol = np.zeros(n)  # +1: the related pixels get brighter at this click, -1: darker
    Bs = series["B"]
    gaps = np.diff(ev_t)
    for i, te in enumerate(ev_t):
        g = min(gaps[i - 1] if i > 0 else 9e9, gaps[i] if i < n - 1 else 9e9)
        h = fixed_h if fixed_h is not None else float(np.clip(0.45 * g, 4 * dt_f, 0.3))
        c = te + lag_s
        lo, hi = np.searchsorted(ts, [c - h, c + h])
        sel = np.arange(lo, hi)
        sel = sel[valid[sel]]
        if sel.size < 3:
            continue
        k0 = sel[int(np.argmax(M[sel]))]
        amp[i] = M[k0]
        if M[k0] < max(m0 + 8 * s0, min_amp):
            continue
        ks = np.arange(k0 - 2, k0 + 3)
        ks = ks[(ks >= 1) & (ks < len(ts))]
        ks = ks[valid[ks] & (np.abs(ts[ks] - ts[k0]) < 3 * dt_f)]
        w = np.where(M[ks] > m0 + 3 * s0, M[ks] - m0, 0.0)
        if w.sum() <= 0:
            continue
        t_v[i] = float((ts[ks] * w).sum() / w.sum())
        ok[i] = True
        if k0 >= 4 and k0 + 5 <= len(ts):
            pol[i] = float(np.sign(np.median(Bs[k0 + 2:k0 + 5]) - np.median(Bs[k0 - 4:k0 - 1])))
    return dict(t_v=t_v, amp=amp, ok=ok, pol=pol)


# --------------------------------------------------------------------------------------------------------------------
# offset and drift fit
# --------------------------------------------------------------------------------------------------------------------
def _has_both(p: np.ndarray) -> bool:
    return int(np.sum(p > 0)) >= 2 and int(np.sum(p < 0)) >= 2


def _lin_fit(tk, dk, pk, tref, slope: bool, use_pol: bool) -> tuple[float, float, float]:
    """d = c0 + c1 * (t - tref) + h * pol  ->  (c0, c1 or nan, h or 0)."""
    cols = [np.ones(len(tk))]
    if slope:
        cols.append(tk - tref)
    if use_pol:
        cols.append(pk)
    c = np.linalg.lstsq(np.vstack(cols).T, dk, rcond=None)[0]
    c1 = float(c[1]) if slope else float("nan")
    h = float(c[1 + int(slope)]) if use_pol else 0.0
    return float(c[0]), c1, h


def fit_offset_drift(t: np.ndarray, d: np.ndarray, pol: np.ndarray, dt_f: float, rng: np.random.Generator,
                     n_boot: int = 2000) -> dict:
    """Robust fit of  video - audio = offset + drift * (t - tref) + h * polarity.  The polarity term (h = half the
    difference between clicks where the pixels get brighter and where they get darker, e.g. LED on / off) is used when
    both kinds are present; offset is then the midpoint of the two kinds."""
    n = len(t)
    if n < 3:
        raise SystemExit(f"only {n} clicks have a measurable video reaction; need at least 3")
    tref = float(np.mean(t))
    slope_ok = float(np.ptp(t)) >= 5.0
    c0, c1, h = _lin_fit(t, d, pol, tref, slope_ok, _has_both(pol))
    c1 = 0.0 if not math.isfinite(c1) else c1
    keep = np.ones(n, bool)
    for _ in range(8):  # screen outliers (a wrong click/reaction pairing is >> 1 frame off), refit on the rest
        res = d - (c0 + c1 * (t - tref) + h * pol)
        sig = 1.4826 * float(np.median(np.abs(res[keep] - np.median(res[keep]))))
        new = np.abs(res) <= max(4 * sig, 0.75 * dt_f)
        if new.sum() < 3 or np.array_equal(new, keep):
            break
        keep = new
        c0, c1, h = _lin_fit(t[keep], d[keep], pol[keep], tref, slope_ok and float(np.ptp(t[keep])) >= 5.0, _has_both(pol[keep]))
        c1 = 0.0 if not math.isfinite(c1) else c1
    tk, dk, pk = t[keep], d[keep], pol[keep]
    use_pol = _has_both(pk)
    has_slope = slope_ok and float(np.ptp(tk)) >= 5.0
    c0, c1, h = _lin_fit(tk, dk, pk, tref, has_slope, use_pol)
    res = dk - (c0 + (c1 if has_slope else 0.0) * (tk - tref) + h * pk)
    b0, b1, bh = [], [], []
    for ii in rng.integers(0, len(tk), size=(n_boot, len(tk))):
        tb, db, pb = tk[ii], dk[ii], pk[ii]
        if (use_pol and not _has_both(pb)) or (has_slope and np.ptp(tb) <= 0):
            continue
        x0, x1, xh = _lin_fit(tb, db, pb, tref, has_slope, use_pol)
        b0.append(x0)
        b1.append(x1)
        bh.append(xh)
    b0, b1, bh = np.array(b0), np.array(b1), np.array(bh)
    pct = lambda a: [float(np.percentile(a, 2.5)), float(np.percentile(a, 97.5))]  # noqa: E731
    out = dict(n_total=int(n), n_inliers=int(keep.sum()), inlier_mask=keep, t_ref_s=tref, offset_at_tref_s=float(c0),
               offset_at_tref_ci95_s=pct(b0), span_s=float(np.ptp(tk)),
               residual_mad_s=float(1.4826 * np.median(np.abs(res - np.median(res)))), residual_sd_s=float(np.std(res, ddof=1)),
               used_polarity=bool(use_pol), polarity_half_s=float(h),
               n_up=int(np.sum(pk > 0)), n_down=int(np.sum(pk < 0)))
    if use_pol:
        out.update(polarity_up_minus_down_s=2 * h, polarity_up_minus_down_ci95_s=[2 * v for v in pct(bh)],
                   offset_up_s=float(c0 + h), offset_down_s=float(c0 - h))
    else:
        out.update(polarity_up_minus_down_s=float("nan"), polarity_up_minus_down_ci95_s=[float("nan")] * 2,
                   offset_up_s=float("nan"), offset_down_s=float("nan"))
    if has_slope:
        out.update(drift_ppm=c1 * 1e6, drift_ppm_ci95=[v * 1e6 for v in pct(b1)], drift_ms_per_hour=c1 * 3.6e6,
                   offset_at_t0_s=float(c0 - c1 * tref), offset_at_t0_ci95_s=pct(b0 - b1 * tref))
    else:
        out.update(drift_ppm=float("nan"), drift_ppm_ci95=[float("nan")] * 2, drift_ms_per_hour=float("nan"),
                   offset_at_t0_s=float(c0), offset_at_t0_ci95_s=pct(b0))
    return out


def cluster_table(t: np.ndarray, d: np.ndarray, ok: np.ndarray, gap: float, inl: np.ndarray) -> list[dict]:
    rows = []
    cid = cluster_ids(t, gap)
    for c in np.unique(cid):
        m = cid == c
        mo = m & ok & inl
        row = dict(cluster=int(c), t_first_s=float(t[m][0]), t_last_s=float(t[m][-1]), n_events=int(m.sum()),
                   n_measured=int(mo.sum()))
        if mo.sum():
            dm = float(np.median(d[mo]))
            row.update(t_mean_s=float(np.mean(t[mo])), offset_median_s=dm,
                       offset_mad_s=float(1.4826 * np.median(np.abs(d[mo] - dm))))
        rows.append(row)
    return rows


def drift_from_clusters(rows: list[dict], dt_f: float) -> dict | None:
    """Cross-check: weighted line through the per-cluster median offsets."""
    r = [x for x in rows if x["n_measured"] >= 3 and "t_mean_s" in x]
    if len(r) < 2 or max(x["t_mean_s"] for x in r) - min(x["t_mean_s"] for x in r) < 60:
        return None
    tt = np.array([x["t_mean_s"] for x in r])
    dd = np.array([x["offset_median_s"] for x in r])
    w = np.array([x["n_measured"] for x in r], float)
    X = np.vstack([np.ones(len(r)), tt - tt.mean()]).T
    cov = np.linalg.inv(X.T @ (w[:, None] * X))
    beta = cov @ X.T @ (w * dd)
    s2 = (dt_f ** 2) / 12.0  # per-click scatter from the uniform frame quantisation
    if len(r) > 2:
        s2 = max(s2, float(np.sum(w * (dd - X @ beta) ** 2) / (len(r) - 2)))
    return dict(drift_ppm=float(beta[1] * 1e6), drift_ppm_se=float(math.sqrt(cov[1, 1] * s2) * 1e6), n_clusters=len(r))


# --------------------------------------------------------------------------------------------------------------------
# figures
# --------------------------------------------------------------------------------------------------------------------
def _plt():
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        return plt
    except Exception as exc:  # noqa: BLE001
        log(f"figures skipped (matplotlib unavailable: {exc})")
        return None


def make_summary_figure(path: Path, res: dict, ref: np.ndarray, loc: dict, prof: dict, t_a, d, ok, inl, pol) -> None:
    plt = _plt()
    if plt is None:
        return
    s = res["sync"]
    fig, ax = plt.subplots(2, 2, figsize=(13, 8.5))
    a = ax[0, 0]
    a.imshow(ref, cmap="gray", aspect="equal")
    amap = np.ma.masked_less(loc["amap_max"], max(loc["thr"] * 0.5, 1e-6))
    im = a.imshow(amap, cmap="hot", alpha=0.65, vmin=0, vmax=max(loc["peak"], 1e-6))
    a.contour(loc["mask"], levels=[0.5], colors="cyan", linewidths=1.2)
    rr, cc = np.where(loc["mask"])
    a.add_patch(plt.Rectangle((cc.min() - 8, rr.min() - 8), cc.max() - cc.min() + 17, rr.max() - rr.min() + 17, fill=False,
                              ec="yellow", lw=1.5, ls="--"))
    a.set_title(f"related pixels (cyan): peak score {loc['peak']:.1f}, null 99% {loc['null_q99']:.1f}, p={loc['p_value']:.3g}")
    a.set_xticks([])
    a.set_yticks([])
    fig.colorbar(im, ax=a, fraction=0.04, label="event-locked mean z of |frame diff|")
    b = ax[0, 1]
    b.plot(prof["tau"], prof["mean"], lw=1.6)
    b.fill_between(prof["tau"], prof["lo"], prof["hi"], alpha=0.25)
    b.axvline(s["offset_at_tref_s"], color="r", ls="--", label=f"offset {s['offset_at_tref_s']:+.3f} s")
    b.legend()
    b.set_xlabel("video time - audio click time (s)")
    b.set_ylabel("mean |frame diff| over related pixels")
    b.set_title("video reaction around the clicks (mean, 16-84%)")
    unit, div = ("h", 3600.0) if np.ptp(t_a) > 7200 else ("s", 1.0)
    c = ax[1, 0]
    c.vlines(t_a / div, 0, 1, colors=np.where(ok, "tab:green", "tab:red"), lw=1.0)
    c.set_ylim(0, 1.1)
    c.set_yticks([])
    c.set_xlabel(f"audio time ({unit})")
    c.set_title(f"{len(t_a)} audio clicks (green: video reaction, red: none)")
    e = ax[1, 1]
    pl = res["polarity"]
    groups = [(pol > 0, "tab:blue", "pixels brighter (LED on)"), (pol < 0, "tab:orange", "pixels darker (LED off)")] if pl["used"] \
        else [(np.ones(len(pol), bool), "tab:blue", "clicks")]
    for m, col, lab in groups:
        e.plot(t_a[ok & inl & m] / div, d[ok & inl & m] * 1e3, "o", ms=4, color=col, label=lab)
    if np.any(ok & ~inl):
        e.plot(t_a[ok & ~inl] / div, d[ok & ~inl] * 1e3, "x", color="gray", label="rejected")
    tt = np.linspace(np.min(t_a[ok]), np.max(t_a[ok]), 100)
    slope = 0.0 if not math.isfinite(s["drift_ppm"]) else s["drift_ppm"] * 1e-6
    base = s["offset_at_tref_s"] + slope * (tt - s["t_ref_s"])
    if pl["used"]:
        h = pl["up_minus_down_s"] / 2
        e.plot(tt / div, (base + h) * 1e3, "-", color="tab:blue", lw=1.2)
        e.plot(tt / div, (base - h) * 1e3, "-", color="tab:orange", lw=1.2)
    e.plot(tt / div, base * 1e3, "r-", label="fit (midpoint)")
    e.set_xlabel(f"audio time ({unit})")
    e.set_ylabel("video - audio (ms)")
    dr = "n/a" if not math.isfinite(s["drift_ppm"]) else f"{s['drift_ppm']:+.2f} ppm"
    e.set_title(f"offset {s['offset_at_tref_s'] * 1e3:+.1f} ms, drift {dr}")
    e.legend(fontsize=8)
    fig.suptitle(res["video"])
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def make_pixels_figure(path: Path, ffmpeg: str, video: Path, info: dict, bbox, t_v_best: float, dt_f: float) -> None:
    """Full-resolution evidence: the whole frame, and the related pixels just before / after the click's reaction."""
    plt = _plt()
    if plt is None:
        return
    W, H = info["width"], info["height"]
    pad = 40
    x0, y0, x1, y1 = max(0, bbox[0] - pad), max(0, bbox[1] - pad), min(W, bbox[2] + pad), min(H, bbox[3] + pad)
    crop = f"crop={x1 - x0}:{y1 - y0}:{x0}:{y0}"
    full = grab_frame(ffmpeg, video, info["video_index"], t_v_best - 3 * dt_f, f"scale=960:-1")
    before = grab_frame(ffmpeg, video, info["video_index"], t_v_best - 3 * dt_f, crop)
    after = grab_frame(ffmpeg, video, info["video_index"], t_v_best + 3 * dt_f, crop)
    if before is None or after is None:
        return
    fig, ax = plt.subplots(1, 4, figsize=(16, 4.4), gridspec_kw=dict(width_ratios=[1.7, 1, 1, 1]))
    if full is not None:
        ax[0].imshow(full)
        sc = full.shape[1] / W
        ax[0].add_patch(plt.Rectangle((bbox[0] * sc, bbox[1] * sc), (bbox[2] - bbox[0]) * sc, (bbox[3] - bbox[1]) * sc,
                                      fill=False, ec="cyan", lw=1.5))
    ax[0].set_title(f"frame {t_v_best - 3 * dt_f:.2f} s with related pixels (cyan)")
    ax[1].imshow(before)
    ax[1].set_title("related pixels: 3 frames before the reaction")
    ax[2].imshow(after)
    ax[2].set_title("3 frames after")
    diff = np.abs(after[..., :3].astype(float) - before[..., :3].astype(float)).mean(-1)
    ax[3].imshow(diff, cmap="magma")
    ax[3].set_title("|after - before|")
    for a in ax:
        a.set_xticks([])
        a.set_yticks([])
    fig.suptitle(f"{video.name}: crop x {x0}-{x1}, y {y0}-{y1} (full resolution {W}x{H})")
    fig.tight_layout()
    fig.savefig(path, dpi=120)
    plt.close(fig)


# --------------------------------------------------------------------------------------------------------------------
# the analysis
# --------------------------------------------------------------------------------------------------------------------
def _clean(o):
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, (np.floating, float)):
        return None if not math.isfinite(float(o)) else float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, np.ndarray):
        return _clean(o.tolist())
    return o


def analyze(args) -> dict:
    t_begin = time.time()
    rng = np.random.default_rng(args.seed)
    ffmpeg, ffprobe = find_tool("ffmpeg", args.ffmpeg), find_tool("ffprobe", args.ffprobe)
    video = Path(args.video).expanduser()
    if not video.is_file():
        raise SystemExit(f"no such file: {video}")
    out_dir = Path(args.out_dir) if args.out_dir else video.parent / f"{video.stem}_avsync"
    warnings: list[str] = []

    # ---- probe and audio clicks
    info = probe_media(ffprobe, video, args.video_stream, args.audio_stream)
    log(f"{video.name}: {info['width']}x{info['height']} {info['v_codec']} {info['fps']:.3f} fps, audio {info['a_codec']} "
        f"{info['sample_rate']} Hz, duration {info['duration']:.1f} s")
    fs = info["sample_rate"]
    x, fr_pts, fr_n = decode_audio(ffmpeg, video, info["audio_index"])
    clock = AudioClock(fr_pts, fr_n, fs, x.size, warnings)
    log(f"audio decoded: {x.size / fs:.1f} s ({x.size / fs / 3600:.2f} h), timeline mapping '{clock.mode}'")
    ev = detect_clicks(x, fs, clock, args.ratio_db, args.min_db, args.min_sep)
    del x
    if args.debug_shift_events:
        ev["t"] = ev["t"] + args.debug_shift_events
        warnings.append(f"DEBUG: all audio event times shifted by {args.debug_shift_events:+.3f} s (negative control)")
    v_first = info["v_start"] if math.isfinite(info["v_start"]) else info["container_start"]
    v_end = info["container_start"] + info["duration"] if math.isfinite(info["duration"]) else float("inf")
    keep = (ev["t"] > v_first + args.skip_start) & (ev["t"] < v_end - args.max_lag - 0.5)
    n_all = len(ev["t"])
    ev = {k: (v[keep] if isinstance(v, np.ndarray) else v) for k, v in ev.items()}
    ev_t = ev["t"]
    log(f"audio clicks: {n_all} found, {len(ev_t)} usable (median block level {ev['noise_floor_dbfs']:.1f} dBFS)")
    if len(ev_t) < 3:
        raise SystemExit("fewer than 3 audio transients found: lower --ratio-db / --min-db, or this file has no clicks")
    cid = cluster_ids(ev_t, args.cluster_gap)

    # ---- video geometry and the decode plan
    w = int(min(args.width, info["width"]))
    h = max(16, int(round(w * info["height"] / info["width"])))
    sx, sy = info["width"] / w, info["height"] / h
    pad = args.max_lag + 0.6
    full_mode = info["duration"] <= args.full_limit
    t_valid_from = v_first + args.skip_start
    ctrl = [] if full_mode else pick_controls(v_first, v_end, ev_t, args.n_ctrl, args.ctrl_len, args.max_lag + 1.0, rng)
    full_cache: dict = {}

    def decode_for(sub_t: np.ndarray):
        if full_mode:
            segs = [(max(v_first, 0.0), v_end, "all")]
        else:
            wins = merge_windows([(max(v_first, t - pad), min(v_end, t + pad)) for t in sub_t], 1.0)
            segs = sorted([(a, b, "event") for a, b in wins] + [(a, b, "control") for a, b in ctrl])
        if full_mode and "v" in full_cache:
            return full_cache["v"]
        log(f"decoding {len(segs)} window(s), {sum(b - a for a, b, _ in segs):.0f} s of video at {w}x{h}")
        fl, tl, sl = [], [], []
        for i, (a, b, _) in enumerate(segs):
            fr, ts = decode_segment(ffmpeg, video, info["video_index"], a, b, w, h)
            if len(ts):
                fl.append(fr)
                tl.append(ts)
                sl.append(np.full(len(ts), i))
        out = (np.concatenate(fl), np.concatenate(tl), np.concatenate(sl), segs)
        if full_mode:
            full_cache["v"] = out
        return out

    # ---- stage A: locate the related pixels, strongest clicks first (fallback: clicks spread over time)
    order = np.lexsort((rng.permutation(len(ev_t)), -np.round(ev["peak_dbfs"] / 3.0)))
    K = args.max_loc_events
    attempts = [("strongest", np.sort(order[:K]))]
    if len(ev_t) > K:
        attempts.append(("spread over time", spread_subset(len(ev_t), K)))
    best = None
    for name, sub in attempts:
        loc_t = ev_t[sub]
        while not full_mode and sum(b - a for a, b in merge_windows([(t - pad, t + pad) for t in loc_t], 1.0)) > args.max_decode_s \
                and len(loc_t) > 20:
            loc_t = loc_t[spread_subset(len(loc_t), len(loc_t) // 2)]
            warnings.append("decode budget reached: fewer clicks used for locating the pixels")
        frames, ts_all, seg_id, segs = decode_for(loc_t)
        steps = np.diff(ts_all)[np.diff(seg_id) == 0]
        dt_f = float(np.median(steps[steps > 1e-6])) if np.any(steps > 1e-6) else 1.0 / info["fps"]
        wl: list[str] = []
        loc = localise(frames, ts_all, seg_id, loc_t, ev_t, dt_f, t_valid_from, args, rng, wl)
        log(f"locating with the {name} {len(loc_t)} clicks: peak {loc['peak']:.1f} (null 99% {loc['null_q99']:.1f}), "
            f"p={loc['p_value']:.3g}, lag {loc['best_lag'] * dt_f:+.2f} s")
        cand = dict(loc=loc, dt_f=dt_f, warn=wl, name=name, n=len(loc_t),
                    ref=frames[int(np.argmin(np.abs(ts_all - loc_t[len(loc_t) // 2])))].copy(), segs=segs,
                    full=(frames, ts_all) if full_mode else None)
        if best is None or (loc["p_value"], -loc["peak"]) < (best["loc"]["p_value"], -best["loc"]["peak"]):
            best = cand
        if not full_mode:
            del frames
        if loc["p_value"] <= args.alpha:
            break
    loc, dt_f = best["loc"], best["dt_f"]
    warnings += best["warn"]
    lag_s = loc["best_lag"] * dt_f
    mask = loc["mask"]
    rr, cc = np.where(mask)
    bbox = [int(math.floor(cc.min() * sx)), int(math.floor(rr.min() * sy)), int(math.ceil((cc.max() + 1) * sx)),
            int(math.ceil((rr.max() + 1) * sy))]
    cen = [float((cc.mean() + 0.5) * sx), float((rr.mean() + 0.5) * sy)]
    log(f"related pixels: x {bbox[0]}-{bbox[2]}, y {bbox[1]}-{bbox[3]} (of {info['width']}x{info['height']})")
    if not (loc["p_value"] <= args.alpha):
        warnings.append(f"the pixel/click link is not significant (p={loc['p_value']:.3g} > {args.alpha}): the offset below "
                        "is NOT trustworthy")

    # ---- stage B: time every click in the related pixels
    t_idx = spread_subset(len(ev_t), args.max_events)
    if len(t_idx) < len(ev_t):
        warnings.append(f"{len(ev_t)} clicks found; the {len(t_idx)} spread evenly over time were timed")
    ev_b = ev_t[t_idx]
    pk_b = ev["peak_dbfs"][t_idx]
    pr_b = ev["prominence_db"][t_idx]
    series_list = []
    if full_mode:
        frames, ts_all = best["full"]
        series_list.append(mask_series(frames, ts_all, mask, dt_f))
    else:
        wins_b = merge_windows([(max(v_first, t - pad), min(v_end, t + pad)) for t in ev_b], 1.0)
        segs_b = sorted(wins_b + ctrl)
        log(f"timing the clicks: decoding {len(segs_b)} window(s), {sum(b - a for a, b in segs_b):.0f} s of video")
        for a, b in segs_b:
            fr, ts = decode_segment(ffmpeg, video, info["video_index"], a, b, w, h)
            if len(ts):
                series_list.append(mask_series(fr, ts, mask, dt_f))
    series = {k: np.concatenate([s[k] for s in series_list]) for k in ("ts", "M", "B", "valid")}
    order_t = np.argsort(series["ts"], kind="stable")
    series = {k: v[order_t] for k, v in series.items()}
    es = np.sort(ev_t)
    jj = np.searchsorted(es, series["ts"])
    dist = np.minimum(np.abs(series["ts"] - es[np.clip(jj, 0, len(es) - 1)]),
                      np.abs(series["ts"] - es[np.clip(jj - 1, 0, len(es) - 1)]))
    cm = series["valid"] & (dist > args.max_lag + 0.3) & (series["ts"] > t_valid_from)
    m0 = float(np.median(series["M"][cm])) if cm.any() else 0.0
    s0 = max(float(1.4826 * np.median(np.abs(series["M"][cm] - m0))), 0.2) if cm.any() else 0.2
    tm = time_events(series, ev_b, lag_s, dt_f, m0, s0)
    min_amp = 2.0
    if tm["ok"].any():  # second pass: a reaction must reach 15% of the typical strong reaction (rejects noise blips)
        min_amp = max(2.0, 0.15 * float(np.percentile(tm["amp"][tm["ok"]], 90)))
        tm = time_events(series, ev_b, lag_s, dt_f, m0, s0, min_amp=min_amp)
    d = tm["t_v"] - ev_b
    ok = tm["ok"]
    # does the reaction rate beat the false-alarm rate at random quiet times?
    ctrl_t = np.sort(series["ts"][cm])
    link = dict(n_clicks=int(len(ev_b)), n_react=int(ok.sum()), n_random_times=0, false_alarm_fraction=float("nan"),
                binomial_p=float("nan"))
    if ctrl_t.size >= 20:
        pick = np.sort(rng.choice(ctrl_t, size=min(600, ctrl_t.size), replace=False))
        fa = time_events(series, pick, lag_s, dt_f, m0, s0, fixed_h=0.3, min_amp=min_amp)["ok"]
        p0 = max(float(fa.mean()), 1.0 / (len(pick) + 1))
        link.update(n_random_times=int(len(pick)), false_alarm_fraction=float(fa.mean()),
                    binomial_p=float(stats.binomtest(int(ok.sum()), len(ev_b), p0, alternative="greater").pvalue))
    log(f"clicks with a video reaction: {int(ok.sum())} of {len(ev_b)} (random times: {100 * link['false_alarm_fraction']:.1f}%)")
    if int(ok.sum()) < 3:
        raise SystemExit(f"no usable audio/video link: only {int(ok.sum())} of {len(ev_b)} clicks show a reaction in the best pixel "
                         f"region (x {bbox[0]}-{bbox[2]}, y {bbox[1]}-{bbox[3]}, permutation p={loc['p_value']:.3g}); "
                         "check --max-lag, --ratio-db and --min-db")
    pol_b = tm["pol"]
    fit = fit_offset_drift(ev_b[ok], d[ok], pol_b[ok], dt_f, rng)
    inl = np.zeros(len(ev_b), bool)
    inl[np.where(ok)[0][fit["inlier_mask"]]] = True
    d_adj = d - fit["polarity_half_s"] * pol_b  # offsets with the on/off difference removed
    rows_all = cluster_table(ev_b, d_adj, ok, args.cluster_gap, inl)
    rows = [r for r in rows_all if r["n_measured"] > 0]
    dcl = drift_from_clusters(rows_all, dt_f)
    ph = np.exp(2j * np.pi * (ev_b[ok] - series["ts"][0]) / dt_f)
    if ok.sum() >= 6 and abs(ph.mean()) > 0.6:
        warnings.append("click times are phase-locked to the frame grid: the offset is only good to about half a frame")
    if fit["span_s"] < 600:
        warnings.append(f"measured clicks span only {fit['span_s']:.0f} s: the drift is poorly constrained (see its confidence interval)")

    # ---- profile for the figure
    tau = np.arange(-int(args.max_lag / dt_f), int(args.max_lag / dt_f) + 1) * dt_f
    tsr, Mr = series["ts"], series["M"]
    pm = []
    for te in ev_b[ok]:
        kk = np.clip(np.searchsorted(tsr, te + tau), 0, len(tsr) - 1)
        pm.append(np.where(np.abs(tsr[kk] - (te + tau)) < 0.6 * dt_f, Mr[kk], np.nan))
    pm = np.array(pm)
    prof = dict(tau=tau, mean=np.nanmean(pm, 0), lo=np.nanpercentile(pm, 16, 0), hi=np.nanpercentile(pm, 84, 0))

    res = dict(
        video=str(video), generated_with="scripts/av_sync_offset_drift.py",
        convention="t_video = (1 + drift) * t_audio + offset; offset = t_video - t_audio of the same event "
                   "(positive: the picture event comes later than the sound)",
        media=dict(width=info["width"], height=info["height"], video_codec=info["v_codec"], fps=info["fps"],
                   audio_codec=info["a_codec"], sample_rate=fs, duration_s=info["duration"], container=info["format"],
                   first_video_pts_s=v_first, first_audio_pts_s=info["a_start"], size_bytes=info["size_bytes"]),
        audio=dict(n_found=int(n_all), n_used=int(len(ev_t)), median_block_level_dbfs=ev["noise_floor_dbfs"],
                   timeline_mapping=clock.mode, n_clusters=int(cid.max() + 1), cluster_gap_s=args.cluster_gap),
        pixels=dict(analysis_size=[w, h], bbox_xyxy_px=bbox, centroid_xy_px=cen, mask_pixels_at_analysis_res=int(mask.sum()),
                    best_lag_s=float(lag_s), peak_score=loc["peak"], null_q99=loc["null_q99"], p_value=loc["p_value"],
                    n_surrogates=int(len(loc["null"])), located_with=best["name"], n_clicks_used=best["n"]),
        reaction=link,
        sync=dict(offset_at_tref_s=fit["offset_at_tref_s"], offset_at_tref_ci95_s=fit["offset_at_tref_ci95_s"],
                  t_ref_s=fit["t_ref_s"], offset_at_t0_s=fit["offset_at_t0_s"], offset_at_t0_ci95_s=fit["offset_at_t0_ci95_s"],
                  drift_ppm=fit["drift_ppm"], drift_ppm_ci95=fit["drift_ppm_ci95"], drift_ms_per_hour=fit["drift_ms_per_hour"],
                  n_clicks=int(len(ev_b)), n_measured=int(ok.sum()), n_inliers=fit["n_inliers"],
                  residual_mad_s=fit["residual_mad_s"], residual_sd_s=fit["residual_sd_s"], span_s=fit["span_s"],
                  frame_period_s=dt_f, drift_from_cluster_medians=dcl),
        polarity=dict(used=fit["used_polarity"], up_minus_down_s=fit["polarity_up_minus_down_s"],
                      up_minus_down_ci95_s=fit["polarity_up_minus_down_ci95_s"], offset_up_s=fit["offset_up_s"],
                      offset_down_s=fit["offset_down_s"], n_up=fit["n_up"], n_down=fit["n_down"],
                      note="up = the related pixels get brighter at the click (a lit LED: on), down = darker (off)"),
        clusters=rows, n_clusters_without_reaction=int(len(rows_all) - len(rows)), warnings=warnings)

    # ---- write
    out_dir.mkdir(parents=True, exist_ok=True)
    with open(out_dir / "events.csv", "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(["t_audio_s", "t_video_s", "offset_s", "reaction_amp", "measured", "inlier", "peak_dbfs", "prominence_db", "polarity"])
        for i, te in enumerate(ev_b):
            wr.writerow([f"{te:.4f}", "" if not ok[i] else f"{tm['t_v'][i]:.4f}", "" if not ok[i] else f"{d[i]:.4f}",
                         f"{tm['amp'][i]:.2f}", int(ok[i]), int(inl[i]), f"{pk_b[i]:.1f}", f"{pr_b[i]:.1f}", int(pol_b[i])])
    if not args.no_plots:
        make_summary_figure(out_dir / "avsync_summary.png", res, best["ref"], loc, prof, ev_b, d, ok, inl, pol_b)
        best_i = int(np.argmax(np.where(inl, tm["amp"], -1)))
        make_pixels_figure(out_dir / "avsync_pixels.png", ffmpeg, video, info, bbox, float(tm["t_v"][best_i]), dt_f)
    res["seconds"] = round(time.time() - t_begin, 1)
    res["out_dir"] = str(out_dir)
    with open(out_dir / "avsync_result.json", "w") as fh:
        json.dump(_clean(res), fh, indent=2)
    return res


def print_summary(res: dict) -> None:
    s, p, a, lk = res["sync"], res["pixels"], res["audio"], res["reaction"]
    ci = s["offset_at_tref_ci95_s"]
    print(f"\n=== A/V sync: {Path(res['video']).name} ===")
    print(f"audio clicks  : {a['n_used']} usable; {s['n_measured']} react in the video, {s['n_inliers']} used in the fit")
    print(f"related pixels: x {p['bbox_xyxy_px'][0]}-{p['bbox_xyxy_px'][2]}, y {p['bbox_xyxy_px'][1]}-{p['bbox_xyxy_px'][3]} "
          f"(video {res['media']['width']}x{res['media']['height']}); peak score {p['peak_score']:.1f} vs null 99% {p['null_q99']:.1f}, "
          f"p={p['p_value']:.3g} ({p['n_surrogates']} surrogates)")
    if math.isfinite(lk["false_alarm_fraction"]):
        print(f"reaction rate : {lk['n_react']}/{lk['n_clicks']} clicks vs {100 * lk['false_alarm_fraction']:.1f}% of random quiet "
              f"times (binomial p={lk['binomial_p']:.2g})")
    print(f"offset (video - audio): {s['offset_at_tref_s']:+.4f} s   95% CI [{ci[0]:+.4f}, {ci[1]:+.4f}]   (at audio t = {s['t_ref_s']:.0f} s)")
    pl = res["polarity"]
    if pl["used"]:
        c = pl["up_minus_down_ci95_s"]
        print(f"on/off difference     : pixels-brighter clicks {pl['offset_up_s']:+.4f} s ({pl['n_up']}), pixels-darker {pl['offset_down_s']:+.4f} s "
              f"({pl['n_down']}); up - down = {pl['up_minus_down_s'] * 1e3:+.1f} ms [{c[0] * 1e3:+.1f}, {c[1] * 1e3:+.1f}]; "
              f"single-click scatter after removing it: {s['residual_sd_s'] * 1e3:.1f} ms")
    if math.isfinite(s["drift_ppm"]):
        dc = s["drift_ppm_ci95"]
        print(f"clock drift           : {s['drift_ppm']:+.2f} ppm   95% CI [{dc[0]:+.2f}, {dc[1]:+.2f}]   = {s['drift_ms_per_hour']:+.2f} ms/hour "
              f"(measured clicks span {s['span_s'] / 3600:.2f} h)")
        print(f"offset at audio t = 0 : {s['offset_at_t0_s']:+.4f} s   95% CI [{s['offset_at_t0_ci95_s'][0]:+.4f}, {s['offset_at_t0_ci95_s'][1]:+.4f}]")
    else:
        print("clock drift           : not measurable (measured clicks span too little time)")
    if s["drift_from_cluster_medians"]:
        c = s["drift_from_cluster_medians"]
        print(f"drift cross-check     : {c['drift_ppm']:+.2f} +- {c['drift_ppm_se']:.2f} ppm from {c['n_clusters']} cluster medians")
    rows = res["clusters"]
    print(f"clusters with reactions ({len(rows)}; t_mean s, clicks measured/found, median offset s, MAD s):")
    for r in rows[:14]:
        print(f"   {r['t_mean_s']:10.1f}  n={r['n_measured']:3d}/{r['n_events']:<3d}  {r['offset_median_s']:+.4f}  {r['offset_mad_s']:.4f}")
    if len(rows) > 14:
        print(f"   ... {len(rows) - 14} more (see avsync_result.json)")
    if res["n_clusters_without_reaction"]:
        print(f"   ({res['n_clusters_without_reaction']} further cluster(s) of sounds without any video reaction)")
    for w_ in res["warnings"]:
        print(f"WARNING: {w_}")
    print(f"results in {res.get('out_dir', '?')} ({res['seconds']} s)")


# --------------------------------------------------------------------------------------------------------------------
# self test on a synthetic clip with a known offset and drift
# --------------------------------------------------------------------------------------------------------------------
def make_synthetic(tmp: Path, ffmpeg: str, offset: float, drift_ppm: float, dur: float = 420.0, fps: int = 25,
                   fs: int = 16000, seed: int = 1, off_delay: float = 0.015) -> tuple[Path, dict]:
    rng = np.random.default_rng(seed)
    wv, hv = 640, 360

    def cluster(t0: float, n: int) -> np.ndarray:
        return t0 + np.concatenate([[0.0], np.cumsum(rng.uniform(0.7, 2.6, n - 1))])

    ev = np.concatenate([cluster(20.0, 14), cluster(dur - 60.0, 14)])
    decoys = dur * np.array([0.357, 0.549, 0.739])  # clicks in the audio only
    toggles = ev + offset + drift_ppm * 1e-6 * ev  # when the indicator changes on the video clock
    toggles[1::2] += off_delay  # the "off" edges lag the "on" edges
    a = rng.normal(0, 0.003, int(dur * fs)).astype(np.float32)
    for te in np.concatenate([ev, decoys]):
        i, n = int(round(te * fs)), int(0.008 * fs)
        b = rng.normal(0, 1, n) * np.exp(-np.arange(n) / (0.002 * fs))
        a[i:i + n] += (0.8 / np.abs(b).max()) * b
    raw = tmp / "a.raw"
    np.clip(a * 32767, -32768, 32767).astype("<i2").tofile(raw)
    yy, xx = np.mgrid[0:hv, 0:wv]
    base = (60 + 40 * np.sin(xx / 90.0) * np.cos(yy / 70.0)).astype(np.float32)
    noise_pool = [rng.normal(0, 1.5, (hv, wv)).astype(np.float32) for _ in range(40)]
    out = tmp / "synthetic.mkv"
    cmd = [ffmpeg, "-y", "-v", "error", "-f", "rawvideo", "-pix_fmt", "gray", "-s", f"{wv}x{hv}", "-r", str(fps), "-i", "-",
           "-f", "s16le", "-ar", str(fs), "-ac", "1", "-i", str(raw), "-map", "0:v", "-map", "1:a", "-c:v", "libx264",
           "-preset", "ultrafast", "-crf", "20", "-pix_fmt", "yuv420p", "-g", "275", "-c:a", "mp2", "-b:a", "128k", str(out)]
    pr = subprocess.Popen(cmd, stdin=subprocess.PIPE)
    for k in range(int(dur * fps)):
        t = k / fps
        f = base + noise_pool[k % 40]
        f[:] += 20.0 if t >= 200.0 else 0.0  # unrelated global lighting step
        mx, my = int(100 + 80 * math.sin(2 * math.pi * t / 17.0)), int(60 + 30 * math.cos(2 * math.pi * t / 23.0))
        f[my:my + 40, mx:mx + 40] = 130.0  # unrelated moving square
        f[160:184, 400:424] = 200.0 if (np.searchsorted(toggles, t, side="right") % 2) else 40.0
        pr.stdin.write(np.clip(f, 0, 255).astype(np.uint8).tobytes())
    pr.stdin.close()
    if pr.wait() != 0:
        raise SystemExit("synthetic clip encoding failed (needs ffmpeg with libx264 and mp2)")
    return out, dict(n_events=len(ev), n_decoys=len(decoys), patch_xy=(412, 172), click_times=np.sort(np.concatenate([ev, decoys])),
                     fps=fps, off_delay=off_delay)


def selftest(args) -> int:
    ffmpeg = find_tool("ffmpeg", args.ffmpeg)
    true_off, true_drift = 0.220, 300.0
    with tempfile.TemporaryDirectory(prefix="avsync_selftest_") as td:
        log("self-test: building a 7 min synthetic clip (offset +0.220 s, drift +300 ppm, 28 clicks + 3 audio-only decoys)")
        path, truth = make_synthetic(Path(td), ffmpeg, true_off, true_drift)
        a = argparse.Namespace(**vars(args))
        a.video, a.out_dir, a.full_limit, a.no_plots = str(path), str(Path(td) / "out"), 100.0, True  # windowed path
        res = analyze(a)
        print_summary(res)
        s, p = res["sync"], res["pixels"]
        x, y = truth["patch_xy"]
        bb = p["bbox_xyxy_px"]
        with open(Path(td) / "out" / "events.csv") as fh:
            found = np.array([float(r["t_audio_s"]) for r in csv.DictReader(fh)])
        # a toggle shows in the first frame at or after it: half a frame later on average
        expected_off = true_off + truth["off_delay"] / 2 + 0.5 / truth["fps"]
        pl = res["polarity"]
        checks = [
            ("all clicks found", res["audio"]["n_used"] == len(truth["click_times"])),
            ("click times within 3 ms of the truth", len(found) == len(truth["click_times"])
             and float(np.max(np.abs(found - truth["click_times"]))) < 0.003),
            ("decoys have no video reaction", s["n_measured"] <= truth["n_events"]),
            ("pixels cover the indicator", bb[0] - 8 <= x <= bb[2] + 8 and bb[1] - 8 <= y <= bb[3] + 8),
            ("link significant", p["p_value"] <= 0.05),
            ("offset at t=0 within 12 ms of 0.220 s + half the on/off delay + half a frame", abs(s["offset_at_t0_s"] - expected_off) <= 0.012),
            ("on/off difference recovered (true -15 ms) within 8 ms", pl["used"] and abs(pl["up_minus_down_s"] + truth["off_delay"]) <= 0.008),
            ("drift within 40 ppm of 300", math.isfinite(s["drift_ppm"]) and abs(s["drift_ppm"] - true_drift) <= 40.0),
        ]
        ok_all = True
        print("\nself-test checks:")
        for name, ok in checks:
            print(f"  [{'PASS' if ok else 'FAIL'}] {name}")
            ok_all &= bool(ok)
        return 0 if ok_all else 1


# --------------------------------------------------------------------------------------------------------------------
def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(description="Audio/video offset and clock drift from audio clicks and the video pixels "
                                 "that react to them.", formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("video", nargs="?", help="input video file (any container ffmpeg reads)")
    ap.add_argument("--out-dir", help="output folder (default: <video folder>/<stem>_avsync)")
    ap.add_argument("--ffmpeg", help="ffmpeg executable (default: PATH)")
    ap.add_argument("--ffprobe", help="ffprobe executable (default: PATH)")
    ap.add_argument("--video-stream", type=int, default=0, help="which video stream (0 = first)")
    ap.add_argument("--audio-stream", type=int, default=0, help="which audio stream (0 = first)")
    ap.add_argument("--max-lag", type=float, default=1.0, help="search video-minus-audio lags within +-this many seconds")
    ap.add_argument("--width", type=int, default=480, help="analysis width in pixels (height keeps the aspect ratio)")
    ap.add_argument("--ratio-db", type=float, default=12.0, help="a click must stand out by this many dB from its surroundings")
    ap.add_argument("--min-db", type=float, default=-45.0, help="ignore clicks whose 2.5 ms block level is below this (dBFS)")
    ap.add_argument("--min-sep", type=float, default=0.10, help="minimum spacing of two clicks (s)")
    ap.add_argument("--skip-start", type=float, default=1.0, help="ignore the first seconds of the video (stream-copy start-up glitches)")
    ap.add_argument("--cluster-gap", type=float, default=30.0, help="clicks further apart than this start a new cluster (s)")
    ap.add_argument("--max-loc-events", type=int, default=60, help="strongest clicks used to locate the pixels")
    ap.add_argument("--max-events", type=int, default=400, help="clicks timed (spread evenly if there are more)")
    ap.add_argument("--max-decode-s", type=float, default=2400.0, help="video seconds decoded for locating the pixels")
    ap.add_argument("--full-limit", type=float, default=300.0, help="videos up to this long (s) are decoded completely")
    ap.add_argument("--n-ctrl", type=int, default=6, help="quiet control windows decoded from long videos")
    ap.add_argument("--ctrl-len", type=float, default=12.0, help="length of each control window (s)")
    ap.add_argument("--n-surrogates", type=int, default=100, help="random-time surrogates for the significance test")
    ap.add_argument("--z-clip", type=float, default=20.0, help="clip the per-pixel z-score of a frame difference")
    ap.add_argument("--alpha", type=float, default=0.05, help="significance level for the pixel/click link")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--no-plots", action="store_true")
    ap.add_argument("--debug-shift-events", type=float, default=0.0, help="(negative control) add this many s to every click time")
    ap.add_argument("--selftest", action="store_true", help="run on a synthetic clip with a known offset and drift")
    return ap


def main(argv=None) -> int:
    ap = build_parser()
    args = ap.parse_args(argv)
    if args.selftest:
        return selftest(args)
    if not args.video:
        ap.error("VIDEO is required (or use --selftest)")
    res = analyze(args)
    print_summary(res)
    return 0


if __name__ == "__main__":
    sys.exit(main())
