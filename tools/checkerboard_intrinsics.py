#!/usr/bin/env python3
"""Checkerboard intrinsics for the clicker camera (devices A and B).

Task T2 of reviews/plans/read-reviews-camera-calib-review-2026-11-jaunty-nova.md.
The lens models follow docs/clicker_calibration_v2_contract.md, section
"lens.params per family". That section is binding; T3 implements the same formulas in Julia.

Conventions
-----------
* The camera frame is x right, y UP, z forward, with xn = X/Z and yn = Y/Z (y up).
  Pixel coordinates are (u, v) = (column, row) with v growing downwards, so the
  models write v = cy - fy * (...) * yn.
* OpenCV's camera frame is y DOWN. Board poses (rvec, tvec) are kept in OpenCV's
  frame and converted with yn_up = -Y_cv / Z_cv before projection.
* Pinhole (Brown, k1 k2 p1 p2 k3): fx, fy, cx, cy, k1, k2, k3 are identical in both
  conventions. p1 and p2 are stored in OpenCV's (y-down) convention: project with
  yc = -yn_up through OpenCV's formula. Equivalently p1_up = -p1 and p2_up = p2.
* Fisheye and inner fisheye: OpenCV equidistant, with v = cy - fy*(theta_d/r)*yn_up.
  The numbers equal OpenCV's own fisheye K/D (no sign change).
* SuperView: an inner pinhole/fisheye on a 4:3 sensor (Ws = 4/3*H) followed by an odd
  polynomial horizontal remap; see `project` below.
* superview2d (candidate family, contract bullet 'superview2d'): SuperView plus a vertical odd
  remap and a y-dependent horizontal stretch (a 2-D dewarp).

Square size is unknown and set to 1 unit; intrinsics do not depend on it (--square-mm only records it).

Pipeline per run (keyed by device and EIS mode): frames -> detect -> fit -> report.
  fit: a model-free central camera (2-D pixel->ray polynomials) rejects outlier views and initialises
  every family; each family is bundle-adjusted (robust soft_l1, 6-dof pose per view); whole-clip
  held-out folds (leave-one-clip-out for <= 8 clips per session, else K folds; plus cross-session)
  select the simplest family within 5% of the best; the generic camera's held-out score is the floor.

Usage
-----
    .venv/bin/python -I tools/checkerboard_intrinsics.py run --device A --eis-mode "HS Boost" \\
        --clips calibration_runs/intrinsics/clips/A_hs_boost_2026-11-27.csv --pattern 9x6 [--tag T] [--square-mm S]
    .venv/bin/python -I tools/checkerboard_intrinsics.py stage frames|detect|fit|report --device A --eis-mode ... --clips ...
    .venv/bin/python -I tools/checkerboard_intrinsics.py compare --ref calibration_runs/intrinsics/A/off \\
        --runs calibration_runs/intrinsics/A/hs_boost calibration_runs/intrinsics/A/hs_eis [--out-json F]
    # T30: dense scan of every k-th frame + coverage/pose picker over the whole setting (stages scan, detect, fit, report)
    .venv/bin/python -I tools/checkerboard_intrinsics.py run --scan [--scan-step 3] [--max-views 120] --device B --eis-mode Off ...
Outputs: <out>/<device>/<eis_slug>[__<tag>]/{detections.json, fits.json, intrinsics.json, report.md, qa/};
frames are cached in <out>/frames/<session>/<clip>/. The clip list needs only a `path` column
(optional: device, session, duration_s, ZFOV, CASN, LINF, VFOV, EISA). $CALF_ROOT relocates data paths.
"""
from __future__ import annotations

import os

# Each worker runs single-threaded numpy; parallelism comes from multiprocessing.
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
# T30: the calibrate_rig job launcher sets these to the core count, so every fit worker ran that many BLAS threads
# (12 workers x 12 threads: load ~100 on 12 cores, a lens fit took 53 min). CHECKERBOARD_WORKER_THREADS (set by the
# driver for its dense-scan lens jobs) wins over them; unset, nothing changes.
if os.environ.get("CHECKERBOARD_WORKER_THREADS"):
    for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[_v] = os.environ["CHECKERBOARD_WORKER_THREADS"]

import argparse
import csv
import datetime as _dt
import hashlib
import json
import math
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

try:  # OpenCV is needed only by the data stages; the lens models are pure numpy.
    import cv2
    cv2.setNumThreads(1)
except Exception:  # pragma: no cover
    cv2 = None

# Run with the repo .venv (docs/python_environment.md): .venv/bin/python -I tools/checkerboard_intrinsics.py

REPO = Path(__file__).resolve().parents[1]
DEFAULT_OUT = REPO / "calibration_runs" / "intrinsics"
FRAME_SIZE_ENV = "CHECKERBOARD_FRAME_SIZE"   # "<width>x<height>" of the clips (T29); main() sets it for any camera


def _frame_size_from_env(default=(2704, 1520)):
    """The frame size every lens function uses: $CHECKERBOARD_FRAME_SIZE, else the GoPro 2.7K default. It is read once
    at import (the functions take it as their default W, H), so main() re-runs the tool with the variable set when the
    clips have another size; worker processes inherit it."""
    v = os.environ.get(FRAME_SIZE_ENV, "").lower().strip()
    try:
        w, h = (int(x) for x in v.split("x"))
        return (w, h) if w > 0 and h > 0 else default
    except ValueError:
        return default


W_DEFAULT, H_DEFAULT = _frame_size_from_env()
# Known camera identities (GPMF CASN); the clip list or CLI may override them.
CASN_BY_DEVICE = {"A": "C3441325988007", "B": "C3441327549773"}
N_WATER = 1.333  # refractive index for the flat-port argument (pool water)
OLD_CALF_ROOTS = ("/media/spin/anas/data/calf", "/media/spin/anas2/data/calf")


def calf_root():
    """Root of the calf data drive: $CALF_ROOT, else the first existing candidate (the mount moves)."""
    env = os.environ.get("CALF_ROOT")
    if env:
        return env
    for cand in OLD_CALF_ROOTS:
        if os.path.isdir(os.path.join(cand, "Calibration")):
            return cand
    return OLD_CALF_ROOTS[0]


def remap_calf_path(p):
    """Rewrite a path recorded under an old calf mount to the current calf root."""
    p = str(p)
    root = calf_root()
    for old in OLD_CALF_ROOTS:
        if p.startswith(old + "/") and old != root:
            return root + p[len(old):]
    return p


def slug(s):
    """'HS Boost' -> 'hs_boost' (run directory names)."""
    out = "".join(ch.lower() if (ch.isalnum() or ch == "-") else "_" for ch in str(s)).strip("_")
    while "__" in out:
        out = out.replace("__", "_")
    return out or "unknown"


class RunContext:
    """One calibration run keyed by (device, eis_mode).

    out      cache root (frames live in out/frames/<session>/<clip>/, shared by all runs)
    run_dir  out/<device>/<eis_slug>[__<tag>]/ with detections.json, fits.json, intrinsics.json, qa/
    clips    rows of the clip list (path, clip, session, duration_s, ZFOV, CASN, LINF, EISA)
    """

    def __init__(self, out, device, eis_mode, clips, tag=None, zfov=None, casn=None, square_mm=None):
        self.out = Path(out)
        self.device = device
        self.eis_mode = eis_mode
        self.tag = tag
        self.clips = clips
        name = slug(eis_mode) + (f"__{slug(tag)}" if tag else "")
        self.run_dir = self.out / device / name
        zf = sorted({round(c["ZFOV"], 3) for c in clips if c.get("ZFOV") is not None})
        self.zfov = zfov if zfov is not None else (zf[0] if len(zf) == 1 else None)
        self.zfov_values = zf
        cs = sorted({c["CASN"] for c in clips if c.get("CASN")})
        self.casn = casn or (cs[0] if len(cs) == 1 else CASN_BY_DEVICE.get(device, ""))
        ls = sorted({c["LINF"] for c in clips if c.get("LINF")})
        self.linf = ls[0] if len(ls) == 1 else ",".join(ls)
        self.square_mm = square_mm
        self.camera_identity = None
        self.lens_rule = "v1"      # T29 phase 2: "generic-2" = preregistration_generic_v2's lens-family rule
        self.max_views = None      # T29 phase 2: cap on the board views of one run (S2 time); None = 40 per clip only
        self.scan_step = None      # T30: dense scan of every scan_step-th frame + picker (None = the 3 frames/s sampling)

    def describe(self):
        d = {"device": self.device, "eis_mode": self.eis_mode, "tag": self.tag, "zfov_deg": self.zfov,
             "zfov_values_in_clips": self.zfov_values, "CASN": self.casn, "LINF": self.linf,
             "square_mm": self.square_mm, "run_dir": str(self.run_dir), "n_clips": len(self.clips)}
        if self.lens_rule != "v1":     # only when set, so earlier runs describe themselves exactly as before
            d["lens_rule"] = self.lens_rule
        if self.max_views:
            d["max_views"] = self.max_views
        if self.scan_step:         # T30: only when set, so earlier runs describe themselves exactly as before
            d["scan_step"] = self.scan_step
        return d
INVALID_RES = 1.0e3  # residual (px) used for points whose projection is invalid

# ---------------------------------------------------------------------------
# Lens models (contract "lens.params per family")
# ---------------------------------------------------------------------------


def _pinhole_distort(x, yc, k1, k2, p1, p2, k3):
    """OpenCV Brown distortion in OpenCV (y-down) normalized coords."""
    r2 = x * x + yc * yc
    radial = 1.0 + r2 * (k1 + r2 * (k2 + r2 * k3))
    xd = x * radial + 2.0 * p1 * x * yc + p2 * (r2 + 2.0 * x * x)
    yd = yc * radial + p1 * (r2 + 2.0 * yc * yc) + 2.0 * p2 * x * yc
    return xd, yd


def _pinhole_undistort(xd, yd, k1, k2, p1, p2, k3, iters=60):
    """Invert the Brown distortion with Newton's method (analytic 2x2 Jacobian)."""
    x = np.array(xd, dtype=float, copy=True)
    y = np.array(yd, dtype=float, copy=True)
    for _ in range(iters):
        r2 = x * x + y * y
        radial = 1.0 + r2 * (k1 + r2 * (k2 + r2 * k3))
        dradial = k1 + r2 * (2.0 * k2 + 3.0 * k3 * r2)  # d radial / d r2
        fx_ = x * radial + 2 * p1 * x * y + p2 * (r2 + 2 * x * x) - xd
        fy_ = y * radial + p1 * (r2 + 2 * y * y) + 2 * p2 * x * y - yd
        j11 = radial + 2 * x * x * dradial + 2 * p1 * y + 6 * p2 * x
        j12 = 2 * x * y * dradial + 2 * p1 * x + 2 * p2 * y
        j21 = 2 * x * y * dradial + 2 * p1 * x + 2 * p2 * y
        j22 = radial + 2 * y * y * dradial + 6 * p1 * y + 2 * p2 * x
        det = j11 * j22 - j12 * j21
        det = np.where(np.abs(det) < 1e-300, 1e-300, det)
        dx = (j22 * fx_ - j12 * fy_) / det
        dy = (-j21 * fx_ + j11 * fy_) / det
        x = x - dx
        y = y - dy
        if np.all(np.abs(dx) < 1e-15) and np.all(np.abs(dy) < 1e-15):
            break
    return x, y


def _fisheye_poly(theta, k):
    t2 = theta * theta
    return theta * (1.0 + t2 * (k[0] + t2 * (k[1] + t2 * (k[2] + t2 * k[3]))))


def _fisheye_dpoly(theta, k):
    t2 = theta * theta
    return 1.0 + t2 * (3 * k[0] + t2 * (5 * k[1] + t2 * (7 * k[2] + t2 * 9 * k[3])))


def _fisheye_theta_max(k, n=4000):
    """Largest theta in [0, pi/2] such that d theta_d / d theta > 0 on [0, theta)."""
    th = np.linspace(0.0, math.pi / 2, n)
    d = _fisheye_dpoly(th, k)
    bad = np.nonzero(d <= 0)[0]
    if bad.size == 0:
        return math.pi / 2
    return float(th[max(bad[0] - 1, 0)])


def _inner_project(family, p, xn, yn):
    """Inner/plain pinhole or fisheye projection. Returns (u, v, valid)."""
    xn = np.asarray(xn, dtype=float)
    yn = np.asarray(yn, dtype=float)
    if family == "pinhole":
        xd, yd = _pinhole_distort(xn, -yn, p.get("k1", 0.0), p.get("k2", 0.0),
                                  p.get("p1", 0.0), p.get("p2", 0.0), p.get("k3", 0.0))
        u = p["cx"] + p["fx"] * xd
        v = p["cy"] + p["fy"] * yd
        return u, v, np.ones(np.broadcast(u, v).shape, dtype=bool)
    if family == "fisheye":
        k = [p.get("k1", 0.0), p.get("k2", 0.0), p.get("k3", 0.0), p.get("k4", 0.0)]
        r = np.hypot(xn, yn)
        th = np.arctan(r)
        thd = _fisheye_poly(th, k)
        with np.errstate(invalid="ignore", divide="ignore"):
            sc = np.where(r > 1e-12, thd / np.where(r > 1e-12, r, 1.0), 1.0)
        u = p["cx"] + p["fx"] * sc * xn
        v = p["cy"] - p["fy"] * sc * yn
        valid = _fisheye_dpoly(th, k) > 0
        return u, v, valid
    raise ValueError(f"unknown inner family {family}")


def _inner_unproject(family, p, u, v):
    u = np.asarray(u, dtype=float)
    v = np.asarray(v, dtype=float)
    if family == "pinhole":
        xd = (u - p["cx"]) / p["fx"]
        yd = (v - p["cy"]) / p["fy"]
        x, yc = _pinhole_undistort(xd, yd, p.get("k1", 0.0), p.get("k2", 0.0),
                                   p.get("p1", 0.0), p.get("p2", 0.0), p.get("k3", 0.0))
        return x, -yc
    if family == "fisheye":
        k = [p.get("k1", 0.0), p.get("k2", 0.0), p.get("k3", 0.0), p.get("k4", 0.0)]
        a = (u - p["cx"]) / p["fx"]
        b = -(v - p["cy"]) / p["fy"]
        thd = np.hypot(a, b)
        tmax = _fisheye_theta_max(k)
        dmax = _fisheye_poly(tmax, k)
        th = _solve_monotone(lambda t: _fisheye_poly(t, k), lambda t: _fisheye_dpoly(t, k),
                             thd, 0.0, tmax)
        bad = (thd > dmax) | ~np.isfinite(th) | (th >= math.pi / 2)
        r = np.tan(np.where(bad, 0.0, th))
        with np.errstate(invalid="ignore", divide="ignore"):
            sc = np.where(thd > 1e-15, r / np.where(thd > 1e-15, thd, 1.0), 1.0)
        xn = np.where(bad, np.nan, a * sc)
        yn = np.where(bad, np.nan, b * sc)
        return xn, yn
    raise ValueError(f"unknown inner family {family}")


def _solve_monotone(f, df, target, lo, hi, iters=200):
    """Solve f(x)=target for x in [lo, hi] (f increasing) by bisection-guarded Newton."""
    target = np.asarray(target, dtype=float)
    a = np.array(np.broadcast_to(np.asarray(lo, dtype=float), target.shape))  # bounds may be per point
    b = np.array(np.broadcast_to(np.asarray(hi, dtype=float), target.shape))
    fa = f(a) - target
    fb = f(b) - target
    out_of_range = (fa > 0) | (fb < 0) | ~np.isfinite(fa) | ~np.isfinite(fb)
    x = np.where((a <= 0) & (0 <= b), np.clip(target, a, b), 0.5 * (a + b))
    # Converged elements are frozen: otherwise, in a vectorised call, an element sitting exactly on its
    # root would hit the bracket guard while other elements still iterate and be bisected away again.
    done = out_of_range.copy()
    for _ in range(iters):
        fx_ = f(x) - target
        zero = fx_ == 0
        pos = fx_ > 0
        b = np.where(~done & pos, x, b)
        a = np.where(~done & ~pos, x, a)
        d = df(x)
        with np.errstate(invalid="ignore", divide="ignore"):
            xn = x - fx_ / d
        bad = ~np.isfinite(xn) | (xn < a) | (xn > b) | (d <= 0)
        xn = np.where(bad, 0.5 * (a + b), xn)
        conv = zero | (np.abs(xn - x) <= 1e-15 * (1.0 + np.abs(x)))
        x = np.where(done | zero, x, xn)
        done = done | conv
        if np.all(done):
            break
    x = np.where(out_of_range, np.nan, x)
    return x


def _remap_poly(s, a):
    s2 = s * s
    t = np.zeros_like(s)
    pw = s.copy()
    for ak in a:
        t = t + ak * pw
        pw = pw * s2
    return t


def _remap_dpoly(s, a):
    s2 = s * s
    d = np.zeros_like(s)
    pw = np.ones_like(s)
    for i, ak in enumerate(a):
        d = d + (2 * i + 1) * ak * pw
        pw = pw * s2
    return d


def _remap_s_max(a, s_lim=4.0, n=8001):
    """Largest s>0 with dt/ds > 0 on [0, s); the remap is odd so the domain is symmetric."""
    s = np.linspace(0.0, s_lim, n)
    d = _remap_dpoly(s, a)
    bad = np.nonzero(d <= 0)[0]
    if bad.size == 0:
        return s_lim
    return float(s[max(bad[0] - 1, 0)])


def project(family, params, xn, yn):
    """Project y-up normalized coordinates to pixels. Invalid -> NaN.

    family: "pinhole" | "fisheye" | "superview"; params in the contract format
    (pinhole params carry fx, fy, cx, cy, k1, k2, p1, p2, k3).
    """
    if family in ("pinhole", "fisheye"):
        u, v, ok = _inner_project(family, params, xn, yn)
        return np.where(ok, u, np.nan), np.where(ok, v, np.nan)
    if family == "superview":
        inner = params["inner"]
        Ws = float(params["sensor_width_px"])
        W = float(params["output_width_px"])
        a = list(params["remap_coeffs"])
        xs, v, ok = _inner_project(params["inner_family"], inner, xn, yn)
        s = (xs - (Ws - 1) / 2) / (Ws / 2)
        t = _remap_poly(s, a)
        u = (W - 1) / 2 + t * W / 2
        ok = ok & (_remap_dpoly(s, a) > 0)
        return np.where(ok, u, np.nan), np.where(ok, v, np.nan)
    if family == "superview2d":
        inner = params["inner"]
        Ws = float(params["sensor_width_px"])
        W = float(params["output_width_px"])
        H = float(params["output_height_px"])
        a1, a3 = params["remap_coeffs"]
        c = float(params["remap_y2_coeff"])
        bp = [1.0] + list(params["vremap_coeffs"])
        xs, vi, ok = _inner_project(params["inner_family"], inner, xn, yn)
        s = (xs - (Ws - 1) / 2) / (Ws / 2)
        ty = (vi - (H - 1) / 2) / (H / 2)
        a1e = a1 + c * ty * ty
        t = a1e * s + a3 * s ** 3
        u = (W - 1) / 2 + t * W / 2
        v = (H - 1) / 2 + _remap_poly(ty, bp) * H / 2
        ok = ok & (a1e + 3 * a3 * s * s > 0) & (_remap_dpoly(ty, bp) > 0)
        return np.where(ok, u, np.nan), np.where(ok, v, np.nan)
    raise ValueError(f"unknown family {family}")


def unproject(family, params, u, v):
    """Pixels -> y-up normalized coordinates (xn, yn). Invalid -> (NaN, NaN)."""
    if family in ("pinhole", "fisheye"):
        return _inner_unproject(family, params, u, v)
    if family == "superview":
        inner = params["inner"]
        Ws = float(params["sensor_width_px"])
        W = float(params["output_width_px"])
        a = list(params["remap_coeffs"])
        u = np.asarray(u, dtype=float)
        v = np.asarray(v, dtype=float)
        t = (u - (W - 1) / 2) / (W / 2)
        smax = _remap_s_max(a)
        s = _solve_monotone(lambda x: _remap_poly(x, a), lambda x: _remap_dpoly(x, a),
                            t, -smax, smax)
        xs = (Ws - 1) / 2 + s * Ws / 2
        xn, yn = _inner_unproject(params["inner_family"], inner, xs, v)
        bad = ~np.isfinite(s)
        return np.where(bad, np.nan, xn), np.where(bad, np.nan, yn)
    if family == "superview2d":
        inner = params["inner"]
        Ws = float(params["sensor_width_px"])
        W = float(params["output_width_px"])
        H = float(params["output_height_px"])
        a1, a3 = params["remap_coeffs"]
        c = float(params["remap_y2_coeff"])
        bp = [1.0] + list(params["vremap_coeffs"])
        u = np.asarray(u, dtype=float)
        v = np.asarray(v, dtype=float)
        tymax = _remap_s_max(bp)
        ty = _solve_monotone(lambda x: _remap_poly(x, bp), lambda x: _remap_dpoly(x, bp),
                             (v - (H - 1) / 2) / (H / 2), -tymax, tymax)
        vi = (H - 1) / 2 + ty * H / 2
        a1e = a1 + c * np.where(np.isfinite(ty), ty, 0.0) ** 2
        with np.errstate(invalid="ignore", divide="ignore"):
            smax = np.where(a3 >= 0, 4.0, np.sqrt(np.maximum(-a1e / (3 * a3), 0.0)) * (1 - 1e-12))
        smax = np.where(a1e > 0, smax, 0.0)
        s = _solve_monotone(lambda x: a1e * x + a3 * x ** 3, lambda x: a1e + 3 * a3 * x * x,
                            (u - (W - 1) / 2) / (W / 2), -smax, smax)
        xs = (Ws - 1) / 2 + s * Ws / 2
        xn, yn = _inner_unproject(params["inner_family"], inner, xs, vi)
        bad = ~np.isfinite(s) | ~np.isfinite(ty) | (a1e <= 0)
        return np.where(bad, np.nan, xn), np.where(bad, np.nan, yn)
    raise ValueError(f"unknown family {family}")


def ray_angle_deg(family, params, p1, p2):
    a = unproject(family, params, np.array([p1[0]]), np.array([p1[1]]))
    b = unproject(family, params, np.array([p2[0]]), np.array([p2[1]]))
    ra = np.array([a[0][0], a[1][0], 1.0])
    rb = np.array([b[0][0], b[1][0], 1.0])
    if not (np.all(np.isfinite(ra)) and np.all(np.isfinite(rb))):
        return float("nan")
    c = ra @ rb / (np.linalg.norm(ra) * np.linalg.norm(rb))
    return float(np.degrees(np.arccos(np.clip(c, -1, 1))))


def model_fov(family, params, W, H):
    """Horizontal, vertical and diagonal FOV (deg) between edge/corner pixel centres."""
    xc, yc = (W - 1) / 2, (H - 1) / 2
    return {
        "horizontal_deg": ray_angle_deg(family, params, (0, yc), (W - 1, yc)),
        "vertical_deg": ray_angle_deg(family, params, (xc, 0), (xc, H - 1)),
        "diagonal_deg": ray_angle_deg(family, params, (0, 0), (W - 1, H - 1)),
        "diagonal2_deg": ray_angle_deg(family, params, (W - 1, 0), (0, H - 1)),
    }


def central_focal(family, params, W, H, eps=1e-4):
    """d(pixel)/d(normalized coord) at the optical axis: (f_horizontal, f_vertical)."""
    u0, v0 = project(family, params, np.array([0.0, eps, 0.0]), np.array([0.0, 0.0, eps]))
    return float((u0[1] - u0[0]) / eps), float(-(v0[2] - v0[0]) / eps)


# ---------------------------------------------------------------------------
# Variants: parameter vectors <-> contract params
# ---------------------------------------------------------------------------

VARIANTS = {
    # name: (family, inner, fx==fy, n remap coeffs, simplicity rank)
    "pinhole_k5": ("pinhole", None, True, 0, 1),
    "pinhole_k5_fxfy": ("pinhole", None, False, 0, 1),
    "fisheye_k4": ("fisheye", None, True, 0, 2),
    "fisheye_k4_fxfy": ("fisheye", None, False, 0, 2),
    "superview_pinhole_a2": ("superview", "pinhole", True, 2, 3),
    "superview_pinhole_a3": ("superview", "pinhole", True, 3, 3),
    "superview_fisheye_a2": ("superview", "fisheye", True, 2, 4),
    "superview_fisheye_a3": ("superview", "fisheye", True, 3, 4),
    # candidate (not in the v2 contract yet): 2-D dewarp = SuperView + vertical odd remap + y-dependent stretch
    "superview2d_pinhole": ("superview2d", "pinhole", True, 2, 5),
}
COMPARISON_ONLY = {"pinhole_k5_fxfy", "fisheye_k4_fxfy"}
NON_CONTRACT = {"superview2d_pinhole"}  # scored and reported, but contract-only selection excludes it
LENS_RULES = {
    "v1": "calibration_records/preregistration/preregistration_generic_v1.json (protocol generic lens_family_selection)",
    "generic-2": "calibration_records/preregistration/preregistration_generic_v2.json (protocol generic lens_family_selection)",
}


def is_gopro(ctx):
    """A GoPro camera for the lens-family rule (preregistration_generic_v2 gopro_rule): the clips carry GoPro GPMF metadata
    (CASN or ZFOV), from the clip list or the camera identity. Metadata only, never a camera name."""
    gp = ((getattr(ctx, "camera_identity", None) or {}).get("gpmf")) or {}
    return bool(ctx.casn or ctx.zfov is not None or ctx.zfov_values or gp.get("CASN") or gp.get("ZFOV"))


def comparison_only_variants(ctx):
    """Variants scored but never chosen: fx != fy ones (rule v1); with rule generic-2 brown_conrady fx != fy is a candidate
    for a camera that is not a GoPro."""
    if getattr(ctx, "lens_rule", "v1") == "generic-2" and not is_gopro(ctx):
        return COMPARISON_ONLY - {"pinhole_k5_fxfy"}
    return COMPARISON_ONLY


def pick_variant(cands):
    """The selection rule on {variant: {heldout_rms_within_px, n_intrinsics}}: (best, best score, the variants within 5% of
    it, the chosen one = the simplest within 5%: simplicity rank, then fewer intrinsics, then the lower score)."""
    best = min(cands, key=lambda n: cands[n]["heldout_rms_within_px"])
    bv = cands[best]["heldout_rms_within_px"]
    ok = [n for n in cands if cands[n]["heldout_rms_within_px"] <= 1.05 * bv]
    return best, bv, ok, min(ok, key=lambda n: (VARIANTS[n][4], cands[n]["n_intrinsics"],
                                               cands[n]["heldout_rms_within_px"]))


def max_per_clip(ctx, default=40):
    """Board views kept per clip: 40, or fewer when the run has a total cap (--max-views) spread over its clips.
    T30: no per-clip cap for a scan run (the picker already balanced the views over the whole setting)."""
    if getattr(ctx, "scan_step", None):
        return 10 ** 9
    mv = getattr(ctx, "max_views", None)
    return default if not mv else max(1, min(default, mv // max(1, len(ctx.clips))))


def variant_names(name):
    fam, inner, eq, na, _ = VARIANTS[name]
    f = ["f"] if eq else ["fx", "fy"]
    if fam == "pinhole":
        return f + ["cx", "cy", "k1", "k2", "p1", "p2", "k3"]
    if fam == "fisheye":
        return f + ["cx", "cy", "k1", "k2", "k3", "k4"]
    ks = ["k1", "k2"] if inner == "pinhole" else ["k1", "k2", "k3", "k4"]
    if fam == "superview2d":
        return f + ["cx", "cy"] + ks + ["a1", "a3", "b3", "b5", "c"]
    return f + ["cx", "cy"] + ks + [f"a{2 * i + 1}" for i in range(na)]


def vec_to_params(name, v, W=W_DEFAULT, H=H_DEFAULT):
    fam, inner, eq, na, _ = VARIANTS[name]
    d = dict(zip(variant_names(name), [float(x) for x in v]))
    if eq:
        d["fx"] = d["fy"] = d.pop("f")
    if fam == "pinhole":
        return {k: d[k] for k in ("fx", "fy", "cx", "cy", "k1", "k2", "p1", "p2", "k3")}
    if fam == "fisheye":
        return {k: d[k] for k in ("fx", "fy", "cx", "cy", "k1", "k2", "k3", "k4")}
    ks = ["k1", "k2"] if inner == "pinhole" else ["k1", "k2", "k3", "k4"]
    if fam == "superview2d":
        return {
            "inner_family": inner,
            "inner": {k: d[k] for k in ["fx", "fy", "cx", "cy"] + ks},
            "sensor_width_px": 4.0 / 3.0 * H,
            "output_width_px": float(W),
            "output_height_px": float(H),
            "remap_coeffs": [d["a1"], d["a3"]],
            "remap_y2_coeff": d["c"],
            "vremap_coeffs": [d["b3"], d["b5"]],
        }
    return {
        "inner_family": inner,
        "inner": {k: d[k] for k in ["fx", "fy", "cx", "cy"] + ks},
        "sensor_width_px": 4.0 / 3.0 * H,
        "output_width_px": float(W),
        "remap_coeffs": [d[f"a{2 * i + 1}"] for i in range(na)],
    }


def params_to_vec(name, p):
    fam, inner, eq, na, _ = VARIANTS[name]
    flat = dict(p["inner"]) if fam in ("superview", "superview2d") else dict(p)
    if fam in ("superview", "superview2d"):
        for i in range(na):
            flat[f"a{2 * i + 1}"] = p["remap_coeffs"][i] if i < len(p["remap_coeffs"]) else 0.0
    if fam == "superview2d":
        vb = list(p.get("vremap_coeffs", [0.0, 0.0])) + [0.0, 0.0]
        flat["b3"], flat["b5"] = vb[0], vb[1]
        flat["c"] = p.get("remap_y2_coeff", 0.0)
    if eq:
        flat["f"] = 0.5 * (flat["fx"] + flat["fy"])
    return np.array([float(flat.get(k, 0.0)) for k in variant_names(name)])


# ---------------------------------------------------------------------------
# Pose helpers and bundle adjustment
# ---------------------------------------------------------------------------


def rodrigues_batch(r):
    """(n,3) rotation vectors -> (n,3,3) matrices."""
    th = np.linalg.norm(r, axis=1)
    small = th < 1e-12
    k = r / np.where(small, 1.0, th)[:, None]
    K = np.zeros((len(r), 3, 3))
    K[:, 0, 1] = -k[:, 2]; K[:, 0, 2] = k[:, 1]
    K[:, 1, 0] = k[:, 2]; K[:, 1, 2] = -k[:, 0]
    K[:, 2, 0] = -k[:, 1]; K[:, 2, 1] = k[:, 0]
    s = np.sin(th)[:, None, None]
    c = np.cos(th)[:, None, None]
    R = np.eye(3)[None] + s * K + (1 - c) * (K @ K)
    R[small] = np.eye(3)
    return R


def board_to_normalized(poses, obj, vid):
    """poses (nv,6) [rvec,tvec] in OpenCV frame; obj (N,3); vid (N,) -> xn, yn_up, z."""
    R = rodrigues_batch(poses[:, :3])
    Xc = np.einsum("nij,nj->ni", R[vid], obj) + poses[vid, 3:]
    z = Xc[:, 2]
    zs = np.where(z > 1e-9, z, 1e-9)
    return Xc[:, 0] / zs, -Xc[:, 1] / zs, z


def _residuals(name, intr, poses, obj, img, vid, W, H):
    fam = VARIANTS[name][0]
    p = vec_to_params(name, intr, W, H)
    xn, yn, z = board_to_normalized(poses, obj, vid)
    u, v = project(fam, p, xn, yn)
    ru = u - img[:, 0]
    rv = v - img[:, 1]
    # rays beyond ~87 deg (board crossing the camera plane) and absurd pixels are invalid, capped residual
    bad = (~np.isfinite(ru) | ~np.isfinite(rv) | (z <= 1e-9) | (np.abs(xn) > 20) | (np.abs(yn) > 20)
           | (np.abs(ru) > 1e5) | (np.abs(rv) > 1e5))
    ru = np.where(bad, INVALID_RES, ru)
    rv = np.where(bad, INVALID_RES, rv)
    return np.column_stack([ru, rv]).ravel()


def _sparsity(n_intr, vid, nv, fix_intr=False):
    from scipy.sparse import lil_matrix
    N = len(vid)
    ncol = (0 if fix_intr else n_intr) + 6 * nv
    S = lil_matrix((2 * N, ncol), dtype=np.int8)
    rows = np.arange(2 * N)
    off = 0 if fix_intr else n_intr
    if not fix_intr:
        S[:, :n_intr] = 1
    pv = np.repeat(vid, 2)
    for j in range(6):
        S[rows, off + 6 * pv + j] = 1
    return S.tocsr()


def bundle_adjust(name, intr0, poses0, obj, img, vid, W=W_DEFAULT, H=H_DEFAULT,
                  loss="soft_l1", f_scale=1.0, fix_intr=False, max_nfev=500):
    from scipy.optimize import least_squares
    nv = poses0.shape[0]
    n_intr = len(intr0)
    S = _sparsity(n_intr, vid, nv, fix_intr)
    if fix_intr:
        x0 = poses0.ravel().copy()
        fun = lambda x: _residuals(name, intr0, x.reshape(nv, 6), obj, img, vid, W, H)
    else:
        x0 = np.concatenate([intr0, poses0.ravel()])
        fun = lambda x: _residuals(name, x[:n_intr], x[n_intr:].reshape(nv, 6), obj, img, vid, W, H)
    res = least_squares(fun, x0, jac_sparsity=S, method="trf", loss=loss, f_scale=f_scale,
                        x_scale="jac", max_nfev=max_nfev, xtol=1e-9, ftol=1e-9, gtol=1e-9,
                        tr_solver="lsmr")
    if fix_intr:
        intr, poses = np.asarray(intr0, float), res.x.reshape(nv, 6)
    else:
        intr, poses = res.x[:n_intr], res.x[n_intr:].reshape(nv, 6)
    r = _residuals(name, intr, poses, obj, img, vid, W, H).reshape(-1, 2)
    return intr, poses, r, res


def per_view_rms(r, vid, nv):
    e2 = np.sum(r * r, axis=1)
    out = np.full(nv, np.nan)
    for i in range(nv):
        m = vid == i
        if m.any():
            out[i] = math.sqrt(np.mean(e2[m]))
    return out


def init_poses(name, intr, views, W=W_DEFAULT, H=H_DEFAULT):
    """Per-view pose from unprojected observations + solvePnP (identity K)."""
    fam = VARIANTS[name][0]
    p = vec_to_params(name, intr, W, H)
    poses = []
    for obj, img in views:
        xn, yn = unproject(fam, p, img[:, 0], img[:, 1])
        ok = np.isfinite(xn) & np.isfinite(yn)
        pose = np.array([0, 0, 0, 0, 0, 10.0])
        if ok.sum() >= 6:
            pts = np.column_stack([xn[ok], -yn[ok]]).astype(np.float64)  # OpenCV y-down
            best = _pnp_best(obj[ok], pts)  # better of the two planar (IPPE) solutions
            if best is not None:
                pose = best
        poses.append(pose)
    return np.array(poses, dtype=float)


def stack_views(views):
    obj = np.concatenate([v[0] for v in views]).astype(float)
    img = np.concatenate([v[1] for v in views]).astype(float)
    vid = np.concatenate([np.full(len(v[0]), i) for i, v in enumerate(views)])
    return obj, img, vid


# ---------------------------------------------------------------------------
# Stage 1: frame sampling
# ---------------------------------------------------------------------------


def _probe_duration(path):
    r = subprocess.run(["ffprobe", "-v", "error", "-show_entries", "format=duration", "-of",
                        "default=nw=1:nk=1", str(path)], capture_output=True, text=True, check=True)
    return float(r.stdout.strip())


def read_clip_list(path, device=None, eis_mode=None):
    """Read a clip list CSV. Only `path` is required. Optional columns (T1 manifests use these names):
    device, session, duration_s, ZFOV (or zfov_deg), CASN, LINF, VFOV, EISA (or eis_mode).
    Rows are filtered by `device` and `eis_mode` when those columns exist. The session defaults to
    the parent folder name (a 'checkerboard_' prefix is dropped), the clip name to the file stem."""
    rows = list(csv.DictReader(open(path)))
    clips = []
    for r in rows:
        if device and r.get("device") and r["device"] != device:
            continue
        em = r.get("EISA") or r.get("eis_mode")
        if eis_mode and em and em != eis_mode:
            continue
        p = Path(remap_calf_path(r["path"]))
        zf = r.get("ZFOV") or r.get("zfov_deg")
        dur = r.get("duration_s")
        clips.append({
            "device": r.get("device") or device, "path": str(p), "clip": p.stem,
            "session": r.get("session") or p.parent.name.replace("checkerboard_", ""),
            "duration_s": float(dur) if dur else _probe_duration(p),
            "VFOV": r.get("VFOV", ""), "ZFOV": float(zf) if zf else None,
            "CASN": r.get("CASN", ""), "LINF": r.get("LINF", ""), "EISA": em or eis_mode,
        })
    if not clips:
        raise SystemExit(f"no clips for device={device} eis_mode={eis_mode} in {path}")
    return clips


def n_samples(duration, rate=3.0, nmin=30, nmax=150):
    return int(min(nmax, max(nmin, round(duration * rate))))


def extract_frames(clip, frames_dir):
    d = frames_dir / clip["session"] / clip["clip"]
    done = d / "done.json"
    if done.exists():
        return json.load(open(done))
    d.mkdir(parents=True, exist_ok=True)
    n = n_samples(clip["duration_s"])
    fps = n / clip["duration_s"]
    cmd = ["ffmpeg", "-nostdin", "-loglevel", "error", "-y", "-i", clip["path"],
           "-vf", f"fps={fps:.6f}", "-pix_fmt", "gray", "-compression_level", "1",
           str(d / "f%04d.png")]
    t0 = time.time()
    subprocess.run(cmd, check=True)
    files = sorted(p.name for p in d.glob("f*.png"))
    info = {"clip": clip["clip"], "session": clip["session"], "fps_sampled": fps,
            "n_frames": len(files), "files": files,
            "times_s": [(i + 0.5) / fps for i in range(len(files))],
            "decode_s": round(time.time() - t0, 1)}
    json.dump(info, open(done, "w"), indent=1)
    return info


def stage_frames(ctx, workers):
    clips = ctx.clips
    frames_dir = ctx.out / "frames"
    with ProcessPoolExecutor(max_workers=min(workers, 8)) as ex:
        infos = list(ex.map(extract_frames, clips, [frames_dir] * len(clips)))
    for c, i in zip(clips, infos):
        print(f"  {c['session']} {c['clip']}: {i['n_frames']} frames ({i['decode_s']} s)")
    return infos


# ---------------------------------------------------------------------------
# Stage 2: sharpness + corner detection
# ---------------------------------------------------------------------------

SB_FLAGS = None


def _sb_flags(larger=True):
    f = cv2.CALIB_CB_NORMALIZE_IMAGE | cv2.CALIB_CB_EXHAUSTIVE | cv2.CALIB_CB_ACCURACY
    return f | cv2.CALIB_CB_LARGER if larger else f


def laplacian_var(g):
    small = cv2.resize(g, None, fx=0.5, fy=0.5, interpolation=cv2.INTER_AREA)
    return float(cv2.Laplacian(small, cv2.CV_64F).var())


def _sharp_task(path):
    g = cv2.imread(str(path), cv2.IMREAD_GRAYSCALE)
    return laplacian_var(g)


# T29 phase 2: findChessboardCornersSB misses boards whose squares are very large in pixels (the old device's 4K
# frames: 1 board in 60 frames at full size, 60 in 60 at 0.3). Frames wider than the GoPro 2.7K are searched at
# DETECT_WIDTH_2 px wide and the corners are mapped back (then refined at full size by cornerSubPix as before).
# Frames up to 2704 px wide are searched at full size exactly as before.
DETECT_WIDTH_2 = 1152


def detect_scale_2(width):
    """The scale at which a frame `width` px wide is searched for the board: 1 up to 2704 px, else DETECT_WIDTH_2/width."""
    return 1.0 if width <= 2704 else DETECT_WIDTH_2 / width


def _detect_image_2(g):
    """(the image the board is searched in, its scale)."""
    sc = detect_scale_2(g.shape[1])
    return (g, 1.0) if sc == 1.0 else (cv2.resize(g, None, fx=sc, fy=sc, interpolation=cv2.INTER_AREA), sc)


def _frame_width_2(path):
    """Width of a frame file: from the PNG header, else by reading the image."""
    try:
        with open(path, "rb") as f:
            head = f.read(24)
        if head[:8] == b"\x89PNG\r\n\x1a\n":
            return int.from_bytes(head[16:20], "big")
    except OSError:
        pass
    g = cv2.imread(str(path), cv2.IMREAD_GRAYSCALE)
    return g.shape[1] if g is not None else 0


def _cache_kind_2(kind, path):
    """Cache kind of a probe/detection: unchanged for frames searched at full size; tagged with the search width for
    big frames, so answers kept from before the scaling are not reused (keyed by the frame's own width, so the data
    check, which runs without the clips' frame size set, keys them the same way)."""
    return kind if detect_scale_2(_frame_width_2(path)) == 1.0 else f"{kind}_w{DETECT_WIDTH_2}"


def _pattern_probe_task(args):
    path, sizes = args
    g = cv2.imread(str(path), cv2.IMREAD_GRAYSCALE)
    g, _ = _detect_image_2(g)
    found = []
    for (c, r) in sizes:
        ok, _ = cv2.findChessboardCornersSB(g, (c, r), cv2.CALIB_CB_NORMALIZE_IMAGE)
        if ok:
            found.append((c, r))
    return found


# Per-frame results are a pure function of the frame's pixels and the sizes tried, so they are kept by content:
# the data check and the lens measurement look at (mostly) the same frames and the second one reuses the answers.
# Set FRAME_CACHE_ENV to a folder to switch it on (calibrate_rig does, per calibration); unset, nothing is kept.
FRAME_CACHE_ENV = "CHECKERBOARD_FRAME_CACHE"
# Reproducible board detection (ON by default since 2026-11-30; the shared pool stays available). OpenCV's findChessboardCornersSB depends on the earlier
# calls in its process, so with a shared worker pool a borderline frame can be found in one run and not the next
# (frames reach workers in a timing-dependent order). With this set, every probe/detection frame runs in a fresh
# worker process (max_tasks_per_child=1): bit-identical results on every run, at the cost of a process start per
# frame (~3% slower). Turn it off with `run --shared-detection` or CHECKERBOARD_ISOLATED_DETECTION=0 (the
# calibrate_rig driver option isolated_board_detection=False sets that for its jobs).
ISOLATED_ENV = "CHECKERBOARD_ISOLATED_DETECTION"


def _isolated():
    return os.environ.get(ISOLATED_ENV, "1").strip().lower() not in ("0", "false", "no", "off")


def _board_pool(workers):
    """Process pool for board probing/detection: one fresh process per frame when isolated."""
    return ProcessPoolExecutor(max_workers=workers, max_tasks_per_child=1) if _isolated() else ProcessPoolExecutor(max_workers=workers)


def _frame_cached(kind, path, key, fn, arg):
    root = os.environ.get(FRAME_CACHE_ENV)
    if not root:
        return fn(arg)
    h = hashlib.sha256(Path(path).read_bytes()).hexdigest()
    k = hashlib.sha256(json.dumps([kind, key]).encode()).hexdigest()[:16]
    f = Path(root) / h[:2] / f"{h}_{kind}_{k}.json"
    try:
        return json.loads(f.read_text())["result"]
    except (OSError, ValueError, KeyError):
        pass
    res = fn(arg)
    try:
        f.parent.mkdir(parents=True, exist_ok=True)
        tmp = f.with_name(f"{f.name}.{os.getpid()}.tmp")
        tmp.write_text(json.dumps({"result": res}))
        os.replace(tmp, f)
    except OSError:
        pass
    return res


def _pattern_probe_task_cached(args):
    """_pattern_probe_task, kept by the frame's pixels and the sizes. The sizes stay one task, tried in order:
    findChessboardCornersSB depends on the earlier calls in its process (the same frame finds 4x4 when the sizes
    are tried in order and not in reverse), so splitting them across workers would change small sub-sizes."""
    path, sizes = args
    return [tuple(x) for x in _frame_cached(_cache_kind_2("probe_iso" if _isolated() else "probe", path), path, [list(x) for x in sizes], _pattern_probe_task, args)]


def _detect_task_cached(args):
    path, sizes, subpix_win = args
    return _frame_cached(_cache_kind_2("detect_iso" if _isolated() else "detect", path), path, [[list(x) for x in sizes], subpix_win], _detect_task, args)


def grid_regularity(grid):
    """Max |second difference| along rows/cols relative to the local spacing."""
    worst = 0.0
    for ax in (0, 1):
        if grid.shape[ax] < 3:
            continue
        d1 = np.diff(grid, axis=ax)
        sp = np.linalg.norm(d1, axis=2)
        d2 = np.diff(grid, n=2, axis=ax)
        sp2 = 0.5 * (sp[:-1] + sp[1:]) if ax == 0 else 0.5 * (sp[:, :-1] + sp[:, 1:])
        worst = max(worst, float(np.max(np.linalg.norm(d2, axis=2) / np.maximum(sp2, 1e-9))))
    return worst


REGULARITY_THR = 0.3


def trim_grid(grid, thr=REGULARITY_THR, min_rows=3, min_cols=4):
    """Drop outer rows/columns (worst first) until the grid is regular. Returns (grid, row0, col0, n_trim).

    CALIB_CB_LARGER sometimes extends a partial board by a spurious row/column (folded or off the
    board); those make the second differences jump (bimodal: ~0.1 good, 0.6-2 bad)."""
    r0, c0, n = 0, 0, 0
    while grid_regularity(grid) > thr:
        R, C = grid.shape[:2]
        cands = []
        if R - 1 >= min_rows or (R - 1 >= min_cols and C >= min_rows):
            cands += [("r0", grid[1:]), ("r1", grid[:-1])]
        if C - 1 >= min_cols or (C - 1 >= min_rows and R >= min_cols):
            cands += [("c0", grid[:, 1:]), ("c1", grid[:, :-1])]
        cands = [(k, g) for k, g in cands if min(g.shape[:2]) >= min_rows and max(g.shape[:2]) >= min_cols]
        if not cands:
            return None, r0, c0, n
        k, g = min(cands, key=lambda kg: grid_regularity(kg[1]))
        r0 += k == "r0"
        c0 += k == "c0"
        n += 1
        grid = g
    return grid, r0, c0, n


def pattern_ladder(winner, min_cols=4, min_rows=3):
    """Fixed pattern sizes (cols >= rows) no larger than the winner, by descending corner count."""
    wc, wr = max(winner), min(winner)
    sizes = [(c, r) for c in range(min_cols, wc + 1) for r in range(min_rows, wr + 1) if c >= r]
    return sorted(sizes, key=lambda s: (-(s[0] * s[1]), -s[0]))


def _detect_task(args):
    """Largest fixed-size pattern that findChessboardCornersSB finds (sub-grids of partly visible
    boards are valid targets: square size 1 and free per-view poses absorb which part was seen).
    CALIB_CB_LARGER grown from a small seed was tried first and often walked off the board."""
    path, sizes, subpix_win = args
    g = cv2.imread(str(path), cv2.IMREAD_GRAYSCALE)
    gd, sc = _detect_image_2(g)
    found = None
    for (pc, pr) in sizes:
        ok, corners = cv2.findChessboardCornersSB(gd, (pc, pr), _sb_flags(False))
        if ok and corners is not None and corners.shape[0] == pc * pr:
            found = (pc, pr, corners)
            break
    if found is None:
        return {"ok": False, "reason": "not_found"}
    C, R = found[0], found[1]  # corners are row-major with C (pattern width) per row
    c = found[2].reshape(-1, 2).astype(np.float64)
    if sc != 1.0:
        c = (c + 0.5) / sc - 0.5          # pixel centres of the scaled image -> full-size pixels
    if c.shape[0] != R * C:
        return {"ok": False, "reason": "count_mismatch"}
    grid = c.reshape(R, C, 2)
    reg0 = grid_regularity(grid)
    grid, _, _, n_trim = trim_grid(grid)
    if grid is None:
        return {"ok": False, "reason": "irregular_grid", "regularity_raw": reg0}
    R, C = grid.shape[:2]
    c = grid.reshape(-1, 2)
    reg = grid_regularity(grid)
    # cornerSubPix comparison (SB with ACCURACY is already sub-pixel)
    # (only corners at least win+2 px inside the image; others keep the SB position)
    m = 2 * subpix_win + 2
    inside = (c[:, 0] >= m) & (c[:, 0] <= g.shape[1] - 1 - m) & (c[:, 1] >= m) & (c[:, 1] <= g.shape[0] - 1 - m)
    cs = c.copy()
    if inside.any():
        sub = c[inside].astype(np.float32).reshape(-1, 1, 2).copy()
        try:
            cv2.cornerSubPix(g, sub, (subpix_win, subpix_win), (-1, -1),
                             (cv2.TERM_CRITERIA_EPS + cv2.TERM_CRITERIA_MAX_ITER, 50, 1e-3))
            cs[inside] = sub.reshape(-1, 2)
        except cv2.error:
            pass
    return {"ok": True, "rows": int(R), "cols": int(C), "corners_sb": c.tolist(),
            "corners_subpix": cs.tolist(), "regularity": reg, "regularity_raw": reg0, "n_trimmed": n_trim,
            "subpix_shift_med": float(np.median(np.linalg.norm(cs - c, axis=1)))}


def view_descriptor(c, W, H):
    """Pose-ish descriptor of a detection: centroid, scale, shape of the corner spread."""
    m = c.mean(axis=0)
    cov = np.cov((c - m).T)
    ev, evec = np.linalg.eigh(cov)
    ev = np.maximum(ev, 1e-9)
    ang = math.atan2(evec[1, 1], evec[0, 1])
    hull = cv2.convexHull(c.astype(np.float32))
    area = float(cv2.contourArea(hull))
    return np.array([m[0] / W, m[1] / H, math.sqrt(area) / W,
                     0.5 * math.log(ev[1] / ev[0]), math.cos(2 * ang), math.sin(2 * ang)])


def stage_detect(ctx, workers, pattern=None):
    """pattern: optional known inner-corner count (cols, rows), which skips the 4..16 probe."""
    out = ctx.out
    frames_dir = out / "frames"
    clips = ctx.clips
    infos = [json.load(open(frames_dir / c["session"] / c["clip"] / "done.json")) for c in clips]
    paths = []
    for c, i in zip(clips, infos):
        for k, f in enumerate(i["files"]):
            paths.append((c, i, k, frames_dir / c["session"] / c["clip"] / f))
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=workers) as ex:
        sharp = list(ex.map(_sharp_task, [p[3] for p in paths], chunksize=4))
    print(f"  sharpness of {len(paths)} frames in {time.time() - t0:.1f} s")

    # blur rejection relative to each clip's distribution
    keep_sharp = np.zeros(len(paths), bool)
    blur_thr = {}
    for c in clips:
        idx = [j for j, p in enumerate(paths) if p[0]["clip"] == c["clip"]]
        s = np.array([sharp[j] for j in idx])
        thr = 0.7 * float(np.median(s))
        blur_thr[c["clip"]] = thr
        for j in idx:
            keep_sharp[j] = sharp[j] >= thr

    # pattern-size probe on the sharpest frames (2 per clip)
    probe = []
    for c in clips:
        idx = [j for j, p in enumerate(paths) if p[0]["clip"] == c["clip"]]
        idx = sorted(idx, key=lambda j: -sharp[j])[:2]
        probe += idx
    sizes = [(cc, rr) for cc in range(4, 17) for rr in range(4, 17) if cc >= rr]
    if pattern:
        # known board: probe only that size and its sub-sizes (much faster than 4..16 x 4..16)
        sizes = [(cc, rr) for cc in range(4, max(pattern) + 1) for rr in range(4, min(pattern) + 1) if cc >= rr]
    t0 = time.time()
    probe_cache = ctx.run_dir / "pattern_probe.json"
    probe_files = [str(paths[j][3]) for j in probe]
    cached = json.load(open(probe_cache)) if probe_cache.exists() else None
    probe_width = (DETECT_WIDTH_2 if probe_files and detect_scale_2(_frame_width_2(probe_files[0])) != 1.0 else None)
    if (cached and cached.get("files") == probe_files and cached.get("sizes") == [list(x) for x in sizes]
            and bool(cached.get("isolated", False)) == _isolated()
            and cached.get("detect_width") == probe_width):
        found = [[tuple(s) for s in f] for f in cached["found"]]
    else:
        with _board_pool(workers) as ex:
            found = list(ex.map(_pattern_probe_task_cached, [(paths[j][3], sizes) for j in probe]))
        json.dump({"files": probe_files, "sizes": sizes, "found": found, "isolated": _isolated(),
                   **({} if probe_width is None else {"detect_width": probe_width})}, open(probe_cache, "w"))
    hist = {}
    largest = []
    for f in found:
        if f:
            big = max(f, key=lambda s: (s[0] * s[1], s[0]))
            largest.append(big)
            hist[f"{big[0]}x{big[1]}"] = hist.get(f"{big[0]}x{big[1]}", 0) + 1
    print(f"  pattern probe on {len(probe)} sharpest frames in {time.time() - t0:.1f} s: largest-found histogram {hist}")
    # consistent winner = the largest pattern found in at least 2 frames
    cand = sorted({tuple(s) for s in largest}, key=lambda s: -(s[0] * s[1]))
    winner = None
    for s in cand:
        n_ge = sum(1 for b in largest if b[0] >= s[0] and b[1] >= s[1])
        if n_ge >= 2:
            winner = s
            break
    if winner is None and pattern:
        winner = tuple(pattern)
    if winner is None:
        raise RuntimeError("no checkerboard pattern found on the sharpest frames")
    print(f"  pattern winner (inner corners, cols x rows): {winner[0]}x{winner[1]}")

    # full detection on sharp frames: the largest fixed-size (sub-)grid per frame
    min_pattern = (4, 3)
    ladder = pattern_ladder(winner, *min_pattern)
    todo = [j for j in range(len(paths)) if keep_sharp[j]]
    t0 = time.time()
    with _board_pool(workers) as ex:
        det = list(ex.map(_detect_task_cached, [(paths[j][3], ladder, 11) for j in todo], chunksize=1))
    print(f"  detection on {len(todo)} sharp frames in {time.time() - t0:.1f} s")

    records = []
    det_by = dict(zip(todo, det))
    for j, (c, info, k, path) in enumerate(paths):
        rec = {"clip": c["clip"], "session": c["session"], "frame_file": str(path.relative_to(out)),
               "time_s": info["times_s"][k], "sharpness": sharp[j], "blur_threshold": blur_thr[c["clip"]],
               "status": "blurred"}
        if j in det_by:
            d = det_by[j]
            if not d["ok"]:
                rec["status"] = d["reason"]
            else:
                big, small = max(d["rows"], d["cols"]), min(d["rows"], d["cols"])
                rec.update({k2: d[k2] for k2 in ("rows", "cols", "corners_sb", "corners_subpix",
                                                 "regularity", "regularity_raw", "n_trimmed",
                                                 "subpix_shift_med")})
                if big > max(winner) or small > min(winner):
                    rec["status"] = "inconsistent_size"
                elif d["regularity"] > REGULARITY_THR:
                    rec["status"] = "irregular_grid"
                elif d["rows"] * d["cols"] < 12:
                    rec["status"] = "too_few_corners"
                else:
                    rec["status"] = "detected"
        records.append(rec)

    # near-duplicate rejection within each clip (descriptor distance)
    for c in clips:
        idx = [j for j, r in enumerate(records) if r["clip"] == c["clip"] and r["status"] == "detected"]
        idx = sorted(idx, key=lambda j: -records[j]["sharpness"])
        kept = []
        for j in idx:
            dsc = view_descriptor(np.array(records[j]["corners_sb"]), W_DEFAULT, H_DEFAULT)
            records[j]["descriptor"] = dsc.tolist()
            dist = min([np.linalg.norm((dsc - records[i]["descriptor"]) * [1, 1, 1, 0.3, 0.3, 0.3]) for i in kept],
                       default=1e9)
            if dist < 0.025:
                records[j]["status"] = "near_duplicate"
            else:
                kept.append(j)

    summary = {"pattern_probe_histogram": hist, "pattern_winner_cols_rows": list(winner),
               "pattern_given": list(pattern) if pattern else None,
               "probe_frames": len(probe), "min_pattern": list(min_pattern), "run": ctx.describe(),
               "detection_ladder": [list(x) for x in ladder],
               "status_counts": {}}
    for r in records:
        summary["status_counts"][r["status"]] = summary["status_counts"].get(r["status"], 0) + 1
    json.dump({"summary": summary, "records": records}, open(ctx.run_dir / "detections.json", "w"))
    print(f"  status counts: {summary['status_counts']}")
    return summary


# ---------------------------------------------------------------------------
# T30 (2026-12-07): dense scan of every k-th frame + a coverage/pose picker (opt-in: `run --scan`)
# ---------------------------------------------------------------------------
# The default path above samples 3 frames/s, rejects blur with a whole-frame Laplacian (on pool clips the textured
# floor dominates it: frames with no board scored 5x "sharper" than board frames), drops near-duplicates within a clip
# and keeps at most 40 views per clip in clip order. The scan path instead:
#   1. scans every k-th frame of every clip at SCAN_WIDTH_2 px wide (one fresh process per clip segment, frames in
#      order, so the result is the same on every run) with findChessboardCornersSBWithMeta + CALIB_CB_LARGER from a
#      small seed, so boards cut by the picture edge or the image circle count with every corner that is visible;
#   2. measures the board's own sharpness (cv2.estimateChessboardSharpness: edge width in px) instead of the frame's;
#   3. picks views over the whole setting (all clips together): drops near-duplicate poses, then greedily takes the
#      view that adds the most rarely covered picture cells and the most new pose (place, size, tilt), up to a cap;
#   4. extracts only the picked frames at full size, where the existing ladder detection runs, extended with
#      CALIB_CB_LARGER when the ladder found only part of the board.
# The fit and the report are unchanged (no per-clip cap: the picker already balanced the views).

SCAN_WIDTH_2 = 900             # scan picture width (px); 1/3 of the GoPro 2.7K (~0.11 s per frame, board found in
                               # 38-40 of 40 test frames per setting, 2026-12-07)
SCAN_SEED_2 = (4, 3)           # smallest grid the scan looks for; CALIB_CB_LARGER grows it to every visible corner
SCAN_SEGMENT_2 = 1800          # frames per scan task (long clips are split so they do not hold up the run)
SCAN_STEP_2 = 3                # default: every 3rd frame (20 per second at 60 fps); 1 = every frame
SCAN_MAX_VIEWS_2 = 120         # default cap on the picked views of one setting (--max-views overrides)
SCAN_BLUR_FACTOR_2 = 1.5       # board edge width above this x the setting's median = blurred
SCAN_DUP_THR_2 = 0.025         # near-duplicate pose: weighted descriptor distance (as stage_detect)
SCAN_DUP_W_2 = np.array([1, 1, 1, 0.3, 0.3, 0.3])
SCAN_GRID_2 = (16, 9)          # coverage cells (as coverage())
SCAN_VERSION_2 = 2


def _scan_flags_2():
    return cv2.CALIB_CB_NORMALIZE_IMAGE | cv2.CALIB_CB_EXHAUSTIVE | cv2.CALIB_CB_LARGER


def video_info_2(path):
    """{n_frames, fps, fps_num, fps_den, width, height} of a video (ffprobe), or None when it cannot be read."""
    r = subprocess.run(["ffprobe", "-v", "error", "-select_streams", "v:0", "-show_entries",
                        "stream=width,height,r_frame_rate,nb_frames:format=duration", "-of", "json", str(path)],
                       capture_output=True, text=True)
    try:
        j = json.loads(r.stdout)
        s = j["streams"][0]
        num, den = (int(x) for x in s["r_frame_rate"].split("/"))
        fps = num / den
        n = int(s.get("nb_frames") or 0) or int(round(float(j["format"]["duration"]) * fps))
        return {"n_frames": n, "fps": fps, "fps_num": num, "fps_den": den, "width": int(s["width"]),
                "height": int(s["height"])}
    except (ValueError, KeyError, IndexError, TypeError, ZeroDivisionError):
        return None


def scan_size_2(W, H, width=SCAN_WIDTH_2):
    """(scan width, scan height): W x H scaled to `width` (never up), both even."""
    sc = min(1.0, width / W)
    return max(2, int(round(W * sc / 2)) * 2), max(2, int(round(H * sc / 2)) * 2)


def clip_identity_2(path):
    """A cheap identity of a video file: size, modification time and the hash of its first MiB."""
    p = Path(path)
    st = p.stat()
    with open(p, "rb") as f:
        head = hashlib.sha256(f.read(1 << 20)).hexdigest()[:16]
    return [st.st_size, st.st_mtime_ns, head]


def grid_cells_2(c, W, H, grid=SCAN_GRID_2):
    """Sorted coverage-cell indices (row-major over grid=(nx, ny)) touched by the corners c (N x 2, full-size px)."""
    nx, ny = grid
    gx = np.clip((c[:, 0] / W * nx).astype(int), 0, nx - 1)
    gy = np.clip((c[:, 1] / H * ny).astype(int), 0, ny - 1)
    return sorted({int(v) for v in gy * nx + gx})


def scan_frame_2(gs, W, H, pattern=None):
    """Board search in one scan picture gs (gray, scan size). Returns a row without frame number/time:
    {st: ok|not_found|count_mismatch|irregular_grid|oversize|too_few_corners, rows, cols, edge, desc, cells, bbox}."""
    sh, sw = gs.shape[:2]
    ok, c, meta = cv2.findChessboardCornersSBWithMeta(gs, SCAN_SEED_2, _scan_flags_2())
    if not ok or c is None or meta is None:
        return {"st": "not_found"}
    R, C = (int(x) for x in meta.shape[:2])
    c = c.reshape(-1, 2).astype(np.float64)
    grid = trim_grid(c.reshape(R, C, 2))[0] if c.shape[0] == R * C else None
    if grid is None:
        # CALIB_CB_LARGER can grow off the board into another regular pattern (a dotted wall panel, 2026-12-07):
        # the board is there, so look for a fixed-size part of it (the full-size detection of a picked frame finds the rest)
        st = "irregular_grid" if c.shape[0] == R * C else "count_mismatch"
        for size in ([tuple(pattern)] if pattern else []) + [(6, 4), SCAN_SEED_2]:
            ok, c2 = cv2.findChessboardCornersSB(gs, (max(size), min(size)), cv2.CALIB_CB_NORMALIZE_IMAGE)
            if ok and c2 is not None and len(c2) == size[0] * size[1]:
                grid = trim_grid(c2.reshape(min(size), max(size), 2).astype(np.float64))[0]
                if grid is not None:
                    break
        if grid is None:
            return {"st": st}
    R, C = grid.shape[:2]
    if pattern and (max(R, C) > max(pattern) or min(R, C) > min(pattern)):
        return {"st": "oversize", "rows": R, "cols": C}
    if R * C < 12:
        return {"st": "too_few_corners", "rows": R, "cols": C}
    cs = grid.reshape(-1, 2)
    try:
        sharp = cv2.estimateChessboardSharpness(gs, (C, R), cs.astype(np.float32).reshape(-1, 1, 2))
        edge = float(sharp[0][0]) * W / sw
    except cv2.error:
        edge = float("nan")
    full = np.column_stack([(cs[:, 0] + 0.5) * W / sw - 0.5, (cs[:, 1] + 0.5) * H / sh - 0.5])
    return {"st": "ok", "rows": int(R), "cols": int(C), "edge": round(edge, 3),
            "desc": [round(float(x), 5) for x in view_descriptor(full, W, H)],
            "cells": grid_cells_2(full, W, H),
            "bbox": [round(float(full[:, 0].min()), 1), round(float(full[:, 1].min()), 1),
                     round(float(full[:, 0].max()), 1), round(float(full[:, 1].max()), 1)]}


def _scan_cache_file_2(out, key):
    root = os.environ.get(FRAME_CACHE_ENV)
    base = Path(root) / "scan" if root else Path(out) / "frames_scan" / "_scan_cache"
    return base / key[:2] / f"{key}.json"


def _scan_segment_task_2(args):
    """Scans frames n0 <= n < n1 (every `step`-th, counted from 0) of one video in this process, in order.
    Returns {"rows": [...], "decoded": int, "error": str|None}; cached by the file identity and the settings."""
    path, n0, n1, step, info, pattern, out = args
    key = hashlib.sha256(json.dumps([SCAN_VERSION_2, clip_identity_2(path), n0, n1, step, SCAN_WIDTH_2,
                                     list(SCAN_SEED_2), int(_scan_flags_2()), list(pattern) if pattern else None,
                                     cv2.__version__]).encode()).hexdigest()
    cf = _scan_cache_file_2(out, key)
    try:
        return json.loads(cf.read_text())
    except (OSError, ValueError):
        pass
    W, H = info["width"], info["height"]
    sw, sh = scan_size_2(W, H)
    num, den = info["fps_num"], info["fps_den"]
    t0 = (n0 - 0.5) * den / num
    t1 = (n1 - 0.5) * den / num
    vf = (f"select='gte(t\\,{t0:.6f})*lt(t\\,{t1:.6f})*not(mod(round(t*{num}/{den})\\,{step}))',"
          f"scale={sw}:{sh}:flags=area,format=gray,showinfo")
    cmd = ["ffmpeg", "-nostdin", "-hide_banner", "-loglevel", "info", "-threads", "2"]
    if t0 > 1.0:
        cmd += ["-ss", f"{t0 - 1.0:.6f}"]
    cmd += ["-copyts", "-i", str(path), "-an", "-vf", vf, "-fps_mode", "passthrough", "-f", "rawvideo",
            "-pix_fmt", "gray", "-"]
    import tempfile
    rows, err = [], None
    with tempfile.TemporaryFile() as log:
        p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=log)
        nbytes = sw * sh
        frames = []
        while True:
            buf = p.stdout.read(nbytes)
            if len(buf) < nbytes:
                break
            frames.append(scan_frame_2(np.frombuffer(buf, np.uint8).reshape(sh, sw), W, H, pattern))
        rc = p.wait()
        log.seek(0)
        times = [float(x.split(b"pts_time:")[1].split()[0]) for x in log.read().splitlines()
                 if b"Parsed_showinfo" in x and b"pts_time:" in x]
    if rc != 0:
        err = f"ffmpeg exit {rc}"
    if len(times) != len(frames):
        err = (err or "") + f" (frame times {len(times)} != frames {len(frames)})"
        times = (times + [float("nan")] * len(frames))[:len(frames)]
    for t, r in zip(times, frames):
        n = int(round(t * num / den)) if t == t else -1
        rows.append({"n": n, "t": round(t, 4), **r})
    res = {"rows": rows, "decoded": len(frames), "error": err}
    if err is None:
        try:
            cf.parent.mkdir(parents=True, exist_ok=True)
            tmp = cf.with_name(f"{cf.name}.{os.getpid()}.tmp")
            tmp.write_text(json.dumps(res))
            os.replace(tmp, cf)
        except OSError:
            pass
    return res


def log_worker_death_2(operation, error, **context):
    """One record in the error log (CLICKER_ERROR_LOG, else docs/error.log) through run_calibrate_job.log_error."""
    path = Path(os.environ.get("CLICKER_ERROR_LOG") or (REPO / "docs" / "error.log"))
    try:
        import importlib.util
        spec = importlib.util.spec_from_file_location("run_calibrate_job", Path(__file__).resolve().parent / "run_calibrate_job.py")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        mod.log_error(path, operation, error, **context)
    except Exception as e:  # noqa: BLE001 - logging must never stop the measurement
        print(f"  (could not write the error log {path}: {type(e).__name__}: {e})", flush=True)


def robust_map_2(fn, tasks, workers, isolated=True, retries=2, operation="checkerboard board search"):
    """[fn(t) for t in tasks] in a process pool that survives a worker dying. A dead worker (segfault, out-of-memory
    kill, ...) breaks the whole pool (BrokenProcessPool) and every unfinished task with it, so the unfinished tasks run
    again in a new pool, and in the last round each one alone. A task whose worker dies every time gives None. Every
    round with a death is written to the error log (2026-12-03: two OpenCV segfaults at a register-only instruction on
    one CPU core took a whole data check down; the frames themselves were fine)."""
    from concurrent.futures.process import BrokenProcessPool
    results = [None] * len(tasks)
    todo = list(range(len(tasks)))
    for attempt in range(retries + 1):
        if not todo:
            break
        alone = attempt == retries
        failed, dead = [], []
        groups = [[i] for i in todo] if alone else [todo]
        for grp in groups:
            kw = {"max_tasks_per_child": 1} if isolated else {}
            with ProcessPoolExecutor(max_workers=1 if alone else max(1, workers), **kw) as ex:
                futs = {i: ex.submit(fn, tasks[i]) for i in grp}
                for i, f in futs.items():
                    try:
                        results[i] = f.result()
                    except BrokenProcessPool as e:
                        failed.append(i)
                        dead.append(e)
                exitcodes = sorted({p.exitcode for p in (getattr(ex, "_processes", None) or {}).values()
                                    if p.exitcode not in (None, 0)})
        if failed:
            print(f"  WARNING: a worker process died (exit codes {exitcodes or 'unknown'}); running {len(failed)} "
                  "unfinished task(s) again", flush=True)
            log_worker_death_2(operation, dead[0], attempt=attempt + 1, unfinished=len(failed), of=len(tasks),
                               worker_exit_codes=exitcodes, retried=attempt < retries,
                               first_tasks=[str(tasks[i][0] if isinstance(tasks[i], (tuple, list)) else tasks[i])[:300]
                                            for i in failed[:5]],
                               hint="a negative exit code is the signal (-11 segfault, -9 killed, e.g. out of memory); "
                                    "the kernel log (journalctl -k) names the process, the library and the CPU core")
        todo = failed
    return results


def pick_views_2(cands, W, H, max_views=SCAN_MAX_VIEWS_2, blur_factor=SCAN_BLUR_FACTOR_2, dup_thr=SCAN_DUP_THR_2,
                 grid=SCAN_GRID_2, div_scale=0.15):
    """Choose board views from scan rows (all clips of one setting together). Each candidate is a dict with at least
    st, edge, desc, cells (scan_frame_2) and an `order` key that breaks ties (clip order, frame number). Sets
    cand["pick"] to picked | blurred | near_duplicate | cap and returns the picked candidates in pick order.

    Blur: board edge width above blur_factor x the median of the found boards. Then greedy: the next view is the one
    with the largest (sum over its cells of 1 / (1 + views already covering the cell) + min(pose distance to the
    picked views / div_scale, 1)) x sharpness weight, so rarely covered parts of the picture (edges, corners) and new
    places, sizes and tilts come first; a view closer than dup_thr in pose to a picked one is a near-duplicate."""
    ok = [c for c in cands if c.get("st") == "ok"]
    for c in cands:
        c.pop("pick", None)
    if not ok:
        return []
    edges = np.array([c["edge"] if c["edge"] == c["edge"] else np.inf for c in ok], float)
    finite = edges[np.isfinite(edges)]
    med = float(np.median(finite)) if finite.size else 1.0
    sharp = [c for c, e in zip(ok, edges) if e <= blur_factor * med]
    for c, e in zip(ok, edges):
        if e > blur_factor * med:
            c["pick"] = "blurred"
    if not sharp:
        return []
    sharp.sort(key=lambda c: c["order"])
    nc = grid[0] * grid[1]
    M = np.zeros((len(sharp), nc), np.float64)
    for i, c in enumerate(sharp):
        M[i, c["cells"]] = 1.0
    D = np.array([c["desc"] for c in sharp], float) * SCAN_DUP_W_2
    qual = np.clip(med / np.array([max(c["edge"], 1e-6) for c in sharp]), 0.5, 1.0)
    cover = np.zeros(nc)
    dmin = np.full(len(sharp), np.inf)
    alive = np.ones(len(sharp), bool)
    picked = []
    while alive.any() and len(picked) < max_views:
        gain = M @ (1.0 / (1.0 + cover))
        div = np.minimum(dmin / div_scale, 1.0)
        score = np.where(alive, (gain + div) * qual, -np.inf)
        j = int(np.argmax(score))           # ties: the first in clip/frame order
        picked.append(j)
        alive[j] = False
        sharp[j]["pick"] = "picked"
        cover += M[j]
        dmin = np.minimum(dmin, np.linalg.norm(D - D[j], axis=1))
        dup = alive & (dmin < dup_thr)
        for i in np.nonzero(dup)[0]:
            sharp[i]["pick"] = "near_duplicate"
        alive &= ~dup
    for i in np.nonzero(alive)[0]:
        sharp[i]["pick"] = "cap"
    return [sharp[j] for j in picked]


def scan_board_size_2(cands, min_share=0.02):
    """The board's inner-corner count (cols, rows) from scan rows: the largest grid that at least min_share of the found
    boards (and at least 2) reach in both directions. The pattern probe of stage_detect asks for 2 of ~30 frames; over
    thousands of scanned frames a few grids that grew off the board (2026-12-07: 9x7 on a 9x6 board, from a dotted wall
    panel) must not set the size."""
    sizes = [(max(c["rows"], c["cols"]), min(c["rows"], c["cols"])) for c in cands if c.get("st") == "ok"]
    need = max(2, int(math.ceil(min_share * len(sizes))))
    for s in sorted(set(sizes), key=lambda s: (-(s[0] * s[1]), -s[0])):
        if sum(1 for b in sizes if b[0] >= s[0] and b[1] >= s[1]) >= need:
            return list(s)
    return None


def _extract_pick_task_2(args):
    """One full-size gray PNG of frame n of a video (exact frame: selected by its time)."""
    path, n, num, den, target = args
    target = Path(target)
    if target.exists() and target.stat().st_size > 0:
        return str(target)
    t = n * den / num
    lo = (n - 0.5) * den / num
    cmd = ["ffmpeg", "-nostdin", "-loglevel", "error", "-threads", "2"]
    if t > 1.0:
        cmd += ["-ss", f"{t - 1.0:.6f}"]
    tmp = target.with_name(f"tmp_{os.getpid()}_{target.name}")
    cmd += ["-copyts", "-i", str(path), "-an", "-vf", f"select='gte(t\\,{lo:.6f})',format=gray", "-frames:v", "1",
            "-fps_mode", "passthrough", "-compression_level", "1", "-y", str(tmp)]
    subprocess.run(cmd, check=True)
    os.replace(tmp, target)
    return str(target)


def stage_scan_2(ctx, workers, pattern=None, step=None, max_views=None):
    """Scan, pick and extract (see the T30 note above). Writes <run>/scan.json and the picked frames under
    <out>/frames_scan/<session>/<clip>/n<frame>.png. Returns the summary."""
    step = int(step or getattr(ctx, "scan_step", None) or SCAN_STEP_2)
    max_views = int(max_views or ctx.max_views or SCAN_MAX_VIEWS_2)
    t_start = time.time()
    tasks, owners, clips_info, skipped = [], [], [], []
    for k, c in enumerate(ctx.clips):
        info = video_info_2(c["path"])
        if info is None:
            skipped.append({"clip": c["clip"], "path": c["path"], "reason": "not a readable video"})
            print(f"  SKIPPED {c['clip']}: not a readable video", flush=True)
            continue
        clips_info.append({"clip": c["clip"], "session": c["session"], "path": c["path"], **info})
        for n0 in range(0, info["n_frames"], SCAN_SEGMENT_2):
            # the scan does not depend on the board size (oversized grids are dropped below), so the data check's scan
            # is reused by the lens measurement through the frame cache whatever size each was given
            tasks.append((c["path"], n0, min(info["n_frames"], n0 + SCAN_SEGMENT_2), step, info, None, str(ctx.out)))
            owners.append(k)
    if not clips_info:
        raise RuntimeError("none of the checkerboard videos could be read")
    print(f"  scanning {sum(ci_['n_frames'] for ci_ in clips_info)} frames of {len(clips_info)} clips (every {step}"
          f"{'th' if step > 3 else ('rd' if step == 3 else ('nd' if step == 2 else 'st'))} frame) at "
          f"{scan_size_2(clips_info[0]['width'], clips_info[0]['height'])[0]} px wide in {len(tasks)} tasks", flush=True)
    res = robust_map_2(_scan_segment_task_2, tasks, workers)
    cands, errors = [], []
    for k_task, (t, r) in enumerate(zip(tasks, res)):
        c = ctx.clips[owners[k_task]]
        if r is None or r.get("error"):
            errors.append({"clip": c["clip"], "frames": [t[1], t[2]], "error": "worker died" if r is None else r["error"]})
        for row in (r or {}).get("rows", []):
            cands.append({**row, "clip": c["clip"], "session": c["session"], "path": c["path"],
                          "order": (owners[k_task], row["n"])})
    W, H = clips_info[0]["width"], clips_info[0]["height"]
    winner = list(pattern) if pattern else scan_board_size_2(cands)
    if winner:
        # a grid larger than the board grew off it (CALIB_CB_LARGER into another regular pattern): not a candidate
        for c in cands:
            if c["st"] == "ok" and (max(c["rows"], c["cols"]) > max(winner) or min(c["rows"], c["cols"]) > min(winner)):
                c["st"] = "oversize"
    picks = pick_views_2(cands, W, H, max_views=max_views)
    counts = {}
    for c in cands:
        k = c.get("pick") or c["st"]
        counts[k] = counts.get(k, 0) + 1
    # extract the picks at full size
    info_by = {ci_["clip"]: ci_ for ci_ in clips_info}
    ext = []
    for c in picks:
        d = ctx.out / "frames_scan" / c["session"] / c["clip"]
        d.mkdir(parents=True, exist_ok=True)
        ii = info_by[c["clip"]]
        ext.append((c["path"], c["n"], ii["fps_num"], ii["fps_den"], str(d / f"n{c['n']:06d}.png")))
    from concurrent.futures import ThreadPoolExecutor
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=max(1, min(8, workers))) as ex:
        files = list(ex.map(_extract_pick_task_2, ext))
    print(f"  extracted {len(files)} picked frames at full size in {time.time() - t0:.1f} s", flush=True)
    keep = ("n", "t", "st", "rows", "cols", "edge", "cells", "bbox", "pick")
    summary = {"version": SCAN_VERSION_2, "step": step, "scan_width": SCAN_WIDTH_2, "max_views": max_views,
               "frame_size": [W, H], "clips": clips_info, "skipped": skipped, "errors": errors,
               "frames_scanned": len(cands), "counts": counts, "winner_cols_rows": winner,
               "seconds": round(time.time() - t_start, 1),
               "picks": [{**{k: c.get(k) for k in keep}, "clip": c["clip"], "session": c["session"],
                          "desc": c["desc"], "frame_file": str(Path(f).relative_to(ctx.out))}
                         for c, f in zip(picks, files)],
               "frames": [{k: c.get(k) for k in ("clip", "n", "st", "edge", "pick", "bbox")} for c in cands]}
    json.dump(summary, open(ctx.run_dir / "scan.json", "w"))
    print(f"  scan: {len(cands)} frames scanned, counts {counts}, {len(picks)} views picked, "
          f"grid {winner} ({summary['seconds']} s)", flush=True)
    if errors:
        print(f"  WARNING: {len(errors)} scan task(s) failed: {errors[:3]}", flush=True)
    return summary


def _grid_result_2(g, grid, reg0, n_trim, subpix_win):
    """The detection record of a full-size grid (as _detect_task: SB corners + the cornerSubPix comparison)."""
    R, C = grid.shape[:2]
    c = grid.reshape(-1, 2)
    m = 2 * subpix_win + 2
    inside = (c[:, 0] >= m) & (c[:, 0] <= g.shape[1] - 1 - m) & (c[:, 1] >= m) & (c[:, 1] <= g.shape[0] - 1 - m)
    cs = c.copy()
    if inside.any():
        sub = c[inside].astype(np.float32).reshape(-1, 1, 2).copy()
        try:
            cv2.cornerSubPix(g, sub, (subpix_win, subpix_win), (-1, -1),
                             (cv2.TERM_CRITERIA_EPS + cv2.TERM_CRITERIA_MAX_ITER, 50, 1e-3))
            cs[inside] = sub.reshape(-1, 2)
        except cv2.error:
            pass
    return {"ok": True, "rows": int(R), "cols": int(C), "corners_sb": c.tolist(), "corners_subpix": cs.tolist(),
            "regularity": grid_regularity(grid), "regularity_raw": reg0, "n_trimmed": n_trim,
            "subpix_shift_med": float(np.median(np.linalg.norm(cs - c, axis=1)))}


def _detect_task_2(args):
    """_detect_task (the largest fixed-size sub-grid of the ladder), then CALIB_CB_LARGER seeded with what it found
    (or with SCAN_SEED_2 when the ladder found nothing): a board cut by the picture edge often shows more corners than
    any fixed size the ladder can confirm. The larger grid is kept when it is regular and within the full pattern."""
    path, sizes, subpix_win = args
    d = _detect_task((path, sizes, subpix_win))
    full = max(sizes, key=lambda s: s[0] * s[1])
    if d.get("ok") and d["rows"] * d["cols"] >= full[0] * full[1]:
        return {**d, "grown": False}
    g = cv2.imread(str(path), cv2.IMREAD_GRAYSCALE)
    gd, sc = _detect_image_2(g)
    seed = (max(d["rows"], d["cols"]), min(d["rows"], d["cols"])) if d.get("ok") else SCAN_SEED_2
    ok, c, meta = cv2.findChessboardCornersSBWithMeta(gd, seed, _sb_flags(True))
    if not ok or c is None or meta is None:
        return {**d, "grown": False}
    R, C = (int(x) for x in meta.shape[:2])
    c = c.reshape(-1, 2).astype(np.float64)
    if c.shape[0] != R * C:
        return {**d, "grown": False}
    if sc != 1.0:
        c = (c + 0.5) / sc - 0.5
    grid0 = c.reshape(R, C, 2)
    reg0 = grid_regularity(grid0)
    grid, _, _, n_trim = trim_grid(grid0)
    if grid is None:
        return {**d, "grown": False}
    R, C = grid.shape[:2]
    if max(R, C) > max(full) or min(R, C) > min(full) or (d.get("ok") and R * C <= d["rows"] * d["cols"]):
        return {**d, "grown": False}
    return {**_grid_result_2(g, grid, reg0, n_trim, subpix_win), "grown": True}


def _detect_task_2_cached(args):
    path, sizes, subpix_win = args
    kind = _cache_kind_2("detect2_iso" if _isolated() else "detect2", path)
    return _frame_cached(kind, path, [[list(x) for x in sizes], subpix_win], _detect_task_2, args)


def stage_detect_2(ctx, workers, pattern=None):
    """Full-size detection on the picked frames of stage_scan_2 (no blur, duplicate or per-clip step: the picker did
    them). Writes detections.json in stage_detect's format (status `detected` = used)."""
    scan = json.load(open(ctx.run_dir / "scan.json"))
    winner = tuple(pattern) if pattern else (tuple(scan["winner_cols_rows"]) if scan.get("winner_cols_rows") else None)
    if winner is None:
        raise RuntimeError("no checkerboard was found in the videos")
    winner = (max(winner), min(winner))
    print(f"  pattern (inner corners, cols x rows): {winner[0]}x{winner[1]}"
          f"{' (given)' if pattern else ' (largest grid the scan saw)'}", flush=True)
    min_pattern = (4, 3)
    ladder = pattern_ladder(winner, *min_pattern)
    picks = scan["picks"]
    t0 = time.time()
    det = robust_map_2(_detect_task_2_cached, [(ctx.out / p["frame_file"], ladder, 11) for p in picks], workers,
                       isolated=_isolated())
    print(f"  detection on {len(picks)} picked frames in {time.time() - t0:.1f} s", flush=True)
    W, H = scan["frame_size"]
    records = []
    for p, d in zip(picks, det):
        rec = {"clip": p["clip"], "session": p["session"], "frame_file": p["frame_file"], "time_s": p["t"],
               "frame_number": p["n"], "scan_edge_px": p["edge"], "scan_grid": [p["rows"], p["cols"]],
               "sharpness": None, "blur_threshold": None, "status": "not_found"}
        if d is None:
            rec["status"] = "worker_died"
        elif not d["ok"]:
            rec["status"] = d["reason"]
        else:
            big, small = max(d["rows"], d["cols"]), min(d["rows"], d["cols"])
            rec.update({k: d[k] for k in ("rows", "cols", "corners_sb", "corners_subpix", "regularity",
                                          "regularity_raw", "n_trimmed", "subpix_shift_med", "grown")})
            if big > winner[0] or small > winner[1]:
                rec["status"] = "inconsistent_size"
            elif d["regularity"] > REGULARITY_THR:
                rec["status"] = "irregular_grid"
            elif d["rows"] * d["cols"] < 12:
                rec["status"] = "too_few_corners"
            else:
                rec["status"] = "detected"
                rec["descriptor"] = view_descriptor(np.array(d["corners_sb"]), W, H).tolist()
        records.append(rec)
    summary = {"pattern_probe_histogram": {}, "pattern_winner_cols_rows": list(winner),
               "pattern_given": list(pattern) if pattern else None, "probe_frames": 0,
               "min_pattern": list(min_pattern), "run": ctx.describe(),
               "detection_ladder": [list(x) for x in ladder], "status_counts": {},
               "scan": {k: scan[k] for k in ("version", "step", "scan_width", "max_views", "frames_scanned", "counts",
                                             "winner_cols_rows", "errors", "skipped", "seconds")},
               "grown_by_larger": sum(1 for r in records if r.get("grown"))}
    for r in records:
        summary["status_counts"][r["status"]] = summary["status_counts"].get(r["status"], 0) + 1
    json.dump({"summary": summary, "records": records}, open(ctx.run_dir / "detections.json", "w"))
    print(f"  status counts: {summary['status_counts']} (grown by CALIB_CB_LARGER: {summary['grown_by_larger']})",
          flush=True)
    return summary


# ---------------------------------------------------------------------------
# Stage 3: views, coverage, fits, held-out selection
# ---------------------------------------------------------------------------


def load_views(ctx, corner_key="corners_sb", max_per_clip=40):
    D = json.load(open(ctx.run_dir / "detections.json"))
    run_clips = {c["clip"] for c in ctx.clips}
    recs = [r for r in D["records"] if r["status"] == "detected" and r["clip"] in run_clips]
    # cap per clip with greedy farthest-point sampling in descriptor space (balance clips)
    by_clip = {}
    for r in recs:
        by_clip.setdefault(r["clip"], []).append(r)
    views = []
    for clip, rs in sorted(by_clip.items()):
        if len(rs) > max_per_clip:
            dsc = np.array([r["descriptor"] for r in rs])
            chosen = [int(np.argmax([r["sharpness"] for r in rs]))]
            dmin = np.linalg.norm(dsc - dsc[chosen[0]], axis=1)
            while len(chosen) < max_per_clip:
                j = int(np.argmax(dmin))
                chosen.append(j)
                dmin = np.minimum(dmin, np.linalg.norm(dsc - dsc[j], axis=1))
            for j in range(len(rs)):
                if j not in chosen:
                    rs[j]["status"] = "clip_cap"
            rs = [rs[j] for j in sorted(chosen)]
        for r in rs:
            R, C = r["rows"], r["cols"]
            jj, ii = np.meshgrid(np.arange(C), np.arange(R))
            obj = np.column_stack([jj.ravel(), ii.ravel(), np.zeros(R * C)]).astype(float)
            views.append({"clip": clip, "session": r["session"], "frame_file": r["frame_file"],
                          "obj": obj, "img": np.array(r[corner_key], float),
                          "img_sb": np.array(r["corners_sb"], float), "rows": R, "cols": C})
    return views, D["summary"]


def coverage(views, W=W_DEFAULT, H=H_DEFAULT, nx=16, ny=9, band=0.15):
    pts = np.concatenate([v["img"] for v in views])
    gx = np.clip((pts[:, 0] / W * nx).astype(int), 0, nx - 1)
    gy = np.clip((pts[:, 1] / H * ny).astype(int), 0, ny - 1)
    occ = np.zeros((ny, nx), int)
    np.add.at(occ, (gy, gx), 1)
    cxs = (np.arange(nx) + 0.5) / nx
    cys = (np.arange(ny) + 0.5) / ny
    X, Y = np.meshgrid(cxs, cys)
    inx = (X < band) | (X > 1 - band)
    iny = (Y < band) | (Y > 1 - band)
    regions = {
        "corner": inx & iny,
        "left_right_edge": inx & ~iny,
        "top_bottom_edge": iny & ~inx,
        "central": (np.abs(X - 0.5) < 1 / 6) & (np.abs(Y - 0.5) < 1 / 6),
    }
    regions["interior_other"] = ~(regions["corner"] | regions["left_right_edge"] |
                                  regions["top_bottom_edge"] | regions["central"])
    # point-based coverage in fine bands as well
    u = pts[:, 0] / W
    v = pts[:, 1] / H
    res = {"grid": [nx, ny], "band_fraction": band, "n_points": int(len(pts)),
           "occupancy": occ.tolist(), "regions": {}}
    for k, m in regions.items():
        res["regions"][k] = {"cells": int(m.sum()), "cells_covered": int((occ[m] > 0).sum()),
                             "fraction_covered": float((occ[m] > 0).mean()), "points": int(occ[m].sum())}
    res["extent_px"] = {"u_min": float(pts[:, 0].min()), "u_max": float(pts[:, 0].max()),
                        "v_min": float(pts[:, 1].min()), "v_max": float(pts[:, 1].max())}
    res["points_within_5pct_of_left_right_edge"] = int(((u < 0.05) | (u > 0.95)).sum())
    res["points_within_5pct_of_top_bottom_edge"] = int(((v < 0.05) | (v > 0.95)).sum())
    warns = []
    if res["regions"]["corner"]["fraction_covered"] < 0.5:
        warns.append("frame corners poorly covered (<50% of corner cells)")
    if res["regions"]["left_right_edge"]["fraction_covered"] < 0.6:
        warns.append("left/right edges poorly covered (<60% of edge cells): SuperView distortion lives there")
    if res["regions"]["top_bottom_edge"]["fraction_covered"] < 0.6:
        warns.append("top/bottom edges poorly covered (<60% of edge cells)")
    res["warnings"] = warns
    return res


def opencv_pinhole_init(views, W, H, fx_eq_fy):
    objs = [v["obj"].astype(np.float32) for v in views]
    imgs = [v["img"].astype(np.float32).reshape(-1, 1, 2) for v in views]
    K0 = np.array([[1500.0, 0, (W - 1) / 2], [0, 1500.0, (H - 1) / 2], [0, 0, 1]])
    flags = cv2.CALIB_USE_INTRINSIC_GUESS
    if fx_eq_fy:
        flags |= cv2.CALIB_FIX_ASPECT_RATIO
    rms, K, dist, rvecs, tvecs = cv2.calibrateCamera(objs, imgs, (W, H), K0, np.zeros(5), flags=flags,
                                                     criteria=(cv2.TERM_CRITERIA_COUNT + cv2.TERM_CRITERIA_EPS, 200, 1e-9))
    dist = dist.ravel()
    p = {"fx": K[0, 0], "fy": K[1, 1], "cx": K[0, 2], "cy": K[1, 2],
         "k1": dist[0], "k2": dist[1], "p1": dist[2], "p2": dist[3], "k3": dist[4]}
    poses = np.array([np.concatenate([r.ravel(), t.ravel()]) for r, t in zip(rvecs, tvecs)])
    return p, poses, float(rms)


GENERIC_SCALE_PX = 1500.0  # angular residual -> px scale of the generic model


def _generic_terms(D):
    return [(i, d - i) for d in range(D + 1) for i in range(d + 1)]


def _generic_design(u, v, terms, W=W_DEFAULT, H=H_DEFAULT):
    U = (np.asarray(u, float) - (W - 1) / 2) / 1000.0
    V = (np.asarray(v, float) - (H - 1) / 2) / 1000.0
    return np.column_stack([U ** i * V ** j for i, j in terms])


def generic_rays(gen, u, v, W=W_DEFAULT, H=H_DEFAULT):
    """Generic central model: pixel -> y-up normalized ray (xn, yn)."""
    M = _generic_design(u, v, [tuple(t) for t in gen["terms"]], W, H)
    return M @ np.asarray(gen["p"]), -(M @ np.asarray(gen["q"]))


def _pnp_best(obj, pts_cv):
    """Planar PnP on y-down normalized points, keeping the better of the two IPPE solutions."""
    best = None
    try:
        n, rvs, tvs, errs = cv2.solvePnPGeneric(obj.astype(np.float64), pts_cv.astype(np.float64), np.eye(3), None,
                                                flags=cv2.SOLVEPNP_IPPE)
        for rv, tv in zip(rvs, tvs):
            pr, _ = cv2.projectPoints(obj.astype(np.float64), rv, tv, np.eye(3), None)
            e = float(np.mean(np.sum((pr.reshape(-1, 2) - pts_cv) ** 2, 1)))
            if tv.ravel()[2] > 0 and (best is None or e < best[0]):
                best = (e, np.concatenate([rv.ravel(), tv.ravel()]))
    except cv2.error:
        pass
    return None if best is None else best[1]


def fit_generic_central(views, D=5, fg=1500.0, W=W_DEFAULT, H=H_DEFAULT, max_nfev=400, loss="soft_l1"):
    """Model-free central camera: ray(u,v) = (P(U,V), Q(U,V), 1) in OpenCV's y-down frame with 2D
    polynomials of total degree D, plus a free 6-dof pose per view. P_10 is fixed at 1000/fg (one
    gauge-like constraint; f is weakly identified by near-frontal boards). Used (1) to reject outlier
    views independently of any lens family and (2) to initialise every family. Pose flips of small grids
    (IPPE ambiguity) are retried with both PnP solutions on the fitted rays."""
    from scipy.optimize import least_squares
    from scipy.sparse import lil_matrix
    terms = _generic_terms(D)
    nt = len(terms)
    k10, k01 = terms.index((1, 0)), terms.index((0, 1))
    free_p = [k for k in range(nt) if k != k10]
    vl = [(v["obj"], v["img"]) for v in views]
    obj, img, vid = stack_views(vl)
    nv = len(views)
    M = _generic_design(img[:, 0], img[:, 1], terms, W, H)
    np_ = 2 * nt - 1

    def unpack(x):
        p = np.zeros(nt); p[k10] = 1000.0 / fg
        p[free_p] = x[:nt - 1]
        return p, x[nt - 1:np_], x[np_:].reshape(nv, 6)

    def fun(x):
        p, q, poses = unpack(x)
        R = rodrigues_batch(poses[:, :3])
        Xc = np.einsum("nij,nj->ni", R[vid], obj) + poses[vid, 3:]
        z = np.where(Xc[:, 2] > 1e-6, Xc[:, 2], 1e-6)
        return (np.column_stack([Xc[:, 0] / z - M @ p, Xc[:, 1] / z - M @ q]) * GENERIC_SCALE_PX).ravel()

    S = lil_matrix((2 * len(vid), np_ + 6 * nv), dtype=np.int8)
    S[:, :np_] = 1
    rows = np.arange(2 * len(vid)); pv = np.repeat(vid, 2)
    for j in range(6):
        S[rows, np_ + 6 * pv + j] = 1
    S = S.tocsr()
    x = np.zeros(np_ + 6 * nv)
    q0 = np.zeros(nt); q0[k01] = 1000.0 / fg
    x[nt - 1:np_] = q0
    for k, (o, g) in enumerate(vl):
        pts = np.column_stack([(g[:, 0] - (W - 1) / 2) / fg, (g[:, 1] - (H - 1) / 2) / fg])
        pose = _pnp_best(o, pts)
        x[np_ + 6 * k: np_ + 6 * k + 6] = pose if pose is not None else [0, 0, 0, 0, 0, 10.0]
    t0 = time.time()
    r = least_squares(fun, x, jac_sparsity=S, method="trf", loss=loss, f_scale=1.0, x_scale="jac",
                      max_nfev=max_nfev, xtol=1e-10, ftol=1e-10)
    x = r.x
    e2 = r.fun.reshape(-1, 2)
    vr = per_view_rms(e2, vid, nv)
    med = float(np.median(vr))
    # retry poses of bad views with both IPPE solutions on the fitted rays, then refit once
    p, q, poses = unpack(x)
    retried = []
    for i in np.nonzero(vr > max(4 * med, 3.0))[0]:
        m = vid == i
        pts = np.column_stack([M[m] @ p, M[m] @ q])
        pose = _pnp_best(vl[i][0], pts)
        if pose is not None:
            x[np_ + 6 * i: np_ + 6 * i + 6] = pose
            retried.append(int(i))
    if retried:
        r = least_squares(fun, x, jac_sparsity=S, method="trf", loss=loss, f_scale=1.0, x_scale="jac",
                          max_nfev=max_nfev // 2, xtol=1e-10, ftol=1e-10)
        x = r.x
        e2 = r.fun.reshape(-1, 2)
        vr = per_view_rms(e2, vid, nv)
    p, q, poses = unpack(x)
    e = np.linalg.norm(e2, axis=1)
    return {"D": D, "fg": fg, "terms": [list(t) for t in terms], "p": p.tolist(), "q": q.tolist(),
            "poses": poses, "per_view_rms": vr.tolist(), "median_err": float(np.median(e)),
            "rms": float(np.sqrt(np.mean(e * e))), "p90_err": float(np.percentile(e, 90)),
            "pose_retried_views": retried, "nfev": int(r.nfev), "seconds": round(time.time() - t0, 1)}


def generic_jacobian(gen, u, v, W=W_DEFAULT, H=H_DEFAULT, eps=0.5):
    """d(ray_cv)/d(pixel) of the generic model, (N, 2, 2), with ray_cv = (P, Q) in the y-down frame."""
    x0, y0 = generic_rays(gen, u - eps, v, W, H); x1, y1 = generic_rays(gen, u + eps, v, W, H)
    x2, y2 = generic_rays(gen, u, v - eps, W, H); x3, y3 = generic_rays(gen, u, v + eps, W, H)
    J = np.empty((len(u), 2, 2))
    J[:, 0, 0] = (x1 - x0) / (2 * eps); J[:, 1, 0] = -(y1 - y0) / (2 * eps)
    J[:, 0, 1] = (x3 - x2) / (2 * eps); J[:, 1, 1] = -(y3 - y2) / (2 * eps)
    return J


def evaluate_heldout_generic(gen, views, W=W_DEFAULT, H=H_DEFAULT, loss="soft_l1"):
    """Held-out score of the generic central model: its rays stay fixed, only the 6-dof pose of each
    held-out view is fitted. Ray residuals are converted to pixels through the local Jacobian of the
    pixel->ray map (first order), so the number is comparable with the lens families' pixel RMS."""
    from scipy.optimize import least_squares
    from scipy.sparse import lil_matrix
    vl = [(v["obj"], v["img"]) for v in views]
    obj, img, vid = stack_views(vl)
    nv = len(views)
    gx, gy_up = generic_rays(gen, img[:, 0], img[:, 1], W, H)
    ray = np.column_stack([gx, -gy_up])
    poses0 = np.zeros((nv, 6))
    for k, (o, g) in enumerate(vl):
        m = vid == k
        pose = _pnp_best(o, ray[m])
        poses0[k] = pose if pose is not None else [0, 0, 0, 0, 0, 10.0]

    def fun(x):
        poses = x.reshape(nv, 6)
        R = rodrigues_batch(poses[:, :3])
        Xc = np.einsum("nij,nj->ni", R[vid], obj) + poses[vid, 3:]
        z = np.where(Xc[:, 2] > 1e-6, Xc[:, 2], 1e-6)
        return ((Xc[:, :2] / z[:, None] - ray) * GENERIC_SCALE_PX).ravel()

    S = lil_matrix((2 * len(vid), 6 * nv), dtype=np.int8)
    rows = np.arange(2 * len(vid)); pv = np.repeat(vid, 2)
    for j in range(6):
        S[rows, 6 * pv + j] = 1
    r = least_squares(fun, poses0.ravel(), jac_sparsity=S.tocsr(), method="trf", loss=loss, f_scale=1.0,
                      x_scale="jac", max_nfev=100)
    rr = r.fun.reshape(-1, 2) / GENERIC_SCALE_PX
    J = generic_jacobian(gen, img[:, 0], img[:, 1], W, H)
    dpx = np.linalg.solve(J, rr[:, :, None])[:, :, 0]
    e = np.linalg.norm(dpx, axis=1)
    vr = per_view_rms(dpx, vid, nv)
    return {"rms": float(np.sqrt(np.mean(e * e))), "median": float(np.median(e)),
            "p90": float(np.percentile(e, 90)), "n_points": int(len(e)), "n_views": nv,
            "per_view_rms": vr.tolist(), "sum_sq": float(np.sum(e * e))}


def _generic_fold_task(args):
    train, test, D, tag = args
    t0 = time.time()
    g = fit_generic_central(train, D=D)
    gl = {k: g[k] for k in ("D", "fg", "terms", "p", "q")}
    ev = evaluate_heldout_generic(gl, test) if test else None
    tr = evaluate_heldout_generic(gl, train)  # train residual in px (poses refitted with rays fixed)
    return {"tag": tag, "variant": GENERIC_NAME, "heldout": ev, "train_px": tr,
            "fit": {"median_err_ray_px": g["median_err"], "rms_ray_px": g["rms"]}, "seconds": round(time.time() - t0, 1)}


GENERIC_NAME = "generic_central"


def initial_intrinsics_generic(name, gen, views, W=W_DEFAULT, H=H_DEFAULT, n_max=4000, return_rotation=False):
    """Initial vector for a variant: least-squares match of its projection to the generic model's
    rays at the observed corner pixels (no extrapolation outside the data).

    The generic model has a free rotation gauge (rotating every ray and every board pose together
    changes nothing), so the match also fits a camera rotation R: family_project(R * generic_ray).
    With return_rotation=True it returns (x0, rms, R); poses of the generic fit map to the family's
    frame as (R * R_pose, R * t)."""
    from scipy.optimize import least_squares
    fam, inner, eq, na, _ = VARIANTS[name]
    img = np.concatenate([v["img"] for v in views])
    if len(img) > n_max:
        img = img[np.random.default_rng(0).choice(len(img), n_max, replace=False)]
    gx, gy_up = generic_rays(gen, img[:, 0], img[:, 1], W, H)
    rays = np.column_stack([gx, -gy_up, np.ones_like(gx)])  # OpenCV y-down camera frame
    terms = [tuple(t) for t in gen["terms"]]
    p, q = np.asarray(gen["p"]), np.asarray(gen["q"])
    fh = 1000.0 / p[terms.index((1, 0))]
    fv = 1000.0 / q[terms.index((0, 1))]
    Ws = 4.0 / 3.0 * H
    uc, vc = (W - 1) / 2, (H - 1) / 2
    if fam in ("superview", "superview2d"):
        a1 = fh / fv * Ws / W
        inn = {"fx": fv, "fy": fv, "cx": (Ws - 1) / 2, "cy": vc, "k1": 0.0, "k2": 0.0, "k3": 0.0, "k4": 0.0}
        x0 = params_to_vec(name, {"inner": inn, "remap_coeffs": [a1] + [0.0] * (na - 1),
                                  "vremap_coeffs": [0.0, 0.0], "remap_y2_coeff": 0.0})
    else:
        x0 = params_to_vec(name, {"fx": fh, "fy": fv, "cx": uc, "cy": vc,
                                  "k1": 0, "k2": 0, "p1": 0, "p2": 0, "k3": 0, "k4": 0})
    ni = len(x0)

    def fun(x):
        R = rodrigues_batch(x[ni:][None])[0]
        d = rays @ R.T
        z = np.where(d[:, 2] > 1e-9, d[:, 2], 1e-9)
        u, v = project(fam, vec_to_params(name, x[:ni], W, H), d[:, 0] / z, -d[:, 1] / z)
        r = np.concatenate([u - img[:, 0], v - img[:, 1]])
        return np.where(np.isfinite(r) & np.concatenate([d[:, 2] > 0, d[:, 2] > 0]), r, INVALID_RES)

    rv0 = np.zeros(3)
    if fam == "superview2d":
        # continuation: match the contract superview (inner pinhole, [a1, a3]) first, then free the 2-D
        # terms from b3 = b5 = c = 0 (a direct match can wander into a non-monotone vertical remap)
        xs, _, Rs = initial_intrinsics_generic("superview_pinhole_a2", gen, views, W, H, n_max, return_rotation=True)
        ps = vec_to_params("superview_pinhole_a2", xs, W, H)
        x0 = params_to_vec(name, {"inner": ps["inner"], "remap_coeffs": ps["remap_coeffs"],
                                  "vremap_coeffs": [0.0, 0.0], "remap_y2_coeff": 0.0})
        rv0 = cv2.Rodrigues(Rs)[0].ravel()
    res = least_squares(fun, np.concatenate([x0, rv0]), method="trf", loss="soft_l1", f_scale=1.0,
                        x_scale="jac", max_nfev=3000)
    x = res.x
    R = rodrigues_batch(x[ni:][None])[0]
    rms = float(np.sqrt(np.mean(res.fun ** 2)))
    if return_rotation:
        return x[:ni], rms, R
    return x[:ni], rms


def rotate_poses(poses, R):
    """Board poses (rvec, tvec) re-expressed in a camera frame rotated by R (X' = R X)."""
    poses = np.asarray(poses, float)
    Rp = rodrigues_batch(poses[:, :3])
    out = np.empty_like(poses)
    for i in range(len(poses)):
        rv, _ = cv2.Rodrigues(R @ Rp[i])
        out[i, :3] = rv.ravel()
        out[i, 3:] = R @ poses[i, 3:]
    return out


def fit_variant(name, views, init, init_poses_=None, W=W_DEFAULT, H=H_DEFAULT, loss="soft_l1", f_scale=1.0):
    """Joint BA of one variant. `init` is {"generic": <fit_generic_central result>} (the family is
    initialised by matching the generic rays at these views' corners) or {"x0": vector}."""
    obj, img, vid = stack_views([(v["obj"], v["img"]) for v in views])
    R = np.eye(3)
    if "x0" in init:
        x0, init_rms = np.asarray(init["x0"], float), None
    else:
        x0, init_rms, R = initial_intrinsics_generic(name, init["generic"], views, W, H, return_rotation=True)
    poses0 = (rotate_poses(init_poses_, R) if init_poses_ is not None
              else init_poses(name, x0, [(v["obj"], v["img"]) for v in views], W, H))
    # refine poses with intrinsics fixed first, then joint BA
    _, poses0, _, _ = bundle_adjust(name, x0, poses0, obj, img, vid, W, H, loss, f_scale, fix_intr=True, max_nfev=50)
    intr, poses, r, res = bundle_adjust(name, x0, poses0, obj, img, vid, W, H, loss, f_scale)
    vr = per_view_rms(r, vid, len(views))
    e = np.linalg.norm(r, axis=1)
    return {"variant": name, "intr": intr.tolist(), "params": vec_to_params(name, intr, W, H),
            "poses": poses.tolist(), "rms_train": float(np.sqrt(np.mean(e * e))),
            "median_err_train": float(np.median(e)), "init_match_rms_px": init_rms,
            "per_view_rms": vr.tolist(), "nfev": int(res.nfev), "status": int(res.status),
            "n_points": int(len(vid)), "n_views": len(views)}


def evaluate_heldout(name, intr, views, W=W_DEFAULT, H=H_DEFAULT, loss="soft_l1", f_scale=1.0):
    """Fit only the 6-dof pose of each held-out view with intrinsics fixed."""
    intr = np.asarray(intr, float)
    obj, img, vid = stack_views([(v["obj"], v["img"]) for v in views])
    poses0 = init_poses(name, intr, [(v["obj"], v["img"]) for v in views], W, H)
    _, poses, r, _ = bundle_adjust(name, intr, poses0, obj, img, vid, W, H, loss, f_scale, fix_intr=True, max_nfev=100)
    e = np.linalg.norm(r, axis=1)
    vr = per_view_rms(r, vid, len(views))
    return {"rms": float(np.sqrt(np.mean(e * e))), "median": float(np.median(e)),
            "p90": float(np.percentile(e, 90)), "n_points": int(len(e)), "n_views": len(views),
            "per_view_rms": vr.tolist(), "sum_sq": float(np.sum(e * e))}


def _fold_task(args):
    name, train, test, init, init_poses_, loss, f_scale, tag = args
    t0 = time.time()
    fit = fit_variant(name, train, init, init_poses_, loss=loss, f_scale=f_scale)
    ev = evaluate_heldout(name, fit["intr"], test, loss=loss, f_scale=f_scale) if test else None
    return {"tag": tag, "variant": name, "fit": fit, "heldout": ev, "seconds": round(time.time() - t0, 1)}


def _pin_task(args):
    views, fx_eq_fy = args
    return opencv_pinhole_init(views, W_DEFAULT, H_DEFAULT, fx_eq_fy)


def _generic_task(args):
    views, D = args
    return fit_generic_central(views, D=D)


def make_folds(views, k_within, loco_max=8):
    """Whole-clip folds. Within each session: leave-one-clip-out when it has <= loco_max clips
    (e.g. four corner clips plus a sweep), else K folds of whole clips. With two or more sessions,
    also every cross-session split (train on one session, test on another)."""
    folds = []
    sessions = sorted({v["session"] for v in views})
    for s in sessions:
        clips = sorted({v["clip"] for v in views if v["session"] == s})
        if len(clips) < 2:
            continue
        if len(clips) <= loco_max:
            groups = [[c] for c in clips]
        else:
            k = min(k_within, len(clips))
            groups = [clips[i::k] for i in range(k)]
        for gi, g in enumerate(groups):
            test = [v for v in views if v["clip"] in g]
            train = [v for v in views if v["clip"] not in g]
            tag = f"within_{s}_{'loco_' + g[0] if len(g) == 1 else 'fold' + str(gi)}"
            folds.append({"tag": tag, "kind": "within", "session": s, "test_clips": g, "train": train, "test": test})
    for s in sessions:
        for t in sessions:
            if t != s:
                folds.append({"tag": f"cross_train_{s}_test_{t}", "kind": "cross", "session": t,
                              "test_clips": sorted({v["clip"] for v in views if v["session"] == t}),
                              "train": [v for v in views if v["session"] == s],
                              "test": [v for v in views if v["session"] == t]})
    return folds


def stage_fit(ctx, workers, k_within=5, loss="soft_l1", f_scale=1.0, corner_key=None, generic_degree=5):
    t_start = time.time()
    rd = ctx.run_dir
    # --- pass 0: generic central model on both corner sources (and the OpenCV diagnostic)
    vsets = {key: load_views(ctx, key, max_per_clip(ctx))[0] for key in ("corners_sb", "corners_subpix")}
    with ProcessPoolExecutor(max_workers=3) as ex:
        fut_cv = ex.submit(_pin_task, (vsets["corners_sb"], False))  # diagnostic only
        gens = dict(zip(vsets, ex.map(_generic_task, [(vsets[k], generic_degree) for k in vsets])))
        cv_p, _, cv_rms = fut_cv.result()
    choice = {k: gens[k]["median_err"] for k in gens}
    if corner_key is None:
        corner_key = min(choice, key=choice.get)
    print(f"  generic central model (degree {generic_degree}) median error per corner source: {choice} -> using {corner_key}")
    print(f"  cv2.calibrateCamera (pinhole k5, fx!=fy) diagnostic: RMS {cv_rms:.2f} px, fx {cv_p['fx']:.0f}, fy {cv_p['fy']:.0f}")
    views, det_summary = load_views(ctx, corner_key, max_per_clip(ctx))
    gen = gens[corner_key]
    vr = np.array(gen["per_view_rms"])
    med = float(np.median(vr))
    thr = max(4.0 * med, 3.0)
    keep = vr <= thr
    rejected = [{"frame_file": views[i]["frame_file"], "generic_view_rms_px": float(vr[i]),
                 "cols": views[i]["cols"], "rows": views[i]["rows"]} for i in np.nonzero(~keep)[0]]
    print(f"  generic: median {gen['median_err']:.3f} px, p90 {gen['p90_err']:.3f}, view RMS median {med:.3f}; "
          f"pose retries {len(gen['pose_retried_views'])}; outlier threshold {thr:.2f} px -> rejected {len(rejected)} "
          f"of {len(views)} views ({gen['seconds']} s)")
    views = [v for v, k in zip(views, keep) if k]
    # refit the generic model on the kept views (its rays initialise every family)
    # with no view rejected the refit would repeat pass 0 on the same views (same function and input): reuse it
    gen2 = gens[corner_key] if keep.all() else fit_generic_central(views, D=generic_degree)
    gen_light = {k: gen2[k] for k in ("D", "fg", "terms", "p", "q")}
    print(f"  generic refit on {len(views)} kept views: median {gen2['median_err']:.3f} px, rms {gen2['rms']:.3f}, "
          f"p90 {gen2['p90_err']:.3f} ({gen2['seconds']} s)")

    # --- pass 1: final fits on all kept views + held-out whole-clip folds
    names = list(VARIANTS)
    folds = make_folds(views, k_within)
    tasks = []
    for n in names:
        tasks.append((n, views, None, {"generic": gen_light}, gen2["poses"], loss, f_scale, "final"))
        for f in folds:
            # The all-data generic model is only an initializer: intrinsics and poses are re-fitted
            # by BA on the train clips alone (poses re-initialised by PnP on the train views).
            tasks.append((n, f["train"], f["test"], {"generic": gen_light}, None, loss, f_scale, f["tag"]))
    gtasks = [(f["train"], f["test"], generic_degree, f["tag"]) for f in folds]
    print(f"  {len(tasks)} fits ({len(names)} variants x ({len(folds)} folds + final)) + {len(gtasks)} generic-model "
          f"folds on {workers} workers")
    with ProcessPoolExecutor(max_workers=workers) as ex:
        gfuts = [ex.submit(_generic_fold_task, t) for t in gtasks]  # the slowest jobs start first
        results = list(ex.map(_fold_task, tasks))
        gresults = [g.result() for g in gfuts]
    print(f"  fits done ({time.time() - t_start:.0f} s)")
    # T29: where the time goes (CPU seconds per variant: final fit + held-out folds; the folds run in parallel)
    secs = {n: {"final_s": sum(r["seconds"] for r in results if r["variant"] == n and r["tag"] == "final"),
                "folds_s": sum(r["seconds"] for r in results if r["variant"] == n and r["tag"] != "final")} for n in VARIANTS}
    secs["generic_central_folds_s"] = sum(g["seconds"] for g in gresults)
    for n in VARIANTS:
        print(f"    {n:22s} final {secs[n]['final_s']:7.1f} s, held-out folds {secs[n]['folds_s']:7.1f} s (CPU)")

    final = {r["variant"]: r["fit"] for r in results if r["tag"] == "final"}
    selection = {"loss": loss, "f_scale_px": f_scale, "k_within_session_folds": k_within,
                 "folds": [{"tag": f["tag"], "kind": f["kind"], "test_clips": f["test_clips"],
                            "n_train_views": len(f["train"]), "n_test_views": len(f["test"])} for f in folds],
                 "variants": {}}
    has_cross = any(f["kind"] == "cross" for f in folds)
    pooled = lambda L: (math.sqrt(sum(x["sum_sq"] for x in L) / sum(x["n_points"] for x in L)) if L else float("nan"))
    for n in names:
        rs = [r for r in results if r["variant"] == n and r["tag"] != "final"]
        by = {r["tag"]: r["heldout"] for r in rs}
        within = [by[f["tag"]] for f in folds if f["kind"] == "within"]
        cross = [by[f["tag"]] for f in folds if f["kind"] == "cross"]
        selection["variants"][n] = {
            "family": VARIANTS[n][0], "inner": VARIANTS[n][1], "fx_eq_fy": VARIANTS[n][2],
            "n_intrinsics": len(variant_names(n)), "comparison_only": n in comparison_only_variants(ctx),
            "non_contract_candidate": n in NON_CONTRACT,
            "heldout_rms_within_px": pooled(within), "heldout_rms_cross_px": pooled(cross),
            "heldout_rms_all_px": pooled(within + cross),
            "heldout_median_within_px": float(np.median([x["median"] for x in within])) if within else float("nan"),
            "per_fold": {t: {"rms": h["rms"], "median": h["median"], "p90": h["p90"], "n_views": h["n_views"]}
                         for t, h in by.items()},
            "fold_intrinsics": {r["tag"]: r["fit"]["params"] for r in rs},
            "train_rms_final_px": final[n]["rms_train"], "train_median_final_px": final[n]["median_err_train"],
        }
    # model-free floor: the generic central camera scored on the same whole-clip folds
    gby = {g["tag"]: g["heldout"] for g in gresults}
    gw = [gby[f["tag"]] for f in folds if f["kind"] == "within"]
    gc = [gby[f["tag"]] for f in folds if f["kind"] == "cross"]
    selection["floor_generic_central"] = {
        "degree": generic_degree, "heldout_rms_within_px": pooled(gw), "heldout_rms_cross_px": pooled(gc),
        "heldout_median_within_px": float(np.median([x["median"] for x in gw])) if gw else float("nan"),
        "per_fold": {t: {"rms": h["rms"], "median": h["median"], "p90": h["p90"], "n_views": h["n_views"]}
                     for t, h in gby.items()},
        "note": ("model-free central camera (pixel->ray polynomials) refitted on each fold's train clips; "
                 "held-out views get pose-only fits; ray residuals converted to px by the local Jacobian. "
                 "No central lens family can be expected to beat it.")}

    pick = pick_variant
    # selection rule: simplest family within 5% of the best held-out (within-session) RMS
    cands = {n: s for n, s in selection["variants"].items()
             if not s["comparison_only"] and np.isfinite(s["heldout_rms_within_px"])}
    best, best_val, ok, chosen = pick(cands)
    ccands = {n: s for n, s in cands.items() if n not in NON_CONTRACT}
    cbest, cbest_val, cok, cchosen = pick(ccands)
    selection["best_variant"] = best
    selection["best_heldout_rms_within_px"] = best_val
    selection["within_5pct"] = ok
    selection["selected_variant"] = chosen
    selection["contract_only"] = {"best_variant": cbest, "best_heldout_rms_within_px": cbest_val,
                                  "within_5pct": cok, "selected_variant": cchosen}
    selection["fallback_variant"] = cchosen if chosen in NON_CONTRACT else None
    selection["rule"] = ("primary score = pooled held-out RMS over the within-session whole-clip folds; "
                         "pick the simplest family (pinhole < fisheye < superview-pinhole < superview-fisheye "
                         "< superview2d, then fewer intrinsics) whose score is within 5% of the best, so "
                         "superview2d (the 2-D dewarp candidate) is chosen only if it beats every contract family "
                         "by more than 5% held-out; fx!=fy variants are comparison only"
                         + ("" if comparison_only_variants(ctx) == COMPARISON_ONLY else
                            " except brown_conrady fx!=fy (rule generic-2, a camera that is not a GoPro: pinhole fx=fy "
                            "< pinhole fx!=fy < fisheye ...)")
                         + ("; the cross-session score is a stability check" if has_cross else "")
                         + "; the generic central camera is the floor, not a candidate")
    fit_out = {"run": ctx.describe(),
               "views": [{k: v[k] for k in ("clip", "session", "frame_file", "rows", "cols")} for v in views],
               "rejected_views": rejected, "outlier_threshold_px": thr,
               "outlier_rule": "per-view RMS of the generic central model > max(4 x median, 3 px)",
               "corner_source": corner_key, "corner_source_generic_median_px": choice,
               "generic_model": {"degree": generic_degree, "first_pass": {k: gen[k] for k in ("median_err", "rms", "p90_err", "pose_retried_views", "nfev", "seconds")},
                                 "kept_views": {k: gen2[k] for k in ("median_err", "rms", "p90_err", "nfev", "seconds")},
                                 "coeffs": gen_light},
               "opencv_pinhole_diagnostic": {"params": cv_p, "rms": cv_rms,
                                             "note": "cv2.calibrateCamera k5 fx!=fy from fx=fy=1500 on all views"},
               "final": final, "selection": selection, "detect_summary": det_summary, "cpu_seconds": secs,
               "elapsed_s": round(time.time() - t_start, 1)}
    json.dump(fit_out, open(rd / "fits.json", "w"), default=float)
    fl = selection["floor_generic_central"]
    print(f"  floor (generic central): held-out within {fl['heldout_rms_within_px']:.3f} px, cross {fl['heldout_rms_cross_px']:.3f} px")
    for n, sv in selection["variants"].items():
        print(f"    {n:22s} held-out within {sv['heldout_rms_within_px']:8.3f}  cross {sv['heldout_rms_cross_px']:9.3f}  "
              f"train {sv['train_rms_final_px']:.3f}")
    print(f"  selected {chosen} (best {best}: {best_val:.3f} px; within 5%: {ok}); contract-only: {cchosen}")
    return fit_out


# ---------------------------------------------------------------------------
# Stage 4: report, JSON outputs, QA
# ---------------------------------------------------------------------------


def to_contract_model(name, params):
    fam = VARIANTS[name][0]
    if name in ("pinhole_k5", "pinhole_k5_fxfy"):
        # T29: the 5-coefficient OpenCV model (k1 k2 p1 p2 k3) IS the contract's brown_conrady family; p1, p2 are in the
        # OpenCV y-down convention, exactly the contract's brown_conrady definition (x' = xn, y' = -yn)
        return {"family": "brown_conrady",
                "params": {k: params[k] for k in ("fx", "fy", "cx", "cy", "k1", "k2", "k3", "p1", "p2")},
                "camera": {k: params[k] for k in ("fx", "fy", "cx", "cy", "k1", "k2", "p1", "p2", "k3")},
                "tangential_convention": "p1,p2 in OpenCV y-down convention (contract brown_conrady)"}
    if fam == "pinhole":
        return {"family": "pinhole", "params": {},
                "camera": {k: params[k] for k in ("fx", "fy", "cx", "cy", "k1", "k2", "p1", "p2", "k3")},
                "tangential_convention": "p1,p2 in OpenCV y-down convention (p1_up = -p1)"}
    return {"family": fam, "params": params}


def medium_verdict(fov, zfov, n=N_WATER):
    """GPMF ZFOV is the nominal in-air diagonal FOV of the recording mode."""
    if zfov is None or not np.isfinite(fov["diagonal_deg"]):
        return {"verdict": "unknown", "model_diagonal_fov_deg": fov["diagonal_deg"], "gpmf_zfov_deg": zfov}
    half_air = math.radians(zfov / 2)
    water_flat = 2 * math.degrees(math.asin(min(1.0, math.sin(half_air) / n)))
    d = fov["diagonal_deg"]
    ratio = zfov / d if d and np.isfinite(d) else float("nan")
    if not np.isfinite(d):
        verdict = "unknown"
    elif abs(d - zfov) <= 0.08 * zfov:
        verdict = "air_or_dome_port"
    elif abs(d - water_flat) <= 0.10 * water_flat:
        verdict = "underwater_flat_port"
    elif d < zfov:
        verdict = "narrower_than_air_nominal_not_matching_flat_port"
    else:
        verdict = "wider_than_air_nominal"
    return {"verdict": verdict, "model_diagonal_fov_deg": d, "gpmf_zfov_deg": zfov,
            "expected_underwater_flat_port_diagonal_deg": water_flat, "zfov_over_model_ratio": ratio,
            "refractive_index_assumed": n}


def best_pinhole_approx(fits):
    p = fits["final"]["pinhole_k5_fxfy"]["params"]
    K = [[p["fx"], 0.0, p["cx"]], [0.0, p["fy"], p["cy"]], [0.0, 0.0, 1.0]]
    return {"camera_matrix": K, "dist_coeffs": [[p["k1"], p["k2"], p["p1"], p["p2"], p["k3"]]],
            "source_variant": "pinhole_k5_fxfy",
            "convention": "OpenCV (camera y down), dist = [k1,k2,p1,p2,k3]"}


def draw_qa(ctx, fits, sel_name, W=W_DEFAULT, H=H_DEFAULT):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    out = ctx.out
    qa = ctx.run_dir / "qa"
    qa.mkdir(parents=True, exist_ok=True)
    fam = VARIANTS[sel_name][0]
    params = fits["final"][sel_name]["params"]
    views = fits["views"]
    det = {r["frame_file"]: r for r in json.load(open(ctx.run_dir / "detections.json"))["records"]}
    key = fits["corner_source"]

    # 1) contact sheets with detected corners (up to 4 sheets of 4x4)
    rng = np.random.default_rng(0)
    order = rng.permutation(len(views))
    tiles = []
    for i in order[:64]:
        v = views[i]
        g = cv2.imread(str(out / v["frame_file"]), cv2.IMREAD_GRAYSCALE)
        im = cv2.cvtColor(g, cv2.COLOR_GRAY2BGR)
        c = np.array(det[v["frame_file"]][key])
        for k, (x, y) in enumerate(c):
            col = (0, 0, 255) if k == 0 else (0, 255, 0)
            cv2.circle(im, (int(round(x)), int(round(y))), 9, col, 3)
        cv2.putText(im, f"{v['clip']} {Path(v['frame_file']).stem} {v['cols']}x{v['rows']}", (20, 60),
                    cv2.FONT_HERSHEY_SIMPLEX, 2.0, (0, 255, 255), 4)
        tiles.append(cv2.resize(im, (676, 380), interpolation=cv2.INTER_AREA))
    for s in range(0, len(tiles), 16):
        t = tiles[s:s + 16]
        while len(t) < 16:
            t.append(np.zeros_like(tiles[0]))
        sheet = np.vstack([np.hstack(t[r * 4:(r + 1) * 4]) for r in range(4)])
        cv2.imwrite(str(qa / f"contact_corners_{s // 16 + 1}.jpg"), sheet, [cv2.IMWRITE_JPEG_QUALITY, 85])

    # 2) coverage map
    cov = fits["coverage"]
    occ = np.array(cov["occupancy"])
    allpts = np.concatenate([np.array(det[v["frame_file"]][key]) for v in views])
    fig, ax = plt.subplots(1, 2, figsize=(16, 5))
    im0 = ax[0].imshow(occ, extent=[0, W, H, 0], cmap="viridis", interpolation="nearest")
    ax[0].set_title(f"corner occupancy ({cov['grid'][0]}x{cov['grid'][1]} cells)")
    fig.colorbar(im0, ax=ax[0])
    ax[1].scatter(allpts[:, 0], allpts[:, 1], s=0.5, alpha=0.3)
    ax[1].set_xlim(0, W); ax[1].set_ylim(H, 0); ax[1].set_aspect("equal")
    b = cov["band_fraction"]
    for a in ax:
        a.axvline(b * W, color="r", lw=0.8); a.axvline((1 - b) * W, color="r", lw=0.8)
        a.axhline(b * H, color="r", lw=0.8); a.axhline((1 - b) * H, color="r", lw=0.8)
    ax[1].set_title(f"all {len(allpts)} corners used; red = {int(b*100)}% edge bands")
    fig.tight_layout(); fig.savefig(qa / "coverage_map.png", dpi=110); plt.close(fig)

    # 3) undistorted (rectified to an ideal pinhole) frames for the selected model
    fh, fv = central_focal(fam, params, W, H)
    f_out = 0.5 * (fh + fv) * 0.75
    uu, vv = np.meshgrid(np.arange(W, dtype=float), np.arange(H, dtype=float))
    xn = (uu - (W - 1) / 2) / f_out
    yn = -(vv - (H - 1) / 2) / f_out
    mu, mv = project(fam, params, xn.ravel(), yn.ravel())
    mapx = np.where(np.isfinite(mu), mu, -1).reshape(H, W).astype(np.float32)
    mapy = np.where(np.isfinite(mv), mv, -1).reshape(H, W).astype(np.float32)
    pin_name = "pinhole_k5_fxfy"
    pp = fits["final"][pin_name]["params"]
    pmu, pmv = project("pinhole", pp, xn.ravel(), yn.ravel())
    pmapx = np.where(np.isfinite(pmu), pmu, -1).reshape(H, W).astype(np.float32)
    pmapy = np.where(np.isfinite(pmv), pmv, -1).reshape(H, W).astype(np.float32)
    # choose views whose corners reach the horizontal edges
    edge_views = sorted(range(len(views)), key=lambda i: -np.max(np.abs(np.array(det[views[i]["frame_file"]][key])[:, 0] - W / 2)))
    picks = edge_views[:4] + list(order[:2])
    rows = []
    for i in picks:
        v = views[i]
        g = cv2.imread(str(out / v["frame_file"]), cv2.IMREAD_GRAYSCALE)
        rect = cv2.remap(g, mapx, mapy, cv2.INTER_LINEAR, borderMode=cv2.BORDER_CONSTANT, borderValue=0)
        prect = cv2.remap(g, pmapx, pmapy, cv2.INTER_LINEAR, borderMode=cv2.BORDER_CONSTANT, borderValue=0)
        # draw straight lines through the rectified corners of the first and last board rows
        c = np.array(det[v["frame_file"]][key])
        cx_, cy_ = unproject(fam, params, c[:, 0], c[:, 1])
        ru = (W - 1) / 2 + f_out * cx_
        rv = (H - 1) / 2 - f_out * cy_
        R_, C_ = v["rows"], v["cols"]
        rect_c = cv2.cvtColor(rect, cv2.COLOR_GRAY2BGR)
        for line in (np.arange(C_), np.arange((R_ - 1) * C_, R_ * C_), np.arange(0, R_ * C_, C_), np.arange(C_ - 1, R_ * C_, C_)):
            p0 = (int(ru[line[0]]), int(rv[line[0]])); p1 = (int(ru[line[-1]]), int(rv[line[-1]]))
            if all(np.isfinite([ru[line[0]], rv[line[0]], ru[line[-1]], rv[line[-1]]])):
                cv2.line(rect_c, p0, p1, (0, 0, 255), 3)
        tile = [cv2.cvtColor(g, cv2.COLOR_GRAY2BGR), rect_c, cv2.cvtColor(prect, cv2.COLOR_GRAY2BGR)]
        labels = ["original", f"rectified: {sel_name} (red = straight chords)", "rectified: pinhole_k5_fxfy"]
        tile = [cv2.putText(cv2.resize(t, (901, 507), interpolation=cv2.INTER_AREA), l, (10, 30),
                            cv2.FONT_HERSHEY_SIMPLEX, 0.8, (0, 255, 255), 2) for t, l in zip(tile, labels)]
        rows.append(np.hstack(tile))
    for s in range(0, len(rows), 3):
        cv2.imwrite(str(qa / f"undistorted_{s // 3 + 1}.jpg"), np.vstack(rows[s:s + 3]), [cv2.IMWRITE_JPEG_QUALITY, 85])

    # 4) per-view residual vectors (selected model and pinhole) + CSV
    for name in dict.fromkeys([sel_name, pin_name, fits["selection"]["best_variant"]]):
        fam_n = VARIANTS[name][0]
        intr = np.array(fits["final"][name]["intr"])
        poses = np.array(fits["final"][name]["poses"])
        vlist = [(np.array(load_obj(v)), np.array(det[v["frame_file"]][key])) for v in views]
        obj, img, vid = stack_views(vlist)
        r = _residuals(name, intr, poses, obj, img, vid, W, H).reshape(-1, 2)
        with open(qa / f"residuals_{name}.csv", "w", newline="") as fh_:
            wr = csv.writer(fh_)
            wr.writerow(["view", "frame_file", "corner", "u_obs", "v_obs", "du", "dv"])
            for k in range(len(vid)):
                wr.writerow([int(vid[k]), views[vid[k]]["frame_file"], k, f"{img[k,0]:.3f}", f"{img[k,1]:.3f}",
                             f"{r[k,0]:.4f}", f"{r[k,1]:.4f}"])
        fig, ax = plt.subplots(figsize=(14, 8))
        sc = 60.0
        ok = np.all(np.abs(r) < 50, axis=1)
        ax.quiver(img[ok, 0], img[ok, 1], r[ok, 0] * sc, r[ok, 1] * sc, np.linalg.norm(r[ok], axis=1),
                  angles="xy", scale_units="xy", scale=1, width=0.0012, cmap="plasma")
        ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.set_aspect("equal")
        ax.set_title(f"{name}: residual vectors x{sc:.0f} (train fit, all views), RMS {fits['final'][name]['rms_train']:.3f} px")
        fig.tight_layout(); fig.savefig(qa / f"residual_vectors_{name}.png", dpi=110); plt.close(fig)
        # binned mean residual field
        nx, ny = 16, 9
        gx = np.clip((img[:, 0] / W * nx).astype(int), 0, nx - 1)
        gy = np.clip((img[:, 1] / H * ny).astype(int), 0, ny - 1)
        mean = np.zeros((ny, nx, 2)); cnt = np.zeros((ny, nx))
        np.add.at(mean, (gy[ok], gx[ok]), r[ok]); np.add.at(cnt, (gy[ok], gx[ok]), 1)
        mean = mean / np.maximum(cnt, 1)[..., None]
        fig, ax = plt.subplots(figsize=(12, 7))
        X, Y = np.meshgrid((np.arange(nx) + 0.5) * W / nx, (np.arange(ny) + 0.5) * H / ny)
        m = cnt > 5
        ax.quiver(X[m], Y[m], mean[..., 0][m] * 300, mean[..., 1][m] * 300, angles="xy", scale_units="xy", scale=1)
        ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.set_aspect("equal")
        ax.set_title(f"{name}: mean residual per cell x300 (systematic error; cells with >5 pts)")
        fig.tight_layout(); fig.savefig(qa / f"residual_field_{name}.png", dpi=110); plt.close(fig)
    # per-view RMS table
    with open(qa / "per_view_rms.csv", "w", newline="") as fh_:
        wr = csv.writer(fh_)
        names = list(VARIANTS)
        wr.writerow(["view", "clip", "session", "frame_file", "cols", "rows"] + names)
        for i, v in enumerate(views):
            wr.writerow([i, v["clip"], v["session"], v["frame_file"], v["cols"], v["rows"]] +
                        [f"{fits['final'][n]['per_view_rms'][i]:.4f}" for n in names])


def load_obj(v):
    R, C = v["rows"], v["cols"]
    jj, ii = np.meshgrid(np.arange(C), np.arange(R))
    return np.column_stack([jj.ravel(), ii.ravel(), np.zeros(R * C)])


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def reference_camera_params(W=W_DEFAULT, H=H_DEFAULT):
    """camera_params.json from the 3D-modelling tool (GH011326, device A); a sanity reference only."""
    p = Path(calf_root()) / "Calibration/device3_calibration/3d_modeling/camera_params.json"
    if not p.exists():
        return {"path": str(p), "missing": True}
    d = json.load(open(p))
    K = np.array([v["intrinsic"] for v in d])
    fx, fy = float(np.median(K[:, 0, 0])), float(np.median(K[:, 1, 1]))
    cx, cy = float(np.median(K[:, 0, 2])), float(np.median(K[:, 1, 2]))
    w_ref = 2 * cx  # the tool's resolution is not stored; cx ~ w/2 gives w ~ 518.7
    s = W / w_ref
    s_alt = W / 518.0
    return {"path": str(p), "n_views": len(d), "median_fx": fx, "median_fy": fy, "median_cx": cx, "median_cy": cy,
            "fx_range": [float(K[:, 0, 0].min()), float(K[:, 0, 0].max())],
            "assumed_ref_width_px": w_ref, "scale_to_2704": s, "fx_full_res": fx * s, "fy_full_res": fy * s,
            "fx_full_res_if_width_518": fx * s_alt, "fy_full_res_if_width_518": fy * s_alt,
            "distortion": "none (pinhole, per-view)", "recording": "GH011326 (device A, HS Boost, ZFOV 122.113)"}


def view_residual_structure(name, fit, views, W=W_DEFAULT, H=H_DEFAULT):
    """Per-view rigid image-plane structure in the residuals (an EIS per-frame warp would leave a
    view-dependent shift/rotation/scale the free board pose cannot absorb). Compares each view's mean
    shift, in-plane rotation and scale of the residuals with what corner noise alone would give."""
    intr = np.array(fit["intr"]); poses = np.array(fit["poses"])
    obj, img, vid = stack_views([(v["obj"], v["img"]) for v in views])
    r = _residuals(name, intr, poses, obj, img, vid, W, H).reshape(-1, 2)
    sig = float(np.median(np.linalg.norm(r, axis=1))) / 1.1774  # Rayleigh median -> per-axis sigma
    rows = []
    for i in range(len(views)):
        m = vid == i
        p = img[m] - img[m].mean(0)
        e = r[m]
        n = m.sum()
        shift = e.mean(0)
        den = float(np.sum(p * p))
        rot = float(np.sum(p[:, 0] * e[:, 1] - p[:, 1] * e[:, 0]) / den)  # rad (small angle)
        scl = float(np.sum(p * e) / den)
        rows.append({"shift_px": float(np.hypot(*shift)), "shift_z": float(np.hypot(*shift) / (sig * math.sqrt(2.0 / n))),
                     "rot_mrad": 1e3 * rot, "rot_z": rot / (sig / math.sqrt(den)),
                     "scale_ppm": 1e6 * scl, "scale_z": scl / (sig / math.sqrt(den))})
    z_sh = np.array([x["shift_z"] for x in rows]); z_r = np.abs([x["rot_z"] for x in rows]); z_s = np.abs([x["scale_z"] for x in rows])
    return {"variant": name, "corner_noise_sigma_px": sig, "n_views": len(rows),
            "median_view_shift_px": float(np.median([x["shift_px"] for x in rows])),
            "frac_views_shift_gt_3sigma": float(np.mean(z_sh > 3)),
            "frac_views_rotation_gt_3sigma": float(np.mean(z_r > 3)),
            "frac_views_scale_gt_3sigma": float(np.mean(z_s > 3)),
            "median_abs_rot_mrad": float(np.median(np.abs([x["rot_mrad"] for x in rows]))),
            "note": ("the free 6-dof board pose absorbs most of a per-frame rotation; what remains here is "
                     "view-dependent structure beyond corner noise (EIS warp, rolling shutter, board shape or model error)")}


def stage_report(ctx):
    W, H = W_DEFAULT, H_DEFAULT
    rd = ctx.run_dir
    fits = json.load(open(rd / "fits.json"))
    views, _ = load_views(ctx, fits["corner_source"], max_per_clip(ctx))
    keep = {v["frame_file"] for v in fits["views"]}
    views = [v for v in views if v["frame_file"] in keep]
    cov = coverage(views, W, H)
    fits["coverage"] = cov
    sel = fits["selection"]
    sel_name = sel["selected_variant"]
    params = fits["final"][sel_name]["params"]
    fovs = {n: model_fov(VARIANTS[n][0], fits["final"][n]["params"], W, H) for n in VARIANTS}
    cfoc = {n: central_focal(VARIANTS[n][0], fits["final"][n]["params"], W, H) for n in VARIANTS}
    verdict = medium_verdict(fovs[sel_name], ctx.zfov)
    verdict["per_variant_diagonal_fov_deg"] = {n: fovs[n]["diagonal_deg"] for n in VARIANTS}
    fh, fv = cfoc[sel_name]
    ref = None
    if ctx.device == "A":
        ref = reference_camera_params(W, H)
        if not ref.get("missing"):
            ref.update({"model_central_focal_h_px": fh, "model_central_focal_v_px": fv,
                        "ratio_ref_fx_over_model_fh": ref["fx_full_res"] / fh,
                        "ratio_ref_fy_over_model_fv": ref["fy_full_res"] / fv})
    structure = view_residual_structure(sel_name, fits["final"][sel_name], views, W, H)

    det = json.load(open(rd / "detections.json"))["summary"]
    winner = det["pattern_winner_cols_rows"]
    sizes = {}
    for v in views:
        k = f"{max(v['cols'], v['rows'])}x{min(v['cols'], v['rows'])}"
        sizes[k] = sizes.get(k, 0) + 1

    pin = best_pinhole_approx(fits)
    model_block = to_contract_model(sel_name, params)
    model_block.update({"variant": sel_name, "fov": fovs[sel_name],
                        "central_focal_px": {"horizontal": fh, "vertical": fv, "fx_over_fy": fh / fv},
                        "train_rms_px": fits["final"][sel_name]["rms_train"],
                        "train_median_px": fits["final"][sel_name]["median_err_train"],
                        "heldout_rms_within_px": sel["variants"][sel_name]["heldout_rms_within_px"],
                        "heldout_rms_cross_px": sel["variants"][sel_name]["heldout_rms_cross_px"]})
    fb_name = sel.get("fallback_variant")
    fallback_block = None
    if fb_name:
        fbp = fits["final"][fb_name]["params"]
        fallback_block = to_contract_model(fb_name, fbp)
        fallback_block.update({"variant": fb_name, "fov": fovs[fb_name],
                               "central_focal_px": {"horizontal": cfoc[fb_name][0], "vertical": cfoc[fb_name][1],
                                                    "fx_over_fy": cfoc[fb_name][0] / cfoc[fb_name][1]},
                               "train_rms_px": fits["final"][fb_name]["rms_train"],
                               "heldout_rms_within_px": sel["variants"][fb_name]["heldout_rms_within_px"],
                               "heldout_rms_cross_px": sel["variants"][fb_name]["heldout_rms_cross_px"],
                               "note": "best v2-contract family; use it where superview2d is not implemented yet"})
    model_block["contract_status"] = ("candidate family superview2d (approved by the lead 2026-11-28; see the "
                                      "contract's superview2d bullet)" if sel_name in NON_CONTRACT else "v2 contract family")
    sel_out = {k: v for k, v in sel.items() if k != "variants"}
    sel_out["variants"] = {n: {k: v for k, v in s.items() if k != "fold_intrinsics"} for n, s in sel["variants"].items()}
    sel_out["variants_final_params"] = {n: fits["final"][n]["params"] for n in VARIANTS}
    sel_out["variants_fov_deg"] = fovs
    sel_out["variants_central_focal_px"] = {n: {"horizontal": cfoc[n][0], "vertical": cfoc[n][1],
                                                "fx_over_fy": cfoc[n][0] / cfoc[n][1]} for n in VARIANTS}
    sel_out["fold_stability_selected"] = sel["variants"][sel_name]["fold_intrinsics"]
    sel_out["lens_family_choice"] = lens_family_choice(sel, sel_name, ctx.lens_rule)
    intr = {
        "schema": "checkerboard-intrinsics/1.1",
        "device": ctx.device,
        "eis_mode": ctx.eis_mode,
        "run_tag": ctx.tag,
        "created": _dt.datetime.now().isoformat(timespec="seconds"),
        "tool": "tools/checkerboard_intrinsics.py",
        "resolution": {"width": W, "height": H},
        "pinhole": pin,
        "model": model_block,
        "fallback_model": fallback_block,
        "selection": sel_out,
        "coverage": cov,
        "medium_verdict": verdict,
        "view_residual_structure": structure,
        "pattern_size": {"inner_corners_cols_rows_winner": winner, "probe_histogram": det["pattern_probe_histogram"],
                         "per_view_grid_sizes_used": sizes,
                         "note": "partial boards are used (largest fixed-size sub-grid per frame); square size = 1 unit"},
        "square_mm": ctx.square_mm,
        "n_views_used": len(views),
        "n_views_rejected_outlier": len(fits["rejected_views"]),
        "outlier_threshold_px": fits["outlier_threshold_px"],
        "outlier_rule": fits.get("outlier_rule"),
        "generic_model_check": fits.get("generic_model", {}).get("kept_views"),
        "corner_source": fits["corner_source"],
        "camera_identity": camera_identity_block(ctx),
        "lens_mode": "S",
        "zfov_deg": ctx.zfov,
        "camera_params_json_comparison": ref,
        "sessions": sorted({v["session"] for v in views}),
        "clips": [{"clip": c["clip"], "session": c["session"], "path": c["path"], "zfov_deg": c.get("ZFOV"),
                   "eis_mode": c.get("EISA"), "n_views": sum(1 for v in views if v["clip"] == c["clip"])}
                  for c in ctx.clips],
        "conventions": {"camera_frame": "x right, y up, z forward (contract)",
                        "pinhole_block": "OpenCV y-down (cam_projection.jl get_cam_fov_fromparam format)",
                        "fisheye_superview_params": "contract format; numbers equal OpenCV's fisheye K/D"},
    }
    json.dump(intr, open(rd / "intrinsics.json", "w"), indent=1, default=float)
    draw_qa(ctx, fits, sel_name, W, H)
    write_report(ctx, intr, fits, fovs, cfoc)
    print(f"  wrote {rd / 'intrinsics.json'}, {rd / 'report.md'}, {rd / 'qa'}")
    return intr


def write_report(ctx, intr, fits, fovs, cfoc):
    sel = fits["selection"]
    sn = sel["selected_variant"]
    L = []
    a = L.append
    a(f"# Checkerboard intrinsics, device {ctx.device}, EIS mode {ctx.eis_mode}"
      + (f" ({ctx.tag})" if ctx.tag else "") + f" (GoPro HERO9, CASN {ctx.casn})\n")
    a(f"Generated {intr['created']} by `tools/checkerboard_intrinsics.py` (task T2). Lens mode S (SuperView), "
      f"EIS {ctx.eis_mode}, ZFOV {ctx.zfov}.\n")
    a("## Summary\n")
    m = intr["model"]
    cross = m["heldout_rms_cross_px"]
    a(f"- **Selected model: `{sn}`** (family `{m['family']}`). Held-out RMS {m['heldout_rms_within_px']:.3f} px "
      f"(within-session whole-clip folds)" + (f", {cross:.3f} px cross-session" if np.isfinite(cross) else "")
      + f"; train RMS {m['train_rms_px']:.3f} px (median {m['train_median_px']:.3f} px).")
    a(f"- Best held-out variant: `{sel['best_variant']}` at {sel['best_heldout_rms_within_px']:.3f} px; within 5%: "
      + ", ".join(f"`{n}`" for n in sel["within_5pct"]) + ".")
    co = sel.get("contract_only", {})
    if co:
        a(f"- Contract-only selection: `{co['selected_variant']}` (held-out {sel['variants'][co['selected_variant']]['heldout_rms_within_px']:.3f} px)"
          + (" -> written as `fallback_model`." if intr.get("fallback_model") else "."))
    fl0 = sel.get("floor_generic_central")
    if fl0:
        a(f"- Floor (model-free generic central camera, same folds): held-out {fl0['heldout_rms_within_px']:.3f} px within"
          + (f", {fl0['heldout_rms_cross_px']:.3f} px cross-session" if np.isfinite(fl0['heldout_rms_cross_px']) else "") + ".")
    fv = m["fov"]
    cf = m["central_focal_px"]
    a(f"- FOV of the selected model: horizontal {fv['horizontal_deg']:.2f} deg, vertical {fv['vertical_deg']:.2f} deg, "
      f"diagonal {fv['diagonal_deg']:.2f} deg; effective central focal {cf['horizontal']:.1f} px (h) / "
      f"{cf['vertical']:.1f} px (v), **central fx/fy = {cf['fx_over_fy']:.3f}** (reported, not tuned).")
    mv = intr["medium_verdict"]
    if mv.get("expected_underwater_flat_port_diagonal_deg") is not None:
        a(f"- **Medium verdict: `{mv['verdict']}`.** Model diagonal {mv['model_diagonal_fov_deg']:.1f} deg vs GPMF ZFOV "
          f"{mv['gpmf_zfov_deg']} deg (in air); a flat port in water predicts {mv['expected_underwater_flat_port_diagonal_deg']:.1f} deg.")
    a(f"- Pattern: inner-corner winner {intr['pattern_size']['inner_corners_cols_rows_winner']} (cols x rows); "
      f"{intr['n_views_used']} views used, {intr['n_views_rejected_outlier']} rejected as outliers "
      f"({intr['outlier_rule']}; threshold {intr['outlier_threshold_px']:.2f} px). Corner source: `{intr['corner_source']}`.")
    g = intr.get("generic_model_check") or {}
    if g:
        a(f"- Model-free check: a generic central camera (degree-{fits['generic_model']['degree']} pixel-to-ray polynomials) "
          f"fits the kept views with median {g['median_err']:.3f} px, p90 {g['p90_err']:.3f} px, which bounds what any "
          "central lens model can reach on these corners.")
    a(f"- Robust loss: `{sel['loss']}` with f_scale {sel['f_scale_px']} px (scipy least_squares, trf). "
      "Each fit estimates the intrinsics plus a 6-dof pose for every view.\n")
    a("## Held-out selection (whole clips)\n")
    a("Held-out views keep the fitted intrinsics fixed; only their 6-dof board poses are fitted. RMS is pooled over all held-out corners.\n")
    a("| variant | family | #intr | held-out RMS within (px) | held-out RMS cross (px) | median within (px) | train RMS final (px) | diag / h / v FOV (deg) | f_h / f_v (px) | fx/fy |")
    a("|---|---|---|---|---|---|---|---|---|---|")
    fl = sel.get("floor_generic_central")
    if fl:
        a(f"| *floor: generic central (degree {fl['degree']})* | model-free | {2 * len(_generic_terms(fl['degree'])) - 1} | "
          f"{fl['heldout_rms_within_px']:.3f} | {fl['heldout_rms_cross_px']:.3f} | {fl['heldout_median_within_px']:.3f} | | | | |")
    for n, s in sel["variants"].items():
        tag = " (comparison only)" if s["comparison_only"] else (" (candidate)" if s.get("non_contract_candidate") else "")
        star = " **selected**" if n == sn else ""
        a(f"| `{n}`{tag}{star} | {s['family']}{'/' + s['inner'] if s['inner'] else ''} | {s['n_intrinsics']} | "
          f"{s['heldout_rms_within_px']:.3f} | {s['heldout_rms_cross_px']:.3f} | {s['heldout_median_within_px']:.3f} | "
          f"{s['train_rms_final_px']:.3f} | {fovs[n]['diagonal_deg']:.1f} / {fovs[n]['horizontal_deg']:.1f} / {fovs[n]['vertical_deg']:.1f} | "
          f"{cfoc[n][0]:.1f} / {cfoc[n][1]:.1f} | {cfoc[n][0] / cfoc[n][1]:.3f} |")
    a("")
    a(f"Rule: {sel['rule']}.\n")
    a("Folds: " + "; ".join(f"`{f['tag']}` test={','.join(f['test_clips'])} ({f['n_test_views']} views)" for f in sel["folds"]) + "\n")
    a("Per-fold held-out RMS (px):\n")
    tags = [f["tag"] for f in sel["folds"]]
    a("| variant | " + " | ".join(tags) + " |")
    a("|---|" + "---|" * len(tags))
    for n, s in sel["variants"].items():
        a(f"| `{n}` | " + " | ".join(f"{s['per_fold'][t]['rms']:.3f}" for t in tags) + " |")
    a("")
    a("SuperView with fx != fy is not fitted: the horizontal focal length and the remap polynomial are exactly "
      "degenerate (scaling fx by l and a_k by l^-k leaves the projection unchanged), so fx = fy is required there. "
      "The effective central fx/fy of a SuperView model comes from its remap (a1*W/Ws).\n")
    a("## Fold stability of the selected model\n")
    fs = intr["selection"]["fold_stability_selected"]

    def flat(p):
        q = dict(p["inner"]) if "inner" in p else dict(p)
        if "remap_coeffs" in p:
            for i, c in enumerate(p["remap_coeffs"]):
                q[f"a{2*i+1}"] = c
        return q
    allk = list(flat(next(iter(fs.values()))).keys())
    a("| fold | " + " | ".join(allk) + " |")
    a("|---|" + "---|" * len(allk))
    for t, p in fs.items():
        q = flat(p)
        a(f"| {t} | " + " | ".join(f"{q[k]:.4g}" for k in allk) + " |")
    q = flat(m["params"] if m["family"] != "pinhole" else m["camera"])
    a("| **final (all clips)** | " + " | ".join(f"{q.get(k, float('nan')):.4g}" for k in allk) + " |\n")
    a("## Coverage\n")
    cov = intr["coverage"]
    for k, r in cov["regions"].items():
        a(f"- {k}: {r['cells_covered']}/{r['cells']} cells covered ({100*r['fraction_covered']:.0f}%), {r['points']} corners")
    a(f"- extent: u {cov['extent_px']['u_min']:.0f}..{cov['extent_px']['u_max']:.0f}, v {cov['extent_px']['v_min']:.0f}..{cov['extent_px']['v_max']:.0f} px; "
      f"corners within 5% of left/right edges: {cov['points_within_5pct_of_left_right_edge']}, of top/bottom: {cov['points_within_5pct_of_top_bottom_edge']}")
    a("- warnings: " + ("; ".join(cov["warnings"]) if cov["warnings"] else "none") + "\n")
    a("## Medium and port\n")
    a(f"- Model FOV (selected): h {fv['horizontal_deg']:.2f}, v {fv['vertical_deg']:.2f}, d {fv['diagonal_deg']:.2f} deg.")
    if mv.get("expected_underwater_flat_port_diagonal_deg") is not None:
        a(f"- GPMF ZFOV {mv['gpmf_zfov_deg']} deg is the nominal in-air diagonal FOV. Snell for a flat port "
          f"(n={mv['refractive_index_assumed']}): 2*asin(sin(ZFOV/2)/n) = {mv['expected_underwater_flat_port_diagonal_deg']:.1f} deg.")
        a(f"- Ratio ZFOV / model diagonal = {mv['zfov_over_model_ratio']:.3f}.")
    a("- Diagonal FOV per variant: " + ", ".join(f"`{n}` {d:.1f}" for n, d in mv["per_variant_diagonal_fov_deg"].items()) + ".\n")
    st = intr["view_residual_structure"]
    a("## Per-view residual structure (EIS check)\n")
    a(f"- Corner noise sigma {st['corner_noise_sigma_px']:.3f} px; median per-view mean shift {st['median_view_shift_px']:.3f} px; "
      f"views with shift > 3 sigma: {100*st['frac_views_shift_gt_3sigma']:.0f}%, rotation > 3 sigma: "
      f"{100*st['frac_views_rotation_gt_3sigma']:.0f}% (median |rot| {st['median_abs_rot_mrad']:.3f} mrad), "
      f"scale > 3 sigma: {100*st['frac_views_scale_gt_3sigma']:.0f}%.")
    a(f"- {st['note']}.\n")
    r = intr.get("camera_params_json_comparison")
    if r and not r.get("missing"):
        a("## Comparison with camera_params.json (3D-modelling tool, GH011326)\n")
        a(f"- {r['n_views']} per-view pinhole intrinsics; median fx {r['median_fx']:.1f}, fy {r['median_fy']:.1f}, cx {r['median_cx']:.1f}, cy {r['median_cy']:.1f} "
          f"at an assumed width {r['assumed_ref_width_px']:.1f} px (2*cx; the resolution is not stored).")
        a(f"- Scaled to 2704 px: fx {r['fx_full_res']:.0f}, fy {r['fy_full_res']:.0f} (width 518 would give {r['fx_full_res_if_width_518']:.0f}).")
        a(f"- This model's central focal: {r['model_central_focal_h_px']:.0f} px (h), {r['model_central_focal_v_px']:.0f} px (v); "
          f"ratios ref/model: {r['ratio_ref_fx_over_model_fh']:.3f} (h), {r['ratio_ref_fy_over_model_fv']:.3f} (v).")
        a("- camera_params.json has no distortion, so its single focal length is an average over the frame, not the central value; it is a sanity check only.\n")
    a("## Best pinhole approximation (`pinhole` block of intrinsics.json)\n")
    pk = fits["final"]["pinhole_k5_fxfy"]
    a(f"- `pinhole_k5_fxfy` on all clips: train RMS {pk['rms_train']:.3f} px; held-out within "
      f"{sel['variants']['pinhole_k5_fxfy']['heldout_rms_within_px']:.3f} px; FOV d {fovs['pinhole_k5_fxfy']['diagonal_deg']:.2f} deg; "
      f"fx/fy = {pk['params']['fx'] / pk['params']['fy']:.4f}.\n")
    a("## QA material (for T2v)\n")
    a("- `qa/contact_corners_*.jpg`: detected corners on sample views (red = first corner).")
    a("- `qa/coverage_map.png`: corner occupancy and scatter with the 15% edge bands.")
    a("- `qa/undistorted_*.jpg`: original | rectified by the selected model (red chords join the end corners of the "
      "outer board rows and columns, so the board lines should lie on them) | rectified by the pinhole approximation.")
    a("- `qa/residual_vectors_<variant>.png`, `qa/residual_field_<variant>.png`, `qa/residuals_<variant>.csv`, `qa/per_view_rms.csv`.\n")
    a("## Detection\n")
    ds = fits["detect_summary"]
    a(f"- Frame status counts: {ds['status_counts']}.")
    a(f"- Pattern probe (largest pattern found on the 2 sharpest frames per clip): {ds['pattern_probe_histogram']}.")
    a(f"- Grid sizes used: {intr['pattern_size']['per_view_grid_sizes_used']}.")
    a(f"- Corner-source check (generic-model median error): {fits.get('corner_source_generic_median_px')}.")
    a(f"- cv2.calibrateCamera diagnostic (pinhole k5 from fx=fy=1500, all views): RMS {fits['opencv_pinhole_diagnostic']['rms']:.2f} px.")
    (ctx.run_dir / "report.md").write_text("\n".join(L) + "\n")


# ---------------------------------------------------------------------------


def compare_crop_relation(ref_dir, run_dirs, out_path=None, W=W_DEFAULT, H=H_DEFAULT, n=(41, 25)):
    """Are several EIS modes the same lens with different crops? For each run X, fit a pixel similarity
    u_ref = (u_X - t) / s (crop + resize; optionally plus a small virtual-camera rotation) such that X's
    rays, projected through the reference run's model, land on (u_X - t)/s. Residuals are in reference px.
    The reference should be the widest mode (Off) so its model is not extrapolated."""
    from scipy.optimize import least_squares

    def load(d):
        d = Path(d)
        intr = json.load(open(d / "intrinsics.json"))
        fits = json.load(open(d / "fits.json"))
        sel = intr["model"]["variant"]
        return {"dir": str(d), "eis_mode": intr.get("eis_mode"), "zfov": intr.get("zfov_deg"), "variant": sel,
                "family": VARIANTS[sel][0], "params": fits["final"][sel]["params"], "fov": intr["model"]["fov"],
                "central": intr["model"]["central_focal_px"], "cov": intr["coverage"]["extent_px"]}
    ref = load(ref_dir)
    out = {"reference": {k: ref[k] for k in ("dir", "eis_mode", "zfov", "variant", "fov", "central")}, "runs": []}
    for d in run_dirs:
        X = load(d)
        e = X["cov"]
        uu, vv = np.meshgrid(np.linspace(e["u_min"], e["u_max"], n[0]), np.linspace(e["v_min"], e["v_max"], n[1]))
        u, v = uu.ravel(), vv.ravel()
        xn, yn = unproject(X["family"], X["params"], u, v)
        ok = np.isfinite(xn) & np.isfinite(yn)
        u, v, xn, yn = u[ok], v[ok], xn[ok], yn[ok]
        rays = np.column_stack([xn, -yn, np.ones_like(xn)])
        res = {}
        for label, with_rot, with_zoom in (("crop_scale", False, False), ("crop_scale_rotation", True, False),
                                           ("crop_scale_rotation_rayzoom", True, True)):
            def fun(p):
                s, tx, ty = p[0], p[1], p[2]
                d_ = rays @ rodrigues_batch(p[3:6][None])[0].T if with_rot else rays
                if with_zoom:  # rays scaled about the axis: absorbs the focal-vs-distance degeneracy
                    d_ = np.column_stack([d_[:, 0] * p[6], d_[:, 1] * p[6], d_[:, 2]])
                z = np.where(d_[:, 2] > 1e-9, d_[:, 2], 1e-9)
                ur, vr = project(ref["family"], ref["params"], d_[:, 0] / z, -d_[:, 1] / z)
                rr = np.concatenate([ur - (u - tx) / s, vr - (v - ty) / s])
                return np.where(np.isfinite(rr), rr, INVALID_RES)
            p0 = np.array([X["central"]["vertical"] / ref["central"]["vertical"], (W - 1) / 2 * (1 - 1), 0.0] +
                          ([0.0, 0.0, 0.0] if with_rot else []) + ([1.0] if with_zoom else []))
            # start from a centred crop: u_X - c = s (u_ref - c)  =>  t = c (1 - s)
            p0[1] = (W - 1) / 2 * (1 - p0[0]); p0[2] = (H - 1) / 2 * (1 - p0[0])
            r = least_squares(fun, p0, method="trf", loss="soft_l1", f_scale=1.0, x_scale="jac", max_nfev=2000)
            ee = np.hypot(*r.fun.reshape(2, -1))
            s, tx, ty = r.x[:3]
            res[label] = {"scale_s": float(s), "t_px": [float(tx), float(ty)],
                          "crop_centre_in_ref_px": [float(((W - 1) / 2 - tx) / s), float(((H - 1) / 2 - ty) / s)],
                          "crop_size_in_ref_px": [float(W / s), float(H / s)],
                          "rotation_deg": (np.degrees(np.linalg.norm(r.x[3:6])).item() if with_rot else 0.0),
                          "ray_zoom": float(r.x[6]) if with_zoom else 1.0,
                          "residual_rms_ref_px": float(np.sqrt(np.mean(ee ** 2))),
                          "residual_median_ref_px": float(np.median(ee)), "residual_p90_ref_px": float(np.percentile(ee, 90))}
        out["runs"].append({"dir": X["dir"], "eis_mode": X["eis_mode"], "zfov": X["zfov"], "variant": X["variant"],
                            "fov": X["fov"], "central": X["central"], "relation_to_reference": res,
                            "zfov_tan_ratio_ref_over_X": (math.tan(math.radians(ref["zfov"] / 2)) /
                                                          math.tan(math.radians(X["zfov"] / 2))) if ref["zfov"] and X["zfov"] else None})
    if out_path:
        json.dump(out, open(out_path, "w"), indent=1)
    return out


def contract_family(name):
    """The contract family a variant is reported as (pinhole_k5 = brown_conrady, T29)."""
    return "brown_conrady" if name in ("pinhole_k5", "pinhole_k5_fxfy") else VARIANTS[name][0]


def lens_family_choice(sel, chosen, lens_rule="v1"):
    """Every lens family's held-out score and the choice (preregistration_generic_v1 or _v2, lens_family_selection): the
    rule is the tool's selection rule, by held-out board error only; no camera name decides it."""
    return {"rule": sel.get("rule"), "preregistration": LENS_RULES[lens_rule],
            "chosen_variant": chosen, "chosen_family": contract_family(chosen),
            "best_variant": sel.get("best_variant"), "within_5pct": sel.get("within_5pct"),
            "scores": {n: {"family": contract_family(n), "inner": v.get("inner"),
                           "heldout_rms_within_px": v.get("heldout_rms_within_px"),
                           "heldout_rms_cross_px": v.get("heldout_rms_cross_px"),
                           "n_intrinsics": v.get("n_intrinsics"), "comparison_only": v.get("comparison_only")}
                       for n, v in sel["variants"].items()},
            "floor_generic_central_px": (sel.get("floor_generic_central") or {}).get("heldout_rms_within_px")}


def camera_identity_block(ctx):
    """The board run's camera identity (T29/I06). With --camera-identity (the driver passes the clips' identity, contract
    2.1 camera_identity) it is that identity plus its canonical camera key; the GoPro keys CASN/LINF stay at the top so
    2.0 readers keep working. Without it: the GoPro block of earlier runs."""
    if not ctx.camera_identity:
        return {"CASN": ctx.casn, "LINF": ctx.linf, "model": "GoPro HERO9 Black"}
    ident = dict(ctx.camera_identity)
    out = {"CASN": ctx.casn or None, "LINF": ctx.linf or None, **ident}
    try:
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        import media_identity
        out["camera_key"] = media_identity.canonical_camera_key(ident, ident.get("name"))
    except Exception:  # noqa: BLE001  (the key is informative here; acceptance recomputes it)
        pass
    return out


def clip_frame_size(clips):
    """(width, height) of the clips (ffprobe of each); an error when they differ."""
    sizes = set()
    for c in clips:
        r = subprocess.run(["ffprobe", "-v", "error", "-select_streams", "v:0", "-show_entries", "stream=width,height",
                            "-of", "csv=p=0", c["path"]], capture_output=True, text=True)
        try:
            w, h = (int(x) for x in r.stdout.strip().splitlines()[0].split(",")[:2])
        except (ValueError, IndexError):
            raise SystemExit(f"ffprobe could not read the frame size of {c['path']}")
        sizes.add((w, h))
    if len(sizes) != 1:
        raise SystemExit(f"The checkerboard clips of one run must have one frame size; found {sorted(sizes)}")
    return sizes.pop()


def make_context(args):
    if args.clips:
        clips = read_clip_list(args.clips, device=args.device, eis_mode=args.eis_mode)
    else:
        raise SystemExit("--clips <csv> is required (a clip list: path[,session,duration_s,ZFOV,CASN,LINF,EISA])")
    ctx = RunContext(args.out, args.device, args.eis_mode, clips, tag=args.tag, zfov=args.zfov,
                     casn=args.casn, square_mm=args.square_mm)
    ctx.camera_identity = json.load(open(args.camera_identity, encoding="utf-8")) if args.camera_identity else None
    ctx.lens_rule = args.lens_rule
    ctx.max_views = args.max_views
    ctx.scan_step = args.scan_step if args.scan else None
    return ctx


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if argv and argv[0] == "compare":
        cp = argparse.ArgumentParser(prog="checkerboard_intrinsics.py compare",
                                     description="crop/scale relation of runs to a reference run (e.g. Off)")
        cp.add_argument("--ref", required=True, help="reference run dir (widest mode, e.g. .../A/off)")
        cp.add_argument("--runs", nargs="+", required=True, help="run dirs to relate to the reference")
        cp.add_argument("--out-json", default=None)
        a = cp.parse_args(argv[1:])
        res = compare_crop_relation(a.ref, a.runs, a.out_json)
        print(json.dumps(res, indent=1))
        return
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["run", "stage"])
    ap.add_argument("stage_name", nargs="?", choices=["frames", "scan", "detect", "fit", "report"])
    ap.add_argument("--device", required=True, help="device label, e.g. A or B")
    ap.add_argument("--eis-mode", required=True, help="GPMF EISA stabilisation mode, e.g. 'HS Boost', 'HS EIS', 'N'")
    ap.add_argument("--clips", help="clip list CSV (only `path` is required)")
    ap.add_argument("--tag", default=None, help="optional run tag -> run dir <out>/<device>/<eis_slug>__<tag>")
    ap.add_argument("--zfov", type=float, default=None, help="GPMF ZFOV (deg) if the clip list does not carry it")
    ap.add_argument("--casn", default=None, help="camera serial if the clip list does not carry it")
    ap.add_argument("--square-mm", type=float, default=None,
                    help="checkerboard square size (mm); recorded only, intrinsics do not depend on it")
    ap.add_argument("--pattern", default=None, help="known inner-corner count, e.g. 9x6 (skips the 4..16 probe)")
    ap.add_argument("--camera-identity", default=None,
                    help="JSON file with the clips' camera identity (contract 2.1 camera_identity), written into intrinsics.json")
    ap.add_argument("--lens-rule", default="v1", choices=sorted(LENS_RULES),
                    help="lens-family rule: v1 (fx!=fy comparison only) or generic-2 (preregistration_generic_v2: "
                         "brown_conrady fx!=fy is also a candidate for a camera that is not a GoPro)")
    ap.add_argument("--max-views", type=int, default=None,
                    help="cap on the board views of the run, spread over its clips (default: 40 per clip only)")
    ap.add_argument("--scan", action="store_true",
                    help="T30: scan every --scan-step-th frame at low resolution and pick the views by coverage and pose "
                         "over the whole setting (default: 3 frames per second, 40 views per clip)")
    ap.add_argument("--scan-step", type=int, default=SCAN_STEP_2,
                    help=f"with --scan: scan every k-th frame (1 = every frame; default {SCAN_STEP_2})")
    ap.add_argument("--out", default=str(DEFAULT_OUT))
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 4) - 2))
    ap.add_argument("--k-within", type=int, default=5)
    ap.add_argument("--generic-degree", type=int, default=5)
    ap.add_argument("--loss", default="soft_l1", choices=["soft_l1", "huber", "linear", "cauchy"])
    ap.add_argument("--f-scale", type=float, default=1.0)
    det = ap.add_mutually_exclusive_group()
    det.add_argument("--isolated-detection", action="store_true",
                     help="reproducible board detection, one fresh process per frame (the default)")
    det.add_argument("--shared-detection", action="store_true",
                     help="shared worker processes: ~3%% faster, but borderline frames may differ between runs")
    args = ap.parse_args(argv)
    if args.shared_detection:
        os.environ[ISOLATED_ENV] = "0"   # inherited by the worker processes
    elif args.isolated_detection:
        os.environ[ISOLATED_ENV] = "1"
    ctx = make_context(args)
    size = clip_frame_size(ctx.clips)
    if size != (W_DEFAULT, H_DEFAULT):
        # T29: any camera. The lens functions take the frame size at import, so run again with it set (workers inherit it)
        if os.environ.get(FRAME_SIZE_ENV):
            raise SystemExit(f"{FRAME_SIZE_ENV}={os.environ[FRAME_SIZE_ENV]} differs from the clips' size {size[0]}x{size[1]}")
        env = dict(os.environ, **{FRAME_SIZE_ENV: f"{size[0]}x{size[1]}"})
        print(f"clips are {size[0]}x{size[1]}: running with {FRAME_SIZE_ENV} set", flush=True)
        raise SystemExit(subprocess.run([sys.executable, "-X", "utf8", "-I", str(Path(__file__).resolve())] + list(argv),
                                        env=env).returncode)
    ctx.run_dir.mkdir(parents=True, exist_ok=True)
    pattern = tuple(int(x) for x in args.pattern.lower().split("x")) if args.pattern else None
    print(f"run: {json.dumps(ctx.describe())}", flush=True)
    stages = ["scan" if ctx.scan_step else "frames", "detect", "fit", "report"] if args.cmd == "run" else [args.stage_name]
    for s in stages:
        t0 = time.time()
        print(f"[{s}]", flush=True)
        if s == "frames":
            stage_frames(ctx, args.workers)
        elif s == "scan":
            ctx.scan_step = ctx.scan_step or args.scan_step
            stage_scan_2(ctx, args.workers, pattern)
        elif s == "detect" and ctx.scan_step:
            stage_detect_2(ctx, args.workers, pattern)
        elif s == "detect":
            stage_detect(ctx, args.workers, pattern)
        elif s == "fit":
            stage_fit(ctx, args.workers, args.k_within, args.loss, args.f_scale, generic_degree=args.generic_degree)
        elif s == "report":
            stage_report(ctx)
        print(f"[{s}] {time.time() - t0:.1f} s", flush=True)


if __name__ == "__main__":
    main()
