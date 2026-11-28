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

Square size is unknown and set to 1 unit; intrinsics do not depend on it.

Usage
-----
    python3 -I tools/checkerboard_intrinsics.py run   [--out calibration_runs/intrinsics]
    python3 -I tools/checkerboard_intrinsics.py stage frames|detect|fit|report
"""
from __future__ import annotations

import os

# Each worker runs single-threaded numpy; parallelism comes from multiprocessing.
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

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

def _scipy_spatial_guard():
    """The local scipy 1.18 install carries stale 1.16.2 extension modules in scipy/spatial
    (ImportError: scipy._cyutility does not export ... slice_memviewslice). scipy.optimize
    imports scipy.spatial only for shgo; install a stub so least_squares/brentq still load.
    Nothing here uses scipy.spatial."""
    import types
    try:
        import scipy.spatial  # noqa: F401
    except ImportError as e:
        import scipy
        stub = types.ModuleType("scipy.spatial")
        stub.__path__ = []
        _msg = f"scipy.spatial unavailable (broken install: {e})"

        def _ga(name):
            raise ImportError(_msg + f"; requested {name}")

        stub.__getattr__ = _ga
        sys.modules["scipy.spatial"] = stub
        scipy.spatial = stub


_scipy_spatial_guard()

REPO = Path(__file__).resolve().parents[1]
DEFAULT_OUT = REPO / "calibration_runs" / "intrinsics"
W_DEFAULT, H_DEFAULT = 2704, 1520
ZFOV_A = 122.113
ZFOV_B = 138.034
CASN_A = "C3441325988007"
CASN_B = "C3441327549773"
EIS_A = "HS Boost"  # GPMF EISA of every A clip, checkerboards included (T1b)
EIS_B = "HS EIS"    # GPMF EISA of B's Feb 2026 clips (ZFOV 138.034)
N_WATER = 1.333  # refractive index for the flat-port argument (pool water)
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
    a = np.full(target.shape, float(lo))
    b = np.full(target.shape, float(hi))
    fa = f(a) - target
    fb = f(b) - target
    out_of_range = (fa > 0) | (fb < 0)
    x = np.clip(target, a, b) if lo <= 0 <= hi else 0.5 * (a + b)
    for _ in range(iters):
        fx_ = f(x) - target
        # keep the bracket
        pos = fx_ > 0
        b = np.where(pos, x, b)
        a = np.where(pos, a, x)
        d = df(x)
        with np.errstate(invalid="ignore", divide="ignore"):
            xn = x - fx_ / d
        bad = ~np.isfinite(xn) | (xn <= a) | (xn >= b) | (d <= 0)
        xn = np.where(bad, 0.5 * (a + b), xn)
        step = np.abs(xn - x)
        x = xn
        if np.all((step < 1e-15) | out_of_range | (fx_ == 0)):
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
}
COMPARISON_ONLY = {"pinhole_k5_fxfy", "fisheye_k4_fxfy"}


def variant_names(name):
    fam, inner, eq, na, _ = VARIANTS[name]
    f = ["f"] if eq else ["fx", "fy"]
    if fam == "pinhole":
        return f + ["cx", "cy", "k1", "k2", "p1", "p2", "k3"]
    if fam == "fisheye":
        return f + ["cx", "cy", "k1", "k2", "k3", "k4"]
    ks = ["k1", "k2"] if inner == "pinhole" else ["k1", "k2", "k3", "k4"]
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
    return {
        "inner_family": inner,
        "inner": {k: d[k] for k in ["fx", "fy", "cx", "cy"] + ks},
        "sensor_width_px": 4.0 / 3.0 * H,
        "output_width_px": float(W),
        "remap_coeffs": [d[f"a{2 * i + 1}"] for i in range(na)],
    }


def params_to_vec(name, p):
    fam, inner, eq, na, _ = VARIANTS[name]
    flat = dict(p["inner"]) if fam == "superview" else dict(p)
    if fam == "superview":
        for i in range(na):
            flat[f"a{2 * i + 1}"] = p["remap_coeffs"][i] if i < len(p["remap_coeffs"]) else 0.0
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
    bad = ~np.isfinite(ru) | ~np.isfinite(rv) | (z <= 1e-9)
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
            o = obj[ok].astype(np.float64)
            try:
                good, rv, tv = cv2.solvePnP(o, pts, np.eye(3), None, flags=cv2.SOLVEPNP_IPPE)
                if not good:
                    good, rv, tv = cv2.solvePnP(o, pts, np.eye(3), None)
                if good:
                    pose = np.concatenate([rv.ravel(), tv.ravel()])
            except cv2.error:
                pass
        poses.append(pose)
    return np.array(poses, dtype=float)


def stack_views(views):
    obj = np.concatenate([v[0] for v in views]).astype(float)
    img = np.concatenate([v[1] for v in views]).astype(float)
    vid = np.concatenate([np.full(len(v[0]), i) for i, v in enumerate(views)])
    return obj, img, vid


def fit_model_to_reference(name, ref_family, ref_params, x0, W=W_DEFAULT, H=H_DEFAULT,
                           margin=0.0):
    """Initialise a variant by matching a reference model's pixel->ray map over the frame."""
    from scipy.optimize import least_squares
    uu, vv = np.meshgrid(np.linspace(margin, W - 1 - margin, 41), np.linspace(margin, H - 1 - margin, 25))
    xn, yn = unproject(ref_family, ref_params, uu.ravel(), vv.ravel())
    ok = np.isfinite(xn) & np.isfinite(yn)
    xn, yn, uo, vo = xn[ok], yn[ok], uu.ravel()[ok], vv.ravel()[ok]
    fam = VARIANTS[name][0]

    def fun(x):
        u, v = project(fam, vec_to_params(name, x, W, H), xn, yn)
        r = np.concatenate([u - uo, v - vo])
        return np.where(np.isfinite(r), r, INVALID_RES)

    res = least_squares(fun, x0, method="trf", loss="soft_l1", f_scale=2.0, x_scale="jac", max_nfev=2000)
    return res.x, float(np.sqrt(np.mean(res.fun ** 2)))


# ---------------------------------------------------------------------------
# Stage 1: frame sampling
# ---------------------------------------------------------------------------


def read_clips(out):
    rows = list(csv.DictReader(open(out / "checkerboard_clips.csv")))
    clips = []
    for r in rows:
        p = Path(r["path"])
        clips.append({
            "device": r["device"], "path": str(p), "clip": p.stem,
            "session": p.parent.name.replace("checkerboard_", ""),
            "duration_s": float(r["duration_s"]), "VFOV": r["VFOV"], "ZFOV": float(r["ZFOV"]),
            "CASN": r.get("CASN", ""), "LINF": r.get("LINF", ""),
        })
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


def stage_frames(out, workers):
    clips = [c for c in read_clips(out) if c["device"] == "A"]
    frames_dir = out / "frames"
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


def _pattern_probe_task(args):
    path, sizes = args
    g = cv2.imread(str(path), cv2.IMREAD_GRAYSCALE)
    found = []
    for (c, r) in sizes:
        ok, _ = cv2.findChessboardCornersSB(g, (c, r), cv2.CALIB_CB_NORMALIZE_IMAGE)
        if ok:
            found.append((c, r))
    return found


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
    found = None
    for (pc, pr) in sizes:
        ok, corners = cv2.findChessboardCornersSB(g, (pc, pr), _sb_flags(False))
        if ok and corners is not None and corners.shape[0] == pc * pr:
            found = (pc, pr, corners)
            break
    if found is None:
        return {"ok": False, "reason": "not_found"}
    C, R = found[0], found[1]  # corners are row-major with C (pattern width) per row
    c = found[2].reshape(-1, 2).astype(np.float64)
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


def stage_detect(out, workers):
    frames_dir = out / "frames"
    clips = [c for c in read_clips(out) if c["device"] == "A"]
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
    t0 = time.time()
    probe_cache = out / "A" / "pattern_probe.json"
    probe_files = [str(paths[j][3]) for j in probe]
    cached = json.load(open(probe_cache)) if probe_cache.exists() else None
    if cached and cached.get("files") == probe_files:
        found = [[tuple(s) for s in f] for f in cached["found"]]
    else:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            found = list(ex.map(_pattern_probe_task, [(paths[j][3], sizes) for j in probe]))
        json.dump({"files": probe_files, "sizes": sizes, "found": found}, open(probe_cache, "w"))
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
    if winner is None:
        raise RuntimeError("no checkerboard pattern found on the sharpest frames")
    print(f"  pattern winner (inner corners, cols x rows): {winner[0]}x{winner[1]}")

    # full detection on sharp frames, allowing partial (sub-)grids with CALIB_CB_LARGER
    min_pattern = (4, 3)
    ladder = pattern_ladder(winner, *min_pattern)
    todo = [j for j in range(len(paths)) if keep_sharp[j]]
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=workers) as ex:
        det = list(ex.map(_detect_task, [(paths[j][3], ladder, 11) for j in todo], chunksize=1))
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
               "probe_frames": len(probe), "min_pattern": list(min_pattern),
               "detection_ladder": [list(x) for x in ladder],
               "status_counts": {}}
    for r in records:
        summary["status_counts"][r["status"]] = summary["status_counts"].get(r["status"], 0) + 1
    json.dump({"summary": summary, "records": records}, open(out / "A" / "detections.json", "w"))
    print(f"  status counts: {summary['status_counts']}")
    return summary


# ---------------------------------------------------------------------------
# Stage 3: views, coverage, fits, held-out selection
# ---------------------------------------------------------------------------


def load_views(out, corner_key="corners_sb", max_per_clip=40):
    D = json.load(open(out / "A" / "detections.json"))
    recs = [r for r in D["records"] if r["status"] == "detected"]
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


REF_VARIANT = "superview_pinhole_a2"


def reference_init(views, W=W_DEFAULT, H=H_DEFAULT, loss="soft_l1", f_scale=1.0,
                   f_grid=(700, 850, 1000, 1150, 1300, 1500, 1750), a1_grid=(0.72, 0.79, 0.86)):
    """Robust start: SuperView (inner pinhole fx=fy, [a1,a3]) from a grid over the inner focal
    length and the central stretch a1 (a3 = 1 - a1 maps sensor edges to output edges). Each grid
    point gets PnP poses and a pose-only BA; the best one seeds a joint BA on all views.

    cv2.calibrateCamera cannot be the initializer here: the SuperView horizontal stretch grows
    towards the left/right edges (non-radial), and OpenCV's Brown model diverges (fx ~ 1e4)."""
    name = REF_VARIANT
    Ws = 4.0 / 3.0 * H
    vl = [(v["obj"], v["img"]) for v in views]
    obj, img, vid = stack_views(vl)
    grid = []
    for f0 in f_grid:
        for a1 in a1_grid:
            p = {"inner_family": "pinhole",
                 "inner": {"fx": f0, "fy": f0, "cx": (Ws - 1) / 2, "cy": (H - 1) / 2, "k1": 0.0, "k2": 0.0},
                 "sensor_width_px": Ws, "output_width_px": float(W), "remap_coeffs": [a1, 1 - a1]}
            x0 = params_to_vec(name, p)
            poses0 = init_poses(name, x0, vl, W, H)
            _, poses, r, res = bundle_adjust(name, x0, poses0, obj, img, vid, W, H, loss, f_scale,
                                             fix_intr=True, max_nfev=30)
            grid.append((float(res.cost), f0, a1, x0, poses))
    grid.sort(key=lambda g: g[0])
    cost, f0, a1, x0, poses0 = grid[0]
    intr, poses, r, res = bundle_adjust(name, x0, poses0, obj, img, vid, W, H, loss, f_scale)
    rms = float(np.sqrt(np.mean(np.sum(r * r, 1))))
    return {"variant": name, "params": vec_to_params(name, intr, W, H), "intr": intr.tolist(),
            "poses": poses, "rms": rms, "grid_best": {"f0": f0, "a1": a1, "cost": cost},
            "grid": [{"f0": g[1], "a1": g[2], "cost": g[0]} for g in grid]}


def initial_intrinsics(name, ref, W=W_DEFAULT, H=H_DEFAULT):
    """Initial vector for a variant by matching the SuperView reference's ray map over the frame."""
    fam, inner, eq, na, _ = VARIANTS[name]
    rp = ref["params"]
    if name == REF_VARIANT:
        return np.asarray(ref["intr"], float)
    fh, fv = central_focal("superview", rp, W, H)
    u0, v0 = project("superview", rp, np.array([0.0]), np.array([0.0]))
    if fam == "superview":
        inn = dict(rp["inner"], k3=0.0, k4=0.0)
        if inner == "fisheye":
            inn.update(k1=0.0, k2=0.0)
        a = list(rp["remap_coeffs"]) + [0.0] * (na - len(rp["remap_coeffs"]))
        x0 = params_to_vec(name, {"inner": inn, "remap_coeffs": a[:na]})
    else:
        x0 = params_to_vec(name, {"fx": fh, "fy": fv, "cx": float(u0[0]), "cy": float(v0[0]),
                                  "k1": 0, "k2": 0, "p1": 0, "p2": 0, "k3": 0, "k4": 0})
    x, _ = fit_model_to_reference(name, "superview", rp, x0, W, H, margin=0.0)
    return x


def fit_variant(name, views, ref, ref_poses, W=W_DEFAULT, H=H_DEFAULT, loss="soft_l1", f_scale=1.0):
    obj, img, vid = stack_views([(v["obj"], v["img"]) for v in views])
    x0 = initial_intrinsics(name, ref, W, H)
    poses0 = (np.array(ref_poses, float) if ref_poses is not None
              else init_poses(name, x0, [(v["obj"], v["img"]) for v in views], W, H))
    # refine poses with intrinsics fixed first, then joint BA
    _, poses0, _, _ = bundle_adjust(name, x0, poses0, obj, img, vid, W, H, loss, f_scale, fix_intr=True, max_nfev=50)
    intr, poses, r, res = bundle_adjust(name, x0, poses0, obj, img, vid, W, H, loss, f_scale)
    vr = per_view_rms(r, vid, len(views))
    return {"variant": name, "intr": intr.tolist(), "params": vec_to_params(name, intr, W, H),
            "poses": poses.tolist(), "rms_train": float(np.sqrt(np.mean(np.sum(r * r, 1)))),
            "median_err_train": float(np.median(np.linalg.norm(r, axis=1))),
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
    name, train, test, ref, ref_poses, loss, f_scale, tag = args
    t0 = time.time()
    fit = fit_variant(name, train, ref, ref_poses, loss=loss, f_scale=f_scale)
    ev = evaluate_heldout(name, fit["intr"], test, loss=loss, f_scale=f_scale) if test else None
    return {"tag": tag, "variant": name, "fit": fit, "heldout": ev, "seconds": round(time.time() - t0, 1)}


def _pin_task(args):
    views, fx_eq_fy = args
    return opencv_pinhole_init(views, W_DEFAULT, H_DEFAULT, fx_eq_fy)


def _ref_task(args):
    views, loss, f_scale = args
    return reference_init(views, loss=loss, f_scale=f_scale)


def make_folds(views, k_within):
    """Whole-clip folds: K folds within each session, plus the two cross-session splits."""
    folds = []
    sessions = sorted({v["session"] for v in views})
    for s in sessions:
        clips = sorted({v["clip"] for v in views if v["session"] == s})
        k = min(k_within, len(clips))
        groups = [clips[i::k] for i in range(k)]
        for gi, g in enumerate(groups):
            test = [v for v in views if v["clip"] in g]
            train = [v for v in views if v["clip"] not in g]
            folds.append({"tag": f"within_{s}_fold{gi}", "kind": "within", "session": s,
                          "test_clips": g, "train": train, "test": test})
    for s in sessions:
        others = [t for t in sessions if t != s]
        for t in others:
            folds.append({"tag": f"cross_train_{s}_test_{t}", "kind": "cross", "session": t,
                          "test_clips": sorted({v["clip"] for v in views if v["session"] == t}),
                          "train": [v for v in views if v["session"] == s],
                          "test": [v for v in views if v["session"] == t]})
    return folds


def stage_fit(out, workers, k_within=5, loss="soft_l1", f_scale=1.0, corner_key=None):
    t_start = time.time()
    adir = out / "A"
    # corner source: compare SB corners vs cornerSubPix on the SuperView reference fit
    vsets = {key: load_views(out, key)[0] for key in ("corners_sb", "corners_subpix")}
    with ProcessPoolExecutor(max_workers=3) as ex:
        fut_cv = ex.submit(_pin_task, (vsets["corners_sb"], False))  # diagnostic only
        refs = dict(zip(vsets, ex.map(_ref_task, [(vsets[k], loss, f_scale) for k in vsets])))
        choice = {k: refs[k]["rms"] for k in refs}
        if corner_key is None:
            corner_key = min(choice, key=choice.get)
        print(f"  corner source RMS ({REF_VARIANT} reference BA, all views): {choice} -> using {corner_key}")
        cv_p, _, cv_rms = fut_cv.result()
    print(f"  cv2.calibrateCamera (pinhole k5, fx!=fy) diagnostic: RMS {cv_rms:.2f} px, fx {cv_p['fx']:.0f}, fy {cv_p['fy']:.0f}")
    views, det_summary = load_views(out, corner_key)
    ref = refs[corner_key]
    print(f"  {len(views)} views from {len({v['clip'] for v in views})} clips; reference grid best {ref['grid_best']}, "
          f"reference RMS {ref['rms']:.3f} px")

    # --- pass 1: full-data fit of every variant, then per-view outlier rejection
    names = list(VARIANTS)
    ref_light = {k: ref[k] for k in ("variant", "params", "intr")}
    with ProcessPoolExecutor(max_workers=workers) as ex:
        p1 = list(ex.map(_fold_task, [(n, views, None, ref_light, ref["poses"], loss, f_scale, "pass1") for n in names]))
    vr = np.array([r["fit"]["per_view_rms"] for r in p1])  # (variants, views)
    best_per_view = np.nanmin(vr, axis=0)
    med = float(np.median(best_per_view))
    thr = max(4.0 * med, 2.0)
    keep = best_per_view <= thr
    rejected = [{"frame_file": views[i]["frame_file"], "best_rms_px": float(best_per_view[i])}
                for i in np.nonzero(~keep)[0]]
    print(f"  pass1 done ({time.time() - t_start:.0f} s); train RMS: "
          + ", ".join(f"{r['variant']} {r['fit']['rms_train']:.3f}" for r in p1))
    print(f"  per-view outlier threshold {thr:.2f} px (4x median of best-model view RMS, min 2 px): "
          f"rejected {len(rejected)} views")
    p1_ref = [r for r in p1 if r["variant"] == REF_VARIANT][0]["fit"]
    ref_poses_kept = np.array(p1_ref["poses"])[keep]
    ref_light = {"variant": REF_VARIANT, "params": p1_ref["params"], "intr": p1_ref["intr"]}
    views = [v for v, k in zip(views, keep) if k]

    # --- pass 2: final fits + held-out folds
    folds = make_folds(views, k_within)
    tasks = []
    for n in names:
        tasks.append((n, views, None, ref_light, ref_poses_kept, loss, f_scale, "final"))
        for f in folds:
            # The all-data SuperView reference is only an initializer: intrinsics and poses are
            # re-fitted by BA on the train clips alone (poses re-initialised by PnP).
            tasks.append((n, f["train"], f["test"], ref_light, None, loss, f_scale, f["tag"]))
    print(f"  pass2: {len(tasks)} fits ({len(names)} variants x ({len(folds)} folds + final)) on {workers} workers")
    with ProcessPoolExecutor(max_workers=workers) as ex:
        results = list(ex.map(_fold_task, tasks))
    print(f"  pass2 done ({time.time() - t_start:.0f} s)")

    final = {r["variant"]: r["fit"] for r in results if r["tag"] == "final"}
    selection = {"loss": loss, "f_scale_px": f_scale, "k_within_session_folds": k_within,
                 "folds": [{"tag": f["tag"], "kind": f["kind"], "test_clips": f["test_clips"],
                            "n_train_views": len(f["train"]), "n_test_views": len(f["test"])} for f in folds],
                 "variants": {}}
    for n in names:
        rs = [r for r in results if r["variant"] == n and r["tag"] != "final"]
        by = {r["tag"]: r["heldout"] for r in rs}
        within = [by[f["tag"]] for f in folds if f["kind"] == "within"]
        cross = [by[f["tag"]] for f in folds if f["kind"] == "cross"]
        pooled = lambda L: math.sqrt(sum(x["sum_sq"] for x in L) / sum(x["n_points"] for x in L))
        selection["variants"][n] = {
            "family": VARIANTS[n][0], "inner": VARIANTS[n][1], "fx_eq_fy": VARIANTS[n][2],
            "n_intrinsics": len(variant_names(n)), "comparison_only": n in COMPARISON_ONLY,
            "heldout_rms_within_px": pooled(within), "heldout_rms_cross_px": pooled(cross),
            "heldout_rms_all_px": pooled(within + cross),
            "heldout_median_within_px": float(np.median([x["median"] for x in within])),
            "per_fold": {t: {"rms": h["rms"], "median": h["median"], "p90": h["p90"], "n_views": h["n_views"]}
                         for t, h in by.items()},
            "fold_intrinsics": {r["tag"]: r["fit"]["params"] for r in rs},
            "train_rms_final_px": final[n]["rms_train"],
        }
    # selection rule: simplest family within 5% of the best held-out (within-session) RMS
    cands = {n: s for n, s in selection["variants"].items() if not s["comparison_only"]}
    best = min(cands, key=lambda n: cands[n]["heldout_rms_within_px"])
    best_val = cands[best]["heldout_rms_within_px"]
    ok = [n for n in cands if cands[n]["heldout_rms_within_px"] <= 1.05 * best_val]
    chosen = min(ok, key=lambda n: (VARIANTS[n][4], cands[n]["n_intrinsics"], cands[n]["heldout_rms_within_px"]))
    selection["best_variant"] = best
    selection["best_heldout_rms_within_px"] = best_val
    selection["within_5pct"] = ok
    selection["selected_variant"] = chosen
    selection["rule"] = ("primary score = pooled held-out RMS over the within-session whole-clip folds; "
                         "pick the simplest family (pinhole < fisheye < superview-pinhole < superview-fisheye, "
                         "then fewer intrinsics) whose score is within 5% of the best; fx!=fy variants are "
                         "comparison only; the cross-session score is reported as a stability check")
    fit_out = {"views": [{k: v[k] for k in ("clip", "session", "frame_file", "rows", "cols")} for v in views],
               "rejected_views": rejected, "outlier_threshold_px": thr,
               "corner_source": corner_key, "corner_source_rms": choice,
               "opencv_pinhole_diagnostic": {"params": cv_p, "rms": cv_rms,
                                             "note": "cv2.calibrateCamera k5 fx!=fy from fx=fy=1500; diverges"},
               "reference_init": {"variant": REF_VARIANT, "grid_best": ref["grid_best"], "grid": ref["grid"],
                                  "rms": ref["rms"]},
               "final": final, "selection": selection, "detect_summary": det_summary,
               "elapsed_s": round(time.time() - t_start, 1)}
    json.dump(fit_out, open(adir / "fits.json", "w"), default=float)
    print(f"  selected {chosen} (best {best}: {best_val:.3f} px; within 5%: {ok})")
    return fit_out


# ---------------------------------------------------------------------------
# Stage 4: report, JSON outputs, QA
# ---------------------------------------------------------------------------


def to_contract_model(name, params):
    fam = VARIANTS[name][0]
    if fam == "pinhole":
        return {"family": "pinhole", "params": {},
                "camera": {k: params[k] for k in ("fx", "fy", "cx", "cy", "k1", "k2", "p1", "p2", "k3")},
                "tangential_convention": "p1,p2 in OpenCV y-down convention (p1_up = -p1)"}
    return {"family": fam, "params": params}


def medium_verdict(fov, zfov=ZFOV_A, n=N_WATER):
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


def _scale_focals(name, params, lam):
    fam = VARIANTS[name][0]
    p = json.loads(json.dumps(params))
    tgt = p["inner"] if fam == "superview" else p
    tgt["fx"] *= lam
    tgt["fy"] *= lam
    return p


def b_prior(name, params, W, H, verdict):
    """Rescale A's focal lengths so the diagonal FOV matches B's ZFOV."""
    from scipy.optimize import brentq
    fam = VARIANTS[name][0]
    dA = model_fov(fam, params, W, H)["diagonal_deg"]
    underwater = verdict["verdict"] == "underwater_flat_port"
    if underwater:
        to_w = lambda z: 2 * math.degrees(math.asin(math.sin(math.radians(z / 2)) / N_WATER))
        # A's in-water diagonal maps to an effective in-air value; carry B's ZFOV offset through Snell.
        eff_air_A = 2 * math.degrees(math.asin(min(1.0, N_WATER * math.sin(math.radians(dA / 2)))))
        eff_air_B = eff_air_A * ZFOV_B / ZFOV_A
        target = 2 * math.degrees(math.asin(min(1.0, math.sin(math.radians(eff_air_B / 2)) / N_WATER)))
        method = ("underwater flat port: A's fitted diagonal FOV dA is converted to an in-air equivalent "
                  "via Snell (sin(a)=n sin(w), n=1.333), multiplied by ZFOV_B/ZFOV_A, converted back to "
                  "water, and all focal lengths (fx, fy; inner fx, fy for SuperView) are scaled by one "
                  "factor lambda found by root-finding so the model's diagonal FOV equals that target. "
                  "Principal point, distortion and remap coefficients are kept.")
        alt_target = dA * ZFOV_B / ZFOV_A
    else:
        target = dA * ZFOV_B / ZFOV_A
        method = ("diagonal FOV ratio: target = dA * ZFOV_B/ZFOV_A; all focal lengths scaled by one factor "
                  "lambda found by root-finding so the model's diagonal FOV equals the target.")
        alt_target = None
    f = lambda lam: model_fov(fam, _scale_focals(name, params, lam), W, H)["diagonal_deg"] - target
    lam = brentq(f, 0.3, 1.5, xtol=1e-10)
    pB = _scale_focals(name, params, lam)
    out = {"lambda_focal_scale": lam, "target_diagonal_fov_deg": target, "A_diagonal_fov_deg": dA,
           "method": method, "params": pB, "fov": model_fov(fam, pB, W, H)}
    if alt_target is not None:
        lam2 = brentq(lambda l: model_fov(fam, _scale_focals(name, params, l), W, H)["diagonal_deg"] - alt_target, 0.3, 1.5)
        out["alternative_plain_ratio"] = {"target_diagonal_fov_deg": alt_target, "lambda_focal_scale": lam2}
    return out


def best_pinhole_approx(fits):
    p = fits["final"]["pinhole_k5_fxfy"]["params"]
    K = [[p["fx"], 0.0, p["cx"]], [0.0, p["fy"], p["cy"]], [0.0, 0.0, 1.0]]
    return {"camera_matrix": K, "dist_coeffs": [[p["k1"], p["k2"], p["p1"], p["p2"], p["k3"]]],
            "source_variant": "pinhole_k5_fxfy",
            "convention": "OpenCV (camera y down), dist = [k1,k2,p1,p2,k3]"}


def draw_qa(out, fits, sel_name, W=W_DEFAULT, H=H_DEFAULT):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    qa = out / "A" / "qa"
    qa.mkdir(parents=True, exist_ok=True)
    fam = VARIANTS[sel_name][0]
    params = fits["final"][sel_name]["params"]
    views = fits["views"]
    det = {r["frame_file"]: r for r in json.load(open(out / "A" / "detections.json"))["records"]}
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
    p = Path("/media/spin/anas/data/calf/Calibration/device3_calibration/3d_modeling/camera_params.json")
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
            "distortion": "none (pinhole, per-view)"}


def stage_report(out):
    W, H = W_DEFAULT, H_DEFAULT
    adir = out / "A"
    fits = json.load(open(adir / "fits.json"))
    views, _ = load_views(out, fits["corner_source"])
    keep = {v["frame_file"] for v in fits["views"]}
    views = [v for v in views if v["frame_file"] in keep]
    cov = coverage(views, W, H)
    fits["coverage"] = cov
    sel = fits["selection"]
    sel_name = sel["selected_variant"]
    fam = VARIANTS[sel_name][0]
    params = fits["final"][sel_name]["params"]
    fovs = {n: model_fov(VARIANTS[n][0], fits["final"][n]["params"], W, H) for n in VARIANTS}
    cfoc = {n: central_focal(VARIANTS[n][0], fits["final"][n]["params"], W, H) for n in VARIANTS}
    verdict = medium_verdict(fovs[sel_name])
    verdict["per_variant_diagonal_fov_deg"] = {n: fovs[n]["diagonal_deg"] for n in VARIANTS}
    ref = reference_camera_params(W, H)
    fh, fv = cfoc[sel_name]
    ref["model_central_focal_h_px"] = fh
    ref["model_central_focal_v_px"] = fv
    ref["ratio_ref_fx_over_model_fh"] = ref["fx_full_res"] / fh
    ref["ratio_ref_fy_over_model_fv"] = ref["fy_full_res"] / fv

    det = json.load(open(adir / "detections.json"))["summary"]
    winner = det["pattern_winner_cols_rows"]
    sizes = {}
    for v in views:
        k = f"{max(v['cols'], v['rows'])}x{min(v['cols'], v['rows'])}"
        sizes[k] = sizes.get(k, 0) + 1

    pin = best_pinhole_approx(fits)
    model_block = to_contract_model(sel_name, params)
    model_block.update({"variant": sel_name, "fov": fovs[sel_name],
                        "central_focal_px": {"horizontal": fh, "vertical": fv},
                        "train_rms_px": fits["final"][sel_name]["rms_train"],
                        "heldout_rms_within_px": sel["variants"][sel_name]["heldout_rms_within_px"],
                        "heldout_rms_cross_px": sel["variants"][sel_name]["heldout_rms_cross_px"]})
    sel_out = {k: v for k, v in sel.items() if k != "variants"}
    sel_out["variants"] = {n: {k: v for k, v in s.items() if k != "fold_intrinsics"} for n, s in sel["variants"].items()}
    sel_out["variants_final_params"] = {n: fits["final"][n]["params"] for n in VARIANTS}
    sel_out["variants_fov_deg"] = fovs
    sel_out["variants_central_focal_px"] = {n: {"horizontal": cfoc[n][0], "vertical": cfoc[n][1]} for n in VARIANTS}
    sel_out["fold_stability_selected"] = sel["variants"][sel_name]["fold_intrinsics"]
    clips = [c for c in read_clips(out) if c["device"] == "A"]
    intr = {
        "schema": "checkerboard-intrinsics/1.0",
        "device": "A",
        "created": _dt.datetime.now().isoformat(timespec="seconds"),
        "tool": "tools/checkerboard_intrinsics.py",
        "resolution": {"width": W, "height": H},
        "pinhole": pin,
        "model": model_block,
        "selection": sel_out,
        "coverage": cov,
        "medium_verdict": verdict,
        "pattern_size": {"inner_corners_cols_rows_winner": winner, "probe_histogram": det["pattern_probe_histogram"],
                         "per_view_grid_sizes_used": sizes,
                         "note": "partial boards are used (largest fixed-size sub-grid per frame); square size = 1 unit"},
        "n_views_used": len(views),
        "n_views_rejected_outlier": len(fits["rejected_views"]),
        "outlier_threshold_px": fits["outlier_threshold_px"],
        "corner_source": fits["corner_source"],
        "camera_identity": {"CASN": CASN_A, "LINF": clips[0]["LINF"], "model": "GoPro HERO9 Black"},
        "lens_mode": "S",
        "eis_mode": EIS_A,
        "zfov_deg": ZFOV_A,
        "camera_params_json_comparison": ref,
        "sessions": sorted({v["session"] for v in views}),
        "clips": [{"clip": c["clip"], "session": c["session"], "path": c["path"],
                   "n_views": sum(1 for v in views if v["clip"] == c["clip"])} for c in clips],
        "conventions": {"camera_frame": "x right, y up, z forward (contract)",
                        "pinhole_block": "OpenCV y-down (cam_projection.jl get_cam_fov_fromparam format)",
                        "fisheye_superview_params": "contract format; numbers equal OpenCV's fisheye K/D"},
    }
    json.dump(intr, open(adir / "intrinsics.json", "w"), indent=1, default=float)

    # B prior
    bp = b_prior(sel_name, params, W, H, verdict)
    bdir = out / "B"
    bdir.mkdir(parents=True, exist_ok=True)
    bfam = fam
    prior = {
        "schema": "checkerboard-intrinsics/1.0",
        "device": "B",
        "label": "prior_derived_from_A",
        "created": _dt.datetime.now().isoformat(timespec="seconds"),
        "resolution": {"width": W, "height": H},
        "model": dict(to_contract_model(sel_name, bp["params"]), variant=sel_name, fov=bp["fov"],
                      central_focal_px=dict(zip(("horizontal", "vertical"), central_focal(bfam, bp["params"], W, H)))),
        "derivation": {k: v for k, v in bp.items() if k != "params"},
        "source_A": {"path": str(adir / "intrinsics.json"), "sha256": sha256(adir / "intrinsics.json"),
                     "variant": sel_name, "zfov_deg": ZFOV_A, "LINF": clips[0]["LINF"]},
        "zfov_deg": ZFOV_B,
        "zfov_applies_to": "B recordings of 2026-02-06 and 2026-02-09 (ZFOV 138.034). B clips with ZFOV 122.113 "
                           "(2025-05, 2026-11-13) should use A's model shape at A's scale as their prior instead.",
        "camera_identity": {"CASN": CASN_B, "LINF": "LKO2032804403377", "model": "GoPro HERO9 Black"},
        "lens_mode": "S",
        "eis_mode": EIS_B,
        "source_eis_mode": EIS_A,
        "uncertainty": ("A 'HS Boost' model converted to B's 'HS EIS' framing by the ZFOV ratio only. "
                        "B is a different physical lens (LINF LKO... vs A's LBO...), possibly a different port and "
                        "mounting; only the focal scale is changed, the distortion shape, principal point and "
                        "SuperView remap are A's. Expect several % focal error and tens of px at the frame edges. "
                        "Record a B checkerboard (same lens setting, ZFOV 138.034) to replace this prior."),
    }
    if bfam == "pinhole":
        p = bp["params"]
        prior["pinhole"] = {"camera_matrix": [[p["fx"], 0, p["cx"]], [0, p["fy"], p["cy"]], [0, 0, 1]],
                            "dist_coeffs": [[p["k1"], p["k2"], p["p1"], p["p2"], p["k3"]]]}
    else:
        pp = _scale_focals("pinhole_k5_fxfy", fits["final"]["pinhole_k5_fxfy"]["params"], 1.0)
        f = lambda lam: model_fov("pinhole", _scale_focals("pinhole_k5_fxfy", pp, lam), W, H)["diagonal_deg"] - bp["target_diagonal_fov_deg"]
        from scipy.optimize import brentq
        try:
            lam = brentq(f, 0.3, 1.5)
        except ValueError:
            lam = bp["lambda_focal_scale"]
        p = _scale_focals("pinhole_k5_fxfy", pp, lam)
        prior["pinhole"] = {"camera_matrix": [[p["fx"], 0, p["cx"]], [0, p["fy"], p["cy"]], [0, 0, 1]],
                            "dist_coeffs": [[p["k1"], p["k2"], p["p1"], p["p2"], p["k3"]]],
                            "note": f"A's pinhole_k5_fxfy with focal scale {lam:.5f} (same diagonal-FOV target)"}
    json.dump(prior, open(bdir / "intrinsics_prior.json", "w"), indent=1, default=float)

    fits["coverage"] = cov
    draw_qa(out, fits, sel_name, W, H)
    write_report(out, intr, prior, fits, fovs, cfoc)
    print(f"  wrote {adir / 'intrinsics.json'}, {bdir / 'intrinsics_prior.json'}, {adir / 'report.md'}, {adir / 'qa'}")


def write_report(out, intr, prior, fits, fovs, cfoc):
    sel = fits["selection"]
    sn = sel["selected_variant"]
    L = []
    a = L.append
    a("# Checkerboard intrinsics, device A (GoPro HERO9, CASN C3441325988007)\n")
    a(f"Generated {intr['created']} by `tools/checkerboard_intrinsics.py` (task T2). Lens mode S (SuperView), ZFOV 122.113.\n")
    a("## Summary\n")
    m = intr["model"]
    a(f"- **Selected model: `{sn}`** (family `{m['family']}`). Held-out RMS {m['heldout_rms_within_px']:.3f} px "
      f"(within-session whole-clip folds), {m['heldout_rms_cross_px']:.3f} px cross-session; train RMS {m['train_rms_px']:.3f} px.")
    a(f"- Best held-out variant: `{sel['best_variant']}` at {sel['best_heldout_rms_within_px']:.3f} px; within 5%: "
      + ", ".join(f"`{n}`" for n in sel["within_5pct"]) + ".")
    fv = m["fov"]
    a(f"- FOV of the selected model: horizontal {fv['horizontal_deg']:.2f} deg, vertical {fv['vertical_deg']:.2f} deg, "
      f"diagonal {fv['diagonal_deg']:.2f} deg; central focal {m['central_focal_px']['horizontal']:.1f} px (h) / "
      f"{m['central_focal_px']['vertical']:.1f} px (v).")
    mv = intr["medium_verdict"]
    a(f"- **Medium verdict: `{mv['verdict']}`.** Model diagonal {mv['model_diagonal_fov_deg']:.1f} deg vs GPMF ZFOV "
      f"{mv['gpmf_zfov_deg']} deg (in air); a flat port in water predicts {mv['expected_underwater_flat_port_diagonal_deg']:.1f} deg.")
    a(f"- Pattern: inner-corner winner {intr['pattern_size']['inner_corners_cols_rows_winner']} (cols x rows); "
      f"{intr['n_views_used']} views used, {intr['n_views_rejected_outlier']} rejected as outliers "
      f"(> {intr['outlier_threshold_px']:.2f} px). Corner source: `{intr['corner_source']}`.")
    a(f"- Robust loss: `{sel['loss']}` with f_scale {sel['f_scale_px']} px (scipy least_squares, trf). "
      "Each fit estimates the intrinsics plus a 6-dof pose for every view.\n")
    a("## Held-out selection (whole clips)\n")
    a("Held-out views keep the fitted intrinsics fixed; only their 6-dof board poses are fitted. RMS is pooled over all held-out corners.\n")
    a("| variant | family | #intr | held-out RMS within (px) | held-out RMS cross (px) | median within (px) | train RMS final (px) | diag FOV (deg) | f_h / f_v (px) |")
    a("|---|---|---|---|---|---|---|---|---|")
    for n, s in sel["variants"].items():
        tag = " (comparison only)" if s["comparison_only"] else ""
        star = " **selected**" if n == sn else ""
        a(f"| `{n}`{tag}{star} | {s['family']}{'/' + s['inner'] if s['inner'] else ''} | {s['n_intrinsics']} | "
          f"{s['heldout_rms_within_px']:.3f} | {s['heldout_rms_cross_px']:.3f} | {s['heldout_median_within_px']:.3f} | "
          f"{s['train_rms_final_px']:.3f} | {fovs[n]['diagonal_deg']:.2f} | {cfoc[n][0]:.1f} / {cfoc[n][1]:.1f} |")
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
      "degenerate (scaling fx by l and a_k by l^-k leaves the projection unchanged), so fx = fy is required there.\n")
    a("## Fold stability of the selected model\n")
    fs = intr["selection"]["fold_stability_selected"]
    keys = ["fx", "fy", "cx", "cy"]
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
    a("| **final (both sessions)** | " + " | ".join(f"{q.get(k, float('nan')):.4g}" for k in allk) + " |\n")
    a("## Coverage\n")
    cov = intr["coverage"]
    for k, r in cov["regions"].items():
        a(f"- {k}: {r['cells_covered']}/{r['cells']} cells covered ({100*r['fraction_covered']:.0f}%), {r['points']} corners")
    a(f"- extent: u {cov['extent_px']['u_min']:.0f}..{cov['extent_px']['u_max']:.0f}, v {cov['extent_px']['v_min']:.0f}..{cov['extent_px']['v_max']:.0f} px; "
      f"corners within 5% of left/right edges: {cov['points_within_5pct_of_left_right_edge']}, of top/bottom: {cov['points_within_5pct_of_top_bottom_edge']}")
    a("- warnings: " + ("; ".join(cov["warnings"]) if cov["warnings"] else "none") + "\n")
    a("## Medium and port\n")
    a(f"- Model FOV (selected): h {fv['horizontal_deg']:.2f}, v {fv['vertical_deg']:.2f}, d {fv['diagonal_deg']:.2f} deg.")
    a(f"- GPMF ZFOV {mv['gpmf_zfov_deg']} deg is the nominal in-air diagonal FOV. Snell for a flat port "
      f"(n={mv['refractive_index_assumed']}): 2*asin(sin(61.06 deg)/n) = {mv['expected_underwater_flat_port_diagonal_deg']:.1f} deg.")
    a(f"- Ratio ZFOV / model diagonal = {mv['zfov_over_model_ratio']:.3f}.")
    a("- Diagonal FOV per variant: " + ", ".join(f"`{n}` {d:.1f}" for n, d in mv["per_variant_diagonal_fov_deg"].items()) + ".")
    a("- Visual evidence: the frames show a pool (blue floor, perforated white panels, a diver's boots, "
      "suspended particles) and colour fringing at the board edges, i.e. the board was filmed underwater.\n")
    a("## Comparison with camera_params.json (3D-modelling tool, GH011326)\n")
    r = intr["camera_params_json_comparison"]
    a(f"- {r['n_views']} per-view pinhole intrinsics; median fx {r['median_fx']:.1f}, fy {r['median_fy']:.1f}, cx {r['median_cx']:.1f}, cy {r['median_cy']:.1f} "
      f"at an assumed width {r['assumed_ref_width_px']:.1f} px (2*cx; the resolution is not stored).")
    a(f"- Scaled to 2704 px: fx {r['fx_full_res']:.0f}, fy {r['fy_full_res']:.0f} (width 518 would give {r['fx_full_res_if_width_518']:.0f}).")
    a(f"- This model's central focal: {r['model_central_focal_h_px']:.0f} px (h), {r['model_central_focal_v_px']:.0f} px (v); "
      f"ratios ref/model: {r['ratio_ref_fx_over_model_fh']:.3f} (h), {r['ratio_ref_fy_over_model_fv']:.3f} (v).")
    a("- camera_params.json has no distortion, so its single focal length is an average over the frame, not the central value; it is a sanity check only.\n")
    a("## Best pinhole approximation (`pinhole` block of intrinsics.json)\n")
    pk = fits["final"]["pinhole_k5_fxfy"]
    a(f"- `pinhole_k5_fxfy` on both sessions: train RMS {pk['rms_train']:.3f} px; held-out within "
      f"{sel['variants']['pinhole_k5_fxfy']['heldout_rms_within_px']:.3f} px; FOV d {fovs['pinhole_k5_fxfy']['diagonal_deg']:.2f} deg; "
      f"fx/fy = {pk['params']['fx'] / pk['params']['fy']:.4f}.\n")
    a("## Device B prior\n")
    d = prior["derivation"]
    a(f"- `calibration_runs/intrinsics/B/intrinsics_prior.json`, label `prior_derived_from_A`, ZFOV {prior['zfov_deg']}.")
    a(f"- Method: {d['method']}")
    a(f"- A diagonal {d['A_diagonal_fov_deg']:.2f} deg -> target {d['target_diagonal_fov_deg']:.2f} deg; focal scale lambda = {d['lambda_focal_scale']:.5f}.")
    if "alternative_plain_ratio" in d:
        alt = d["alternative_plain_ratio"]
        a(f"- Alternative (plain FOV ratio, ignores refraction): target {alt['target_diagonal_fov_deg']:.2f} deg, lambda {alt['lambda_focal_scale']:.5f}.")
    a(f"- Uncertainty: {prior['uncertainty']}\n")
    a("## QA material (for T2v)\n")
    a("- `qa/contact_corners_*.jpg`: detected corners on sample views (red = first corner).")
    a("- `qa/coverage_map.png`: corner occupancy and scatter with the 15% edge bands.")
    a("- `qa/undistorted_*.jpg`: original | rectified by the selected model (red chords join the end corners of the "
      "outer board rows and columns, so the board lines should lie on them) | rectified by the pinhole approximation.")
    a("- `qa/residual_vectors_<variant>.png`, `qa/residual_field_<variant>.png`, `qa/residuals_<variant>.csv`, `qa/per_view_rms.csv`.\n")
    a("## Detection\n")
    ds = fits["detect_summary"]
    a(f"- Frame status counts: {ds['status_counts']}.")
    a(f"- Pattern probe (largest pattern found on the 2 sharpest frames per clip, sizes 4..16 x 4..16): {ds['pattern_probe_histogram']}.")
    a(f"- Grid sizes used: {intr['pattern_size']['per_view_grid_sizes_used']}.")
    a(f"- Corner-source check (OpenCV pinhole RMS): {fits['corner_source_rms']}.")
    (out / "A" / "report.md").write_text("\n".join(L) + "\n")


# ---------------------------------------------------------------------------


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["run", "stage"])
    ap.add_argument("stage_name", nargs="?", choices=["frames", "detect", "fit", "report"])
    ap.add_argument("--out", default=str(DEFAULT_OUT))
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 4) - 2))
    ap.add_argument("--k-within", type=int, default=5)
    ap.add_argument("--loss", default="soft_l1", choices=["soft_l1", "huber", "linear", "cauchy"])
    ap.add_argument("--f-scale", type=float, default=1.0)
    args = ap.parse_args(argv)
    out = Path(args.out)
    (out / "A").mkdir(parents=True, exist_ok=True)
    stages = ["frames", "detect", "fit", "report"] if args.cmd == "run" else [args.stage_name]
    for s in stages:
        t0 = time.time()
        print(f"[{s}]", flush=True)
        if s == "frames":
            stage_frames(out, args.workers)
        elif s == "detect":
            stage_detect(out, args.workers)
        elif s == "fit":
            stage_fit(out, args.workers, args.k_within, args.loss, args.f_scale)
        elif s == "report":
            stage_report(out)
        print(f"[{s}] {time.time() - t0:.1f} s", flush=True)


if __name__ == "__main__":
    main()
