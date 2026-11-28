#!/usr/bin/env python3
"""Tests for tools/checkerboard_intrinsics.py (synthetic data only; no video access).

Run:  python3 -I tools/test_checkerboard_intrinsics.py      (or python3 -I -m pytest <this file>)

* project/unproject round trips for every family, error < 1e-6 px;
* synthetic boards projected through pinhole, fisheye and SuperView models with known
  parameters and 0.15 px noise; the bundle adjustment recovers the parameters.
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import importlib.util
import math
import sys
import unittest
from pathlib import Path

import numpy as np

_here = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("checkerboard_intrinsics", _here / "checkerboard_intrinsics.py")
ci = importlib.util.module_from_spec(_spec)
sys.modules["checkerboard_intrinsics"] = ci
_spec.loader.exec_module(ci)

W, H = ci.W_DEFAULT, ci.H_DEFAULT
WS = 4.0 / 3.0 * H

GT = {
    "pinhole_k5_fxfy": {"fx": 1480.0, "fy": 1470.0, "cx": 1360.0, "cy": 750.0,
                        "k1": -0.12, "k2": 0.05, "p1": 0.0008, "p2": -0.0006, "k3": -0.01},
    "pinhole_k5": {"fx": 1480.0, "fy": 1480.0, "cx": 1345.0, "cy": 765.0,
                   "k1": 0.08, "k2": -0.03, "p1": 0.0005, "p2": 0.0004, "k3": 0.005},
    "fisheye_k4": {"fx": 1450.0, "fy": 1450.0, "cx": 1350.0, "cy": 762.0,
                   "k1": 0.05, "k2": -0.02, "k3": 0.01, "k4": -0.002},
    "superview_pinhole_a2": {"inner_family": "pinhole",
                             "inner": {"fx": 1150.0, "fy": 1150.0, "cx": 1010.0, "cy": 758.0, "k1": -0.06, "k2": 0.015},
                             "sensor_width_px": WS, "output_width_px": float(W), "remap_coeffs": [0.82, 0.18]},
    "superview_pinhole_a3": {"inner_family": "pinhole",
                             "inner": {"fx": 1150.0, "fy": 1150.0, "cx": 1016.0, "cy": 762.0, "k1": -0.05, "k2": 0.01},
                             "sensor_width_px": WS, "output_width_px": float(W), "remap_coeffs": [0.80, 0.15, 0.05]},
    "superview_fisheye_a2": {"inner_family": "fisheye",
                             "inner": {"fx": 1120.0, "fy": 1120.0, "cx": 1012.0, "cy": 760.0,
                                       "k1": 0.04, "k2": -0.01, "k3": 0.0, "k4": 0.0},
                             "sensor_width_px": WS, "output_width_px": float(W), "remap_coeffs": [0.84, 0.16]},
}


def family(name):
    return ci.VARIANTS[name][0]


def synthetic_views(name, params, n_views=40, noise=0.15, seed=1, rows=6, cols=9):
    """Boards (unit squares) at random poses covering the frame, in OpenCV pose convention."""
    rng = np.random.default_rng(seed)
    fam = family(name)
    jj, ii = np.meshgrid(np.arange(cols), np.arange(rows))
    obj = np.column_stack([jj.ravel(), ii.ravel(), np.zeros(rows * cols)]).astype(float)
    obj_c = obj - obj.mean(axis=0)
    views, poses = [], []
    tries = 0
    while len(views) < n_views and tries < 5000:
        tries += 1
        u0, v0 = rng.uniform(0.08 * W, 0.92 * W), rng.uniform(0.08 * H, 0.92 * H)
        xn, yn = ci.unproject(fam, params, np.array([u0]), np.array([v0]))
        if not np.isfinite(xn[0]):
            continue
        d = np.array([xn[0], -yn[0], 1.0])  # OpenCV frame (y down)
        d /= np.linalg.norm(d)
        dist = rng.uniform(9.0, 16.0)
        rvec = rng.normal(0, 0.45, 3)
        R = ci.rodrigues_batch(rvec[None])[0]
        t = d * dist - R @ obj_c.mean(axis=0) * 0
        # pose maps board coords (centred) to camera: X = R (obj - centre) + t
        tvec = t - R @ obj.mean(axis=0)
        pose = np.concatenate([rvec, tvec])
        xn2, yn2, z = ci.board_to_normalized(pose[None], obj, np.zeros(len(obj), int))
        if np.any(z <= 0.5):
            continue
        u, v = ci.project(fam, params, xn2, yn2)
        if not (np.all(np.isfinite(u)) and np.all((u > 2) & (u < W - 3) & (v > 2) & (v < H - 3))):
            continue
        img = np.column_stack([u, v]) + rng.normal(0, noise, (len(u), 2))
        views.append((obj.copy(), img))
        poses.append(pose)
    assert len(views) == n_views, f"only {len(views)} synthetic views"
    return views, np.array(poses)


def perturb(name, params, rng):
    v = ci.params_to_vec(name, params)
    names = ci.variant_names(name)
    out = v.copy()
    for i, n in enumerate(names):
        if n in ("f", "fx", "fy"):
            out[i] *= 1 + rng.uniform(-0.03, 0.03)
        elif n in ("cx", "cy"):
            out[i] += rng.uniform(-15, 15)
        elif n.startswith("a"):
            out[i] += rng.uniform(-0.03, 0.03)
        else:
            out[i] = 0.5 * out[i]
    return out


def map_error(name, p_true, p_fit, obs=None, n=81, near_px=60.0):
    """(RMS, max) pixel discrepancy between two models (rays from p_true) over the image grid
    points that lie within near_px of an observed corner (the supported region)."""
    fam = family(name)
    uu, vv = np.meshgrid(np.linspace(0, W - 1, n), np.linspace(0, H - 1, 45))
    xn, yn = ci.unproject(fam, p_true, uu.ravel(), vv.ravel())
    ok = np.isfinite(xn)
    if obs is not None:
        g = np.column_stack([uu.ravel(), vv.ravel()])
        dmin = np.full(len(g), np.inf)
        for k in range(0, len(obs), 500):
            d = np.linalg.norm(g[:, None, :] - obs[None, k:k + 500, :], axis=2).min(axis=1)
            dmin = np.minimum(dmin, d)
        ok &= dmin < near_px
    u, v = ci.project(fam, p_fit, xn[ok], yn[ok])
    e = np.hypot(u - uu.ravel()[ok], v - vv.ravel()[ok])
    return float(np.sqrt(np.nanmean(e * e))), float(np.nanmax(e))


class RoundTrip(unittest.TestCase):
    def _check(self, fam, params):
        uu, vv = np.meshgrid(np.linspace(0, W - 1, 61), np.linspace(0, H - 1, 35))
        u, v = uu.ravel(), vv.ravel()
        xn, yn = ci.unproject(fam, params, u, v)
        ok = np.isfinite(xn) & np.isfinite(yn)
        self.assertGreater(ok.mean(), 0.99, f"{fam}: too many invalid unprojections")
        u2, v2 = ci.project(fam, params, xn[ok], yn[ok])
        err = np.hypot(u2 - u[ok], v2 - v[ok])
        self.assertLess(float(err.max()), 1e-6, f"{fam}: pixel round trip {err.max():.3e}")
        # normalized -> pixel -> normalized
        rng = np.random.default_rng(0)
        xs, ys = xn[ok][rng.choice(ok.sum(), 300)], yn[ok][rng.choice(ok.sum(), 300)]
        pu, pv = ci.project(fam, params, xs, ys)
        good = np.isfinite(pu)
        x3, y3 = ci.unproject(fam, params, pu[good], pv[good])
        u3, v3 = ci.project(fam, params, x3, y3)
        self.assertLess(float(np.nanmax(np.hypot(u3 - pu[good], v3 - pv[good]))), 1e-6)

    def test_pinhole(self):
        self._check("pinhole", GT["pinhole_k5_fxfy"])
        self._check("pinhole", GT["pinhole_k5"])

    def test_fisheye(self):
        self._check("fisheye", GT["fisheye_k4"])

    def test_superview(self):
        for n in ("superview_pinhole_a2", "superview_pinhole_a3", "superview_fisheye_a2"):
            self._check("superview", GT[n])

    def test_superview_translation_property(self):
        """a = [Ws/W] is the inner model with cx shifted by (W-1)/2 - (Ws-1)/2 (contract property)."""
        inner = {"fx": 1100.0, "fy": 1100.0, "cx": 1000.0, "cy": 760.0, "k1": -0.03, "k2": 0.01}
        p = {"inner_family": "pinhole", "inner": inner, "sensor_width_px": WS, "output_width_px": float(W),
             "remap_coeffs": [WS / W]}
        xn = np.linspace(-0.6, 0.6, 50); yn = np.linspace(-0.4, 0.3, 50)
        u, v = ci.project("superview", p, xn, yn)
        shifted = dict(inner, cx=inner["cx"] + (W - 1) / 2 - (WS - 1) / 2)
        u2, v2 = ci.project("pinhole", shifted, xn, yn)
        self.assertLess(float(np.max(np.abs(u - u2))), 1e-9)
        self.assertLess(float(np.max(np.abs(v - v2))), 1e-9)

    def test_y_up_convention(self):
        """A point above the axis (yn > 0) lands above the principal point (smaller row)."""
        for n in ("pinhole_k5", "fisheye_k4", "superview_pinhole_a2"):
            p = GT[n]
            u, v = ci.project(family(n), p, np.array([0.0]), np.array([0.2]))
            cy = p["inner"]["cy"] if "inner" in p else p["cy"]
            self.assertLess(v[0], cy)

    def test_invalid_returns_nan(self):
        p = dict(GT["superview_pinhole_a2"], remap_coeffs=[0.9, -0.5])  # dt/ds <= 0 beyond s ~ 0.77
        u, v = ci.project("superview", p, np.array([1.5]), np.array([0.0]))
        self.assertTrue(np.isnan(u[0]) and np.isnan(v[0]))
        xn, yn = ci.unproject("superview", p, np.array([W + 2000.0]), np.array([700.0]))
        self.assertTrue(np.isnan(xn[0]) and np.isnan(yn[0]))
        pf = dict(GT["fisheye_k4"], k1=-0.6, k2=0.0, k3=0.0, k4=0.0)  # dtheta_d/dtheta <= 0 at theta ~ 0.75
        u, v = ci.project("fisheye", pf, np.array([2.0]), np.array([0.0]))
        self.assertTrue(np.isnan(u[0]))

    def test_opencv_agreement(self):
        """Pinhole and fisheye match OpenCV's projectPoints (after the y-up conversion)."""
        import cv2
        rng = np.random.default_rng(3)
        Xcv = np.column_stack([rng.uniform(-0.6, 0.6, 100), rng.uniform(-0.4, 0.4, 100), np.ones(100)])
        p = GT["pinhole_k5_fxfy"]
        K = np.array([[p["fx"], 0, p["cx"]], [0, p["fy"], p["cy"]], [0, 0, 1]])
        D = np.array([p["k1"], p["k2"], p["p1"], p["p2"], p["k3"]])
        uv, _ = cv2.projectPoints(Xcv, np.zeros(3), np.zeros(3), K, D)
        u, v = ci.project("pinhole", p, Xcv[:, 0], -Xcv[:, 1])
        self.assertLess(float(np.max(np.abs(uv[:, 0, 0] - u))), 1e-6)
        self.assertLess(float(np.max(np.abs(uv[:, 0, 1] - v))), 1e-6)
        p = GT["fisheye_k4"]
        K = np.array([[p["fx"], 0, p["cx"]], [0, p["fy"], p["cy"]], [0, 0, 1]])
        D = np.array([p["k1"], p["k2"], p["k3"], p["k4"]])
        uv, _ = cv2.fisheye.projectPoints(Xcv.reshape(-1, 1, 3), np.zeros(3), np.zeros(3), K, D)
        u, v = ci.project("fisheye", p, Xcv[:, 0], -Xcv[:, 1])
        self.assertLess(float(np.max(np.abs(uv[:, 0, 0] - u))), 1e-6)
        self.assertLess(float(np.max(np.abs(uv[:, 0, 1] - v))), 1e-6)


class Recovery(unittest.TestCase):
    def _recover(self, name, f_tol=0.004, c_tol=3.0, a_tol=0.01, map_rms_tol=0.35, map_max_tol=1.0, seed=2):
        p_true = GT[name]
        views, poses_true = synthetic_views(name, p_true, n_views=100, seed=seed)
        obj, img, vid = ci.stack_views(views)
        rng = np.random.default_rng(seed + 10)
        x0 = perturb(name, p_true, rng)
        poses0 = ci.init_poses(name, x0, views)
        _, poses0, _, _ = ci.bundle_adjust(name, x0, poses0, obj, img, vid, fix_intr=True, max_nfev=50)
        intr, poses, r, res = ci.bundle_adjust(name, x0, poses0, obj, img, vid)
        p_fit = ci.vec_to_params(name, intr)
        rms = float(np.sqrt(np.mean(np.sum(r * r, 1))))
        self.assertLess(rms, 0.3, f"{name}: train RMS {rms:.3f}")
        t, f = ci.params_to_vec(name, p_true), intr
        for i, n in enumerate(ci.variant_names(name)):
            if n in ("f", "fx", "fy"):
                self.assertLess(abs(f[i] / t[i] - 1), f_tol, f"{name}.{n}: {f[i]:.2f} vs {t[i]:.2f}")
            elif n in ("cx", "cy"):
                self.assertLess(abs(f[i] - t[i]), c_tol, f"{name}.{n}: {f[i]:.2f} vs {t[i]:.2f}")
            elif n.startswith("a"):
                self.assertLess(abs(f[i] - t[i]), a_tol, f"{name}.{n}: {f[i]:.4f} vs {t[i]:.4f}")
        # compared only where the synthetic boards put corners (no extrapolation)
        e_rms, e_max = map_error(name, p_true, p_fit, obs=img)
        self.assertLess(e_rms, map_rms_tol, f"{name}: RMS map discrepancy {e_rms:.3f} px")
        self.assertLess(e_max, map_max_tol, f"{name}: max map discrepancy {e_max:.3f} px")
        # held-out evaluation path on fresh views
        test_views, _ = synthetic_views(name, p_true, n_views=8, seed=seed + 100)
        ev = ci.evaluate_heldout(name, intr, [{"obj": o, "img": i} for o, i in test_views])
        self.assertLess(ev["rms"], 0.3, f"{name}: held-out RMS {ev['rms']:.3f}")

    def test_pinhole_fxfy(self):
        self._recover("pinhole_k5_fxfy")

    def test_pinhole_eq(self):
        self._recover("pinhole_k5")

    def test_fisheye(self):
        self._recover("fisheye_k4")

    def test_superview_pinhole_a2(self):
        self._recover("superview_pinhole_a2")

    def test_superview_pinhole_a3(self):
        self._recover("superview_pinhole_a3", a_tol=0.03)

    def test_superview_fisheye_a2(self):
        self._recover("superview_fisheye_a2")


class Helpers(unittest.TestCase):
    def test_vec_roundtrip(self):
        for n, p in GT.items():
            v = ci.params_to_vec(n, p)
            p2 = ci.vec_to_params(n, v)
            v2 = ci.params_to_vec(n, p2)
            np.testing.assert_allclose(v, v2)

    def test_fov_pinhole_no_distortion(self):
        p = {"fx": 1000.0, "fy": 1000.0, "cx": (W - 1) / 2, "cy": (H - 1) / 2,
             "k1": 0, "k2": 0, "p1": 0, "p2": 0, "k3": 0}
        f = ci.model_fov("pinhole", p, W, H)
        self.assertAlmostEqual(f["horizontal_deg"], 2 * math.degrees(math.atan((W - 1) / 2 / 1000)), places=6)
        self.assertAlmostEqual(f["diagonal_deg"],
                               2 * math.degrees(math.atan(math.hypot((W - 1) / 2, (H - 1) / 2) / 1000)), places=6)

    def test_grid_regularity(self):
        jj, ii = np.meshgrid(np.arange(9) * 50.0, np.arange(6) * 50.0)
        g = np.dstack([jj, ii])
        self.assertLess(ci.grid_regularity(g), 1e-9)
        g2 = g.copy(); g2[3, 4] += 40
        self.assertGreater(ci.grid_regularity(g2), 0.35)

    def test_coverage_regions(self):
        pts = np.array([[5, 5], [W - 5, H - 5], [W / 2, H / 2], [5, H / 2]], float)
        cov = ci.coverage([{"img": pts}], W, H)
        self.assertEqual(cov["regions"]["corner"]["cells_covered"], 2)
        self.assertEqual(cov["regions"]["left_right_edge"]["cells_covered"], 1)
        self.assertEqual(cov["regions"]["central"]["cells_covered"], 1)


if __name__ == "__main__":
    unittest.main(verbosity=2)
