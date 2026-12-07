#!/usr/bin/env python3
"""Tests for tools/checkerboard_intrinsics.py (synthetic data only; no video access).

Run:  .venv/bin/python -I tools/test_checkerboard_intrinsics.py      (or .venv/bin/python -I -m pytest <this file>)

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
# one module object per test run: process-pool workers pickle its functions by name (T30b)
ci = sys.modules.get("checkerboard_intrinsics")
if ci is None:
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
    "superview2d_pinhole": {"inner_family": "pinhole",
                            "inner": {"fx": 1150.0, "fy": 1150.0, "cx": 1013.0, "cy": 761.0, "k1": -0.05, "k2": 0.01},
                            "sensor_width_px": WS, "output_width_px": float(W), "output_height_px": float(H),
                            "remap_coeffs": [0.80, 0.16], "remap_y2_coeff": 0.04, "vremap_coeffs": [-0.06, 0.01]},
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

    def test_superview2d(self):
        self._check("superview2d", GT["superview2d_pinhole"])

    def test_superview2d_reduces_to_superview(self):
        """b3 = b5 = c = 0 gives exactly the contract superview family."""
        p2 = dict(GT["superview2d_pinhole"], remap_y2_coeff=0.0, vremap_coeffs=[0.0, 0.0])
        p1 = {k: p2[k] for k in ("inner_family", "inner", "sensor_width_px", "output_width_px", "remap_coeffs")}
        xn = np.linspace(-0.7, 0.7, 41); yn = np.linspace(-0.4, 0.4, 41)
        u1, v1 = ci.project("superview", p1, xn, yn)
        u2, v2 = ci.project("superview2d", p2, xn, yn)
        self.assertLess(float(np.max(np.abs(u1 - u2))), 1e-9)
        self.assertLess(float(np.max(np.abs(v1 - v2))), 1e-9)

    def test_superview2d_invalid(self):
        p = dict(GT["superview2d_pinhole"], vremap_coeffs=[-0.6, 0.0])  # dv/dty <= 0 beyond |ty| ~ 0.75
        u, v = ci.project("superview2d", p, np.array([0.0]), np.array([0.7]))
        self.assertTrue(np.isnan(u[0]) and np.isnan(v[0]))
        xn, yn = ci.unproject("superview2d", p, np.array([1350.0]), np.array([-400.0]))
        self.assertTrue(np.isnan(xn[0]) and np.isnan(yn[0]))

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

    def test_superview2d_pinhole(self):
        self._recover("superview2d_pinhole", a_tol=0.02)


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

    def test_slug_and_calf_remap(self):
        self.assertEqual(ci.slug("HS Boost"), "hs_boost")
        self.assertEqual(ci.slug("HS EIS"), "hs_eis")
        self.assertEqual(ci.slug("N"), "n")
        old = os.environ.get("CALF_ROOT")
        try:
            os.environ["CALF_ROOT"] = "/media/spin/anas2/data/calf"
            self.assertEqual(ci.remap_calf_path("/media/spin/anas/data/calf/Calibration/x.MP4"),
                             "/media/spin/anas2/data/calf/Calibration/x.MP4")
            self.assertEqual(ci.remap_calf_path("/elsewhere/x.MP4"), "/elsewhere/x.MP4")
        finally:
            if old is None:
                os.environ.pop("CALF_ROOT", None)
            else:
                os.environ["CALF_ROOT"] = old

    def test_clip_list_and_context(self):
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "clips.csv"
            p.write_text("device,path,session,duration_s,ZFOV,CASN,EISA\n"
                         "A,/x/Off/GH012101.MP4,s1,10,148.277,C1,N\n"
                         "A,/x/Off/GH012102.MP4,s1,12,148.277,C1,N\n"
                         "A,/x/Boost/GH012087.MP4,s2,9,122.113,C1,HS Boost\n"
                         "B,/x/B/GH010001.MP4,s3,9,138.034,C2,N\n")
            clips = ci.read_clip_list(p, device="A", eis_mode="N")
            self.assertEqual([c["clip"] for c in clips], ["GH012101", "GH012102"])
            ctx = ci.RunContext(Path(d), "A", "N", clips, tag=None, square_mm=None)
            self.assertEqual(ctx.run_dir, Path(d) / "A" / "n")
            self.assertAlmostEqual(ctx.zfov, 148.277)
            self.assertEqual(ctx.casn, "C1")
            ctx2 = ci.RunContext(Path(d), "A", "HS Boost", clips, tag="2025-09")
            self.assertEqual(ctx2.run_dir.name, "hs_boost__2025-09")

    def test_folds_loco_and_cross(self):
        views = [{"clip": f"c{i}", "session": "s1"} for i in range(5)] + \
                [{"clip": f"d{i}", "session": "s2"} for i in range(12)]
        folds = ci.make_folds(views, k_within=4)
        within_s1 = [f for f in folds if f["kind"] == "within" and f["session"] == "s1"]
        within_s2 = [f for f in folds if f["kind"] == "within" and f["session"] == "s2"]
        self.assertEqual(len(within_s1), 5)               # leave-one-clip-out (<= 8 clips)
        self.assertTrue(all(len(f["test_clips"]) == 1 for f in within_s1))
        self.assertEqual(len(within_s2), 4)               # K folds of whole clips
        self.assertEqual(len([f for f in folds if f["kind"] == "cross"]), 2)
        for f in folds:                                   # no clip in both train and test
            self.assertFalse({v["clip"] for v in f["train"]} & {v["clip"] for v in f["test"]})


class GenericModel(unittest.TestCase):
    def test_generic_central_fits_superview_and_inits_family(self):
        """The model-free central camera explains SuperView data to noise level, and a family
        initialised from its rays starts close to the truth."""
        name = "superview_pinhole_a2"
        p_true = GT[name]
        views, _ = synthetic_views(name, p_true, n_views=40, noise=0.15, seed=5)
        vd = [{"obj": o, "img": i} for o, i in views]
        gen = ci.fit_generic_central(vd, D=5, fg=1500.0, max_nfev=300)
        # residual is ray angle x 1500 (about 1.2x pixels here); noise alone gives a median ~0.2
        self.assertLess(gen["median_err"], 0.5, f"generic median {gen['median_err']:.3f}")
        x0, match = ci.initial_intrinsics_generic(name, gen, vd)
        self.assertLess(match, 2.0, f"init match RMS {match:.3f}")
        fit = ci.fit_variant(name, vd, {"x0": x0}, None)
        self.assertLess(fit["rms_train"], 0.3, f"BA from generic init: RMS {fit['rms_train']:.3f}")
        self.assertLess(abs(fit["params"]["inner"]["fx"] / p_true["inner"]["fx"] - 1), 0.01)


if __name__ == "__main__":
    unittest.main(verbosity=2)


class IsolatedDetectionOption(unittest.TestCase):
    """Optional reproducible board detection: one fresh worker process per frame (off by default)."""

    def test_default_is_one_process_per_frame(self):
        import checkerboard_intrinsics as ci
        old = os.environ.pop(ci.ISOLATED_ENV, None)
        try:
            self.assertTrue(ci._isolated())
            with ci._board_pool(1) as ex:
                self.assertEqual(getattr(ex, "_max_tasks_per_child", None), 1)
        finally:
            if old is not None:
                os.environ[ci.ISOLATED_ENV] = old

    def test_shared_pool_still_available(self):
        import checkerboard_intrinsics as ci
        os.environ[ci.ISOLATED_ENV] = "0"
        try:
            self.assertFalse(ci._isolated())
            with ci._board_pool(1) as ex:
                self.assertIsNone(getattr(ex, "_max_tasks_per_child", None))
        finally:
            os.environ.pop(ci.ISOLATED_ENV, None)

    def test_env_turns_on_one_process_per_frame(self):
        import checkerboard_intrinsics as ci
        os.environ[ci.ISOLATED_ENV] = "1"
        try:
            self.assertTrue(ci._isolated())
            with ci._board_pool(1) as ex:
                self.assertEqual(getattr(ex, "_max_tasks_per_child", None), 1)
        finally:
            os.environ.pop(ci.ISOLATED_ENV, None)


# ---------------------------------------------------------------------------
# T30: dense scan, partial boards, the coverage picker, crash-tolerant pools
# ---------------------------------------------------------------------------

def board_picture(size, dst_quad, squares=(10, 7), cell=60, margin=60, blur=0.0):
    """A gray picture with a checkerboard of `squares` (cols, rows) warped onto dst_quad (4 x 2: the corners of the
    board's printed area, clockwise from top-left; points may lie outside the picture, so the board is cut by its
    edge). Returns (picture, the true inner corners in picture px as (rows-1) x (cols-1) x 2)."""
    import cv2
    sc, sr = squares
    bw, bh = sc * cell + 2 * margin, sr * cell + 2 * margin
    b = np.full((bh, bw), 235, np.uint8)
    for r in range(sr):
        for c in range(sc):
            if (r + c) % 2 == 0:
                b[margin + r * cell:margin + (r + 1) * cell, margin + c * cell:margin + (c + 1) * cell] = 25
    src = np.float32([[0, 0], [bw, 0], [bw, bh], [0, bh]])
    Hm = cv2.getPerspectiveTransform(src, np.float32(dst_quad))
    img = cv2.warpPerspective(b, Hm, size, flags=cv2.INTER_AREA, borderValue=120)
    if blur:
        img = cv2.GaussianBlur(img, (0, 0), blur)
    jj, ii = np.meshgrid(np.arange(1, sc), np.arange(1, sr))
    pts = np.column_stack([margin + jj.ravel() * cell, margin + ii.ravel() * cell, np.ones(jj.size)])
    q = pts @ Hm.T
    return img, (q[:, :2] / q[:, 2:]).reshape(sr - 1, sc - 1, 2)


def _visible(gt, size, m=0):
    w, h = size
    return int(((gt[..., 0] > m) & (gt[..., 0] < w - 1 - m) & (gt[..., 1] > m) & (gt[..., 1] < h - 1 - m)).sum())


class PartialBoards(unittest.TestCase):
    """A board cut by the picture edge counts with the corners that are visible (scan and full-size detection)."""
    SIZE = (1800, 1000)

    def test_scan_finds_a_board_cut_by_the_right_edge(self):
        img, gt = board_picture(self.SIZE, [[1150, 250], [1950, 230], [1960, 760], [1140, 740]])
        self.assertLess(_visible(gt, self.SIZE), 54)
        sw, sh = ci.scan_size_2(*self.SIZE)
        import cv2
        r = ci.scan_frame_2(cv2.resize(img, (sw, sh), interpolation=cv2.INTER_AREA), *self.SIZE, pattern=(9, 6))
        self.assertEqual(r["st"], "ok", r)
        self.assertGreaterEqual(r["rows"] * r["cols"], 24)
        self.assertLessEqual(r["rows"] * r["cols"], _visible(gt, self.SIZE))
        self.assertGreater(r["bbox"][2], 0.9 * self.SIZE[0])          # it reaches the right edge
        nx = ci.SCAN_GRID_2[0]
        self.assertTrue(any(c % nx == nx - 1 for c in r["cells"]))  # the right-most coverage column is covered

    def test_full_board_and_oversize(self):
        img, gt = board_picture(self.SIZE, [[500, 250], [1300, 260], [1290, 760], [510, 750]])
        sw, sh = ci.scan_size_2(*self.SIZE)
        import cv2
        gs = cv2.resize(img, (sw, sh), interpolation=cv2.INTER_AREA)
        r = ci.scan_frame_2(gs, *self.SIZE, pattern=(9, 6))
        self.assertEqual((r["st"], r["rows"] * r["cols"]), ("ok", 54))
        self.assertEqual(ci.scan_frame_2(gs, *self.SIZE, pattern=(7, 5))["st"], "oversize")
        self.assertEqual(ci.scan_frame_2(np.full((sh, sw), 128, np.uint8), *self.SIZE)["st"], "not_found")

    def test_full_size_detection_keeps_every_visible_corner(self):
        import cv2
        import tempfile
        img, gt = board_picture(self.SIZE, [[-330, 300], [470, 290], [480, 800], [-320, 810]])  # cut by the left edge
        n_vis = _visible(gt, self.SIZE)
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "f.png"
            cv2.imwrite(str(p), img)
            ladder = ci.pattern_ladder((9, 6), 4, 3)
            old = ci._detect_task((p, ladder, 11))
            new = ci._detect_task_2((p, ladder, 11))
        self.assertTrue(new["ok"], new)
        self.assertGreaterEqual(new["rows"] * new["cols"], old["rows"] * old["cols"] if old["ok"] else 12)
        self.assertLessEqual(new["rows"] * new["cols"], n_vis)
        # every detected corner is a true corner (sub-pixel)
        c = np.array(new["corners_sb"])
        d = np.min(np.linalg.norm(c[:, None, :] - gt.reshape(1, -1, 2), axis=2), axis=1)
        self.assertLess(float(np.max(d)), 1.0)


def _cand(desc, cells, edge=8.0, order=0, st="ok"):
    return {"st": st, "edge": edge, "desc": list(desc), "cells": list(cells), "order": (0, order)}


class Picker(unittest.TestCase):
    """pick_views_2: duplicates out, rarely covered cells first, blur and cap respected."""

    def test_duplicates_are_dropped_and_edges_come_first(self):
        centre = [0.5, 0.5, 0.3, 0.2, 1.0, 0.0]
        cands = [_cand(centre, [60, 61, 76, 77], order=i) for i in range(20)]                 # one pose, 20 times
        cands += [_cand([0.95, 0.9, 0.2, 0.2, 1.0, 0.0], [143, 142, 127], order=100)]          # bottom-right corner
        cands += [_cand([0.5, 0.5, 0.31, 0.2, 1.0, 0.0], [60, 61], order=101, edge=30.0)]      # blurred
        picks = ci.pick_views_2(cands, 1600, 900, max_views=10)
        self.assertEqual(len(picks), 2)
        self.assertEqual(picks[0]["order"], (0, 0))
        self.assertEqual(sum(c.get("pick") == "near_duplicate" for c in cands), 19)
        self.assertEqual(cands[-1]["pick"], "blurred")
        self.assertEqual(cands[-2]["pick"], "picked")

    def test_cap_and_rare_cells_first(self):
        rng = np.random.default_rng(0)
        cands = []
        for i in range(60):          # distinct poses in the centre
            cands.append(_cand([0.4 + 0.2 * rng.random(), 0.4 + 0.2 * rng.random(), 0.2 + 0.2 * rng.random(), 0, 1, 0],
                               [60, 61, 62, 76, 77, 78], order=i))
        cands.append(_cand([0.02, 0.05, 0.2, 0, 1, 0], [0, 1, 16, 17], order=999))   # the only top-left view, last in order
        picks = ci.pick_views_2(cands, 1600, 900, max_views=5)
        self.assertEqual(len(picks), 5)
        self.assertIn((0, 999), [p["order"] for p in picks[:2]])
        self.assertEqual(sum(c.get("pick") == "picked" for c in cands), 5)
        self.assertTrue(any(c.get("pick") == "cap" for c in cands))

    def test_no_board_gives_no_pick(self):
        self.assertEqual(ci.pick_views_2([_cand([0] * 6, [], st="not_found")], 100, 100), [])


def _die_once(arg):
    marker, value = arg
    if not os.path.exists(marker):
        open(marker, "w").close()
        os.kill(os.getpid(), 9)
    return value * 2


def _die_always(value):
    if value == 3:
        os.kill(os.getpid(), 9)
    return value * 2


class CrashTolerantPool(unittest.TestCase):
    """A worker that dies (2026-12-03: a CPU fault inside OpenCV) costs a retry, not the whole check."""

    def test_retry_after_a_dead_worker_and_error_log(self):
        import tempfile
        with tempfile.TemporaryDirectory() as td:
            log = Path(td) / "error.log"
            old = os.environ.get("CLICKER_ERROR_LOG")
            os.environ["CLICKER_ERROR_LOG"] = str(log)
            try:
                res = ci.robust_map_2(_die_once, [(str(Path(td) / "m"), v) for v in range(6)], 2, isolated=False)
                self.assertEqual(res, [0, 2, 4, 6, 8, 10])
                res2 = ci.robust_map_2(_die_always, list(range(5)), 2, isolated=False, retries=1)
                self.assertEqual(res2, [0, 2, 4, None, 8])
            finally:
                if old is None:
                    os.environ.pop("CLICKER_ERROR_LOG", None)
                else:
                    os.environ["CLICKER_ERROR_LOG"] = old
            import json
            recs = [json.loads(x) for x in log.read_text().splitlines()]
            self.assertGreaterEqual(len(recs), 3)
            self.assertEqual(recs[0]["exception_type"], "BrokenProcessPool")
            self.assertIn("unfinished", recs[0]["context"])


class ScanVideo(unittest.TestCase):
    """stage_scan_2 + stage_detect_2 on a small synthetic video: exact frame numbers, picks, the run's records."""

    def test_scan_pick_extract_detect(self):
        import shutil
        import subprocess
        import tempfile
        import json
        import cv2
        if not shutil.which("ffmpeg"):
            self.skipTest("ffmpeg missing")
        size = (1200, 680)
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            frames = td / "src"
            frames.mkdir()
            quads = []
            for k in range(24):                 # the board moves left to right; frames 12..14 hold still (duplicates)
                x = -250 + 60 * min(k, 12) + 60 * max(0, k - 14)
                quad = [[x, 180], [x + 560, 170], [x + 570, 520], [x - 10, 530]]
                quads.append(quad)
                img, _ = board_picture(size, quad, cell=42, margin=42)
                cv2.putText(img, str(k), (10, 660), 0, 1.2, 255, 3)
                cv2.imwrite(str(frames / f"{k:03d}.png"), img)
            video = td / "clip.mp4"
            subprocess.run(["ffmpeg", "-nostdin", "-loglevel", "error", "-framerate", "30", "-i", str(frames / "%03d.png"),
                            "-c:v", "libx264", "-qp", "0", "-pix_fmt", "yuv420p", "-g", "6", str(video)], check=True)
            clips = [{"device": "T", "path": str(video), "clip": "clip", "session": "s", "duration_s": 0.8,
                      "VFOV": "", "ZFOV": None, "CASN": "", "LINF": "", "EISA": "Off"}]
            ctx = ci.RunContext(td / "out", "T", "Off", clips)
            ctx.run_dir.mkdir(parents=True)
            ctx.scan_step = 1
            seg = ci.SCAN_SEGMENT_2
            ci.SCAN_SEGMENT_2 = 10              # three segments, the later ones start with a seek
            try:
                s = ci.stage_scan_2(ctx, 2, pattern=(9, 6))
            finally:
                ci.SCAN_SEGMENT_2 = seg
            self.assertEqual(s["frames_scanned"], 24)
            self.assertEqual(sorted(f["n"] for f in s["frames"]), list(range(24)))
            self.assertGreater(len(s["picks"]), 3)
            self.assertGreater(s["counts"].get("near_duplicate", 0), 0)
            # an extracted pick is exactly frame n of the video
            p = s["picks"][0]
            got = cv2.imread(str(ctx.out / p["frame_file"]), cv2.IMREAD_GRAYSCALE).astype(int)
            src = cv2.imread(str(frames / f"{p['n']:03d}.png"), cv2.IMREAD_GRAYSCALE).astype(int)
            self.assertLess(float(np.abs(got - src).mean()), 2.0)
            d = ci.stage_detect_2(ctx, 2, pattern=(9, 6))
            self.assertGreater(d["status_counts"].get("detected", 0), 3)
            views, _ = ci.load_views(ctx, max_per_clip=ci.max_per_clip(ctx))
            self.assertEqual(len(views), d["status_counts"]["detected"])
            self.assertEqual(ci.max_per_clip(ctx), 10 ** 9)
            self.assertEqual(json.load(open(ctx.run_dir / "detections.json"))["summary"]["scan"]["step"], 1)


class ScanBoardSize(unittest.TestCase):
    def test_a_few_overgrown_grids_do_not_set_the_board_size(self):
        cands = [{"st": "ok", "rows": 6, "cols": 9}] * 300 + [{"st": "ok", "rows": 6, "cols": 8}] * 80 + \
                [{"st": "ok", "rows": 7, "cols": 9}] * 4 + [{"st": "ok", "rows": 5, "cols": 10}] * 2 + [{"st": "not_found"}] * 50
        self.assertEqual(ci.scan_board_size_2(cands), [9, 6])
        self.assertEqual(ci.scan_board_size_2([{"st": "ok", "rows": 4, "cols": 6}] * 3), [6, 4])
        self.assertIsNone(ci.scan_board_size_2([{"st": "ok", "rows": 4, "cols": 6}]))
