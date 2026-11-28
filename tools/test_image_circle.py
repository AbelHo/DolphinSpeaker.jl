#!/usr/bin/env python3
"""Tests for tools/image_circle.py (synthetic frames only).

Run:  .venv/bin/python -I tools/test_image_circle.py      (or .venv/bin/python -I -m pytest <this file>)
"""
import importlib.util
import json
import sys
import tempfile
import unittest
from pathlib import Path

import cv2
import numpy as np

_here = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("image_circle", _here / "image_circle.py")
ic = importlib.util.module_from_spec(_spec)
sys.modules["image_circle"] = ic
_spec.loader.exec_module(ic)

W, H = 2704, 1520
TRUTH = (1347.3, 752.6, 1401.8)


def frames(width, height, circle, n=6, seed=0):
    """Random bright scenes, soft-edged (sigma ~ 12 px at full width) circular aperture, dark floor + noise."""
    rng = np.random.default_rng(seed)
    y, x = np.mgrid[0:height, 0:width].astype(np.float32)
    if circle is None:
        alpha = np.ones((height, width), np.float32)
    else:
        cx, cy, r = circle
        d = np.hypot(x - cx, y - cy) - r
        sigma = 12.0 * width / W
        alpha = 0.5 * (1 - np.tanh(d / (np.sqrt(np.pi / 2) * sigma)))
    out = []
    for _ in range(n):
        scene = cv2.resize(rng.uniform(120, 250, (6, 9)).astype(np.float32), (width, height))
        img = alpha * scene + (1 - alpha) * 25.0 + rng.normal(0, 2, (height, width))
        out.append(np.clip(img, 0, 255).astype(np.uint8))
    return np.stack(out)


def estimate(stack, **kw):
    return ic.estimate_image_circle(ic.percentile_map(stack), len(stack), **kw)   # default p99, as the CLI


def make_run(root, circle, eis, scale=0.25):
    width, height = int(W * scale), int(H * scale)
    run = root / "A" / "run"
    (root / "frames").mkdir(parents=True)
    run.mkdir(parents=True)
    records = []
    c = None if circle is None else tuple(v * scale for v in circle)
    for i, img in enumerate(frames(width, height, c)):
        cv2.imwrite(str(root / "frames" / f"f{i}.png"), img)
        records.append({"frame_file": f"frames/f{i}.png", "clip": "x"})
    records[0]["corners_sb"] = [[width / 2, height / 2]]
    (run / "detections.json").write_text(json.dumps({"summary": {"run": {"eis_mode": eis}}, "records": records}))
    intr = {"schema": "checkerboard-intrinsics/1.1", "eis_mode": eis, "resolution": {"width": width, "height": height},
            "model": {"params": {"a": 0.1234567890123456789}}, "heldout": float("nan"), "text": "µ ±"}
    (run / "intrinsics.json").write_text(json.dumps(intr, indent=1))
    return run


class ImageCircleTests(unittest.TestCase):
    def test_recovers_circle_within_1px(self):
        for truth in (TRUTH, (1365.0, 768.0, 1450.0)):
            est = estimate(frames(W, H, truth))
            self.assertTrue(est["found"], est.get("reason"))
            c = est["image_circle"]
            for got, want in zip((c["cx"], c["cy"], c["r"]), truth):
                self.assertLess(abs(got - want), 1.0, (c, truth))
            self.assertAlmostEqual(c["margin_px"], 0.01 * c["r"], places=9)
            self.assertLess(c["fit_rms_px"], 1.5)
            self.assertFalse(est["ellipse_clearly_better"])
            self.assertEqual(est["dark_pixels_inside_valid"], 0)

    def test_fraction_inside(self):
        y, x = np.mgrid[0:H, 0:W]
        for cx, cy, r in (TRUTH, (100.5, 90.0, 300.0), (1352.0, 760.0, 2000.0)):
            brute = (np.hypot(x - cx, y - cy) <= r).mean()
            self.assertAlmostEqual(ic.fraction_inside(W, H, cx, cy, r), brute, places=9)

    def test_no_dark_boundary(self):
        est = estimate(frames(676, 380, None))
        self.assertFalse(est["found"])
        self.assertIn("reason", est)

    def test_off_run_writes_only_the_new_key(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = make_run(Path(tmp), TRUTH, "Off")
            before = (run / "intrinsics.json").read_bytes()
            s = ic.process_run(run)
            self.assertTrue(s["written"])
            after = (run / "intrinsics.json").read_text()
            self.assertTrue(after.startswith(before.decode()[:-2]))     # every earlier byte is unchanged
            data = json.loads(after)
            circle = data.pop("image_circle")
            self.assertEqual(json.dumps(data, indent=1).encode(), before)
            self.assertEqual(sorted(circle), sorted(
                ["cx", "cy", "r", "margin_px", "method", "n_frames", "fit_rms_px", "fraction_of_frame_inside"]))
            self.assertEqual(circle["n_frames"], 6)
            self.assertLess(abs(circle["r"] - TRUTH[2] / 4), 1.0)
            self.assertEqual((run / "intrinsics.before_image_circle.json").read_bytes(), before)
            self.assertTrue((run / "qa" / "image_circle.jpg").is_file())
            ic.process_run(run)                        # rerun keeps the original backup
            self.assertEqual((run / "intrinsics.before_image_circle.json").read_bytes(), before)

    def test_non_off_and_dry_run_write_nothing(self):
        for eis, circle, dry in (("HS Boost", TRUTH, False), ("HS Boost", None, False), ("Off", TRUTH, True),
                                 ("Off", None, False)):
            with tempfile.TemporaryDirectory() as tmp:
                run = make_run(Path(tmp), circle, eis)
                before = (run / "intrinsics.json").read_bytes()
                s = ic.process_run(run, dry_run=dry)
                self.assertFalse(s["written"])
                self.assertEqual(s["found"], circle is not None)
                self.assertEqual((run / "intrinsics.json").read_bytes(), before)
                self.assertEqual(sorted(p.name for p in run.iterdir()), ["detections.json", "intrinsics.json"])


if __name__ == "__main__":
    unittest.main()
