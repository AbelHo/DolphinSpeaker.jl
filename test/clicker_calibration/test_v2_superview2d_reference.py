"""The committed superview2d reference (used by test_v2_lens.jl) still matches tools/checkerboard_intrinsics.py.
Run: .venv/bin/python -I -m pytest test/clicker_calibration/test_v2_superview2d_reference.py"""
import importlib.util
import json
import sys
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
# one module object per test run: process-pool workers pickle its functions by name (T30b)
ci = sys.modules.get("checkerboard_intrinsics")
if ci is None:
    spec = importlib.util.spec_from_file_location("checkerboard_intrinsics", HERE.parents[1] / "tools/checkerboard_intrinsics.py")
    ci = importlib.util.module_from_spec(spec)
    sys.modules["checkerboard_intrinsics"] = ci
    spec.loader.exec_module(ci)


def arr(values):
    return np.array([np.nan if v is None else v for v in values], float)


class SuperView2DReference(unittest.TestCase):
    def test_python_matches_committed_reference(self):
        cases = json.loads((HERE / "fixtures/superview2d_reference.json").read_text())["cases"]
        intrinsics = json.loads((HERE / "fixtures/intrinsics_superview2d_synthetic.json").read_text())
        self.assertEqual(cases["typical"]["params"], intrinsics["model"]["params"])
        for name, ref in cases.items():
            with self.subTest(name):
                xn, yn = ci.unproject("superview2d", ref["params"], arr(ref["u"]), arr(ref["v"]))
                np.testing.assert_allclose(xn, arr(ref["xn"]), rtol=0, atol=1e-9, equal_nan=True)
                np.testing.assert_allclose(yn, arr(ref["yn"]), rtol=0, atol=1e-9, equal_nan=True)
                pu, pv = ci.project("superview2d", ref["params"], arr(ref["a"]), arr(ref["b"]))
                np.testing.assert_allclose(pu, arr(ref["pu"]), rtol=1e-8, atol=1e-6, equal_nan=True)
                np.testing.assert_allclose(pv, arr(ref["pv"]), rtol=1e-8, atol=1e-6, equal_nan=True)


if __name__ == "__main__":
    unittest.main()
