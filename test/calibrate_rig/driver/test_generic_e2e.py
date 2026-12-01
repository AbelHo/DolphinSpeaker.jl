"""T29 synthetic end to end through the driver (generic_e2e.py): three non-GoPro / non-D3 rigs must reach 'fitted', be
selected at runtime and put the dots within a few pixels of the true clicker. Slow (about 20 min, ~0.5 GB of media), so
it runs only when CALIBRATE_RIG_E2E names an output folder outside the repository:
    CALIBRATE_RIG_E2E=/data/scratch/t29_e2e .venv/bin/python -I -m pytest -p no:cacheprovider -q test/calibrate_rig/driver/test_generic_e2e.py
"""
import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

OUT = os.environ.get("CALIBRATE_RIG_E2E")


@pytest.mark.skipif(not OUT, reason="set CALIBRATE_RIG_E2E=<output folder> to run the slow synthetic end-to-end test")
@pytest.mark.parametrize("rig", ["a", "b", "c"])
def test_generic_rig_end_to_end(rig):
    import generic_e2e
    rep = generic_e2e.main([str(Path(OUT) / f"run_{rig}"), "--rigs", rig])
    assert all(s["status"] in ("done", "skipped") for s in rep["stages"].values()), rep["stages"]
    (fit,) = rep["fits"].values()
    assert fit["acceptance"] == "fitted" and fit["install"] == "installed", fit
    assert fit["heldout_median_deg"] < 1.0 < fit["baseline_median_deg"]
    (rt,) = rep["runtime"].values()
    assert rt["n_valid"] == rt["n"] and rt["median_px"] < 3.0 and rt["p90_px"] < 5.0, rt
