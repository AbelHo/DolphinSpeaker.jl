"""T29 phase 2: the lens-family rule of preregistration_generic_v2 (brown_conrady fx != fy is also a candidate for a camera
that is not a GoPro, under the same simplest-within-5% rule, fx = fy first) and the S2 board-view cap. Fast, no media.
    .venv/bin/python -I -m pytest -p no:cacheprovider -q test/calibrate_rig/driver/test_t29_lens_rule.py
"""
import json
import sys
from pathlib import Path
from types import SimpleNamespace

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "tools"))

import calibrate_rig as cr  # noqa: E402
import checkerboard_intrinsics as ci  # noqa: E402


def ctx(rule="v1", casn="", zfov=None, identity=None, clips=3, max_views=None):
    return SimpleNamespace(lens_rule=rule, casn=casn, zfov=zfov, zfov_values=[] if zfov is None else [zfov],
                           camera_identity=identity, clips=[{}] * clips, max_views=max_views)


def scores(**rms):
    return {n: {"heldout_rms_within_px": v, "n_intrinsics": len(ci.variant_names(n))} for n, v in rms.items()}


def choose(c, sc):
    cands = {n: s for n, s in sc.items() if n not in ci.comparison_only_variants(c)}
    return ci.pick_variant(cands)[3]


def test_candidates_by_rule_and_camera():
    assert ci.comparison_only_variants(ctx()) == ci.COMPARISON_ONLY                       # rule v1: fx != fy never chosen
    assert ci.comparison_only_variants(ctx("generic-2")) == {"fisheye_k4_fxfy"}            # non-GoPro: brown_conrady fx != fy too
    for gopro in (ctx("generic-2", casn="C3441325"), ctx("generic-2", zfov=118.2),
                  ctx("generic-2", identity={"gpmf": {"CASN": "C1"}})):                   # GoPro (GPMF metadata): rule v1
        assert ci.comparison_only_variants(gopro) == ci.COMPARISON_ONLY
    # a camera NAME saying GoPro does not decide it (no GPMF metadata)
    assert ci.comparison_only_variants(ctx("generic-2", identity={"container": {"make": "GoPro"}})) == {"fisheye_k4_fxfy"}


def test_simplest_within_5pct_fx_eq_fy_first():
    base = dict(fisheye_k4=1.30, fisheye_k4_fxfy=1.20, superview_pinhole_a2=1.02, superview_pinhole_a3=1.01,
                superview_fisheye_a2=1.03, superview_fisheye_a3=1.03, superview2d_pinhole=1.00)
    near = scores(pinhole_k5=1.04, pinhole_k5_fxfy=1.00, **base)    # fx = fy within 5% of the best: kept
    assert choose(ctx("generic-2"), near) == "pinhole_k5"
    far = scores(pinhole_k5=1.20, pinhole_k5_fxfy=1.00, **base)     # fx = fy 20% worse: fx != fy is clearly better
    assert choose(ctx("generic-2"), far) == "pinhole_k5_fxfy"
    assert choose(ctx("v1"), far) == "superview_pinhole_a2"                     # generic-1: comparison only (phase-1 case)
    assert choose(ctx("generic-2", casn="C1"), far) == "superview_pinhole_a2"   # a GoPro keeps generic-1
    worse = scores(pinhole_k5=1.20, pinhole_k5_fxfy=1.10, **base)   # fx != fy itself not within 5% of the best
    assert choose(ctx("generic-2"), worse) == "superview_pinhole_a2"


def test_fx_ne_fy_is_written_as_brown_conrady():
    p = {"fx": 2900.0, "fy": 2870.0, "cx": 1920.0, "cy": 1080.0, "k1": -0.3, "k2": 0.1, "p1": 0.001, "p2": 0.0, "k3": 0.0}
    m = ci.to_contract_model("pinhole_k5_fxfy", p)
    assert m["family"] == "brown_conrady" and m["params"]["fx"] == 2900.0 and m["params"]["fy"] == 2870.0
    assert ci.contract_family("pinhole_k5_fxfy") == "brown_conrady"
    assert "preregistration_generic_v2.json" in ci.lens_family_choice(
        {"variants": {}, "rule": "r"}, "pinhole_k5_fxfy", "generic-2")["preregistration"]


def test_view_cap():
    assert ci.max_per_clip(ctx()) == 40
    assert ci.max_per_clip(ctx(max_views=100)) == 33                 # 3 clips: at most 99 views
    assert ci.max_per_clip(ctx(max_views=100, clips=1)) == 40        # never more than 40 per clip
    assert "max_views" not in ci.RunContext(Path("/tmp/x"), "A", "N", []).describe()   # earlier runs describe themselves as before


def test_driver_board_options():
    c = SimpleNamespace(options={}, fit_preregistration=lambda rid: cr.GENERIC_FIT_PREREG)
    assert cr.Campaign.board_options(c, "gopro_d3_A") == []          # presets: lens files byte-identical
    assert cr.Campaign.board_options(c, "calf_hk_old") == ["--lens-rule", "generic-2", "--max-views", "100"]
    c1 = SimpleNamespace(options={"board_max_views": None},
                         fit_preregistration=lambda rid: REPO / "calibration_records/preregistration/preregistration_generic_v1.json")
    assert cr.Campaign.board_options(c1, "calf_hk_old") == []        # generic-1 rule, no cap
    v2 = json.loads(cr.GENERIC_FIT_PREREG.read_text())
    assert v2["protocol"]["version"] == cr.GENERIC_V2_PROTOCOL and v2["amends"] == "preregistration_generic_v1.json"
