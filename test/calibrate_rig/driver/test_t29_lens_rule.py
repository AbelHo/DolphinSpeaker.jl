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
    v4 = json.loads(cr.GENERIC_FIT_PREREG.read_text())                 # the default is generic-4 (amends generic-3, lens rule of generic-2)
    assert v4["protocol"]["version"] == cr.GENERIC_V4_PROTOCOL and v4["amends"] == "preregistration_generic_v3.json"
    v3 = REPO / "calibration_records/preregistration/preregistration_generic_v3.json"
    c3 = SimpleNamespace(options={}, fit_preregistration=lambda rid: v3)
    assert cr.Campaign.board_options(c3, "calf_hk_old") == ["--lens-rule", "generic-2", "--max-views", "100"]
    v2 = REPO / "calibration_records/preregistration/preregistration_generic_v2.json"
    c2 = SimpleNamespace(options={}, fit_preregistration=lambda rid: v2)
    assert cr.Campaign.board_options(c2, "calf_hk_old") == ["--lens-rule", "generic-2", "--max-views", "100"]   # same lens rule


def test_start_time_from_file_name():
    """Phase 2: the old device's files carry no time tag; the start in the name pairs video k with recorder file k."""
    import datetime as dt
    assert cr._time_from_name_2("20231006_11.37.13_log.flac") == dt.datetime(2023, 10, 6, 11, 37, 13)
    assert cr._time_from_name_2("2025-10-06_14-27-56.wav") == dt.datetime(2025, 10, 6, 14, 27, 56)
    assert cr._time_from_name_2("20251006_142756.mkv") == dt.datetime(2025, 10, 6, 14, 27, 56)
    for name in ("GX010123.MP4", "take_3.wav", "20231306_11.37.13.flac", "120231006_11.37.13.flac"):
        assert cr._time_from_name_2(name) is None, name


def test_big_frames_are_searched_scaled(tmp_path):
    """Phase 2: a 4K board with 250-px squares is missed at full size; frames wider than 2.7K are searched at 1152 px and
    the corners mapped back (frames up to 2704 px: unchanged)."""
    import cv2
    import numpy as np
    assert ci.detect_scale_2(2704) == 1.0 and ci.detect_scale_2(1280) == 1.0 and abs(ci.detect_scale_2(3840) - 0.3) < 1e-12
    sq, x0, y0 = 250, 600, 230
    img = np.full((2160, 3840), 235, np.uint8)
    for r in range(7):
        for c in range(10):
            if (r + c) % 2 == 0:
                img[y0 + r * sq:y0 + (r + 1) * sq, x0 + c * sq:x0 + (c + 1) * sq] = 25
    img = cv2.GaussianBlur(img, (0, 0), 2.0)
    f = tmp_path / "board4k.png"
    cv2.imwrite(str(f), img)
    res = ci._detect_task((f, ci.pattern_ladder((9, 6)), 11))
    assert res["ok"] and (res["cols"], res["rows"]) == (9, 6), res.get("reason")
    true = np.array([[x0 + (c + 1) * sq - 0.5, y0 + (r + 1) * sq - 0.5] for r in range(6) for c in range(9)])
    for key in ("corners_sb", "corners_subpix"):
        got = np.array(res[key])
        d = np.min(np.linalg.norm(got[:, None, :] - true[None, :, :], axis=2), axis=1)   # order-free match
        assert np.median(d) < (1.5 if key == "corners_sb" else 0.5), (key, np.median(d))


def test_gate_time_and_review_scope_option():
    """Phase 2 (preregistration_generic_v3): the closure gate is a time for generic rigs; the D3 presets keep protocol 6.
    review_scope: gated by default except for the presets; 'all' / 'gated' override."""
    c = SimpleNamespace(options={}, fit_preregistration=lambda rid: cr.GENERIC_FIT_PREREG)
    assert abs(cr.Campaign.gate_closure_s(c, "calf_hk_old") - 0.5 / 192000) < 1e-15
    assert cr.Campaign.gate_closure_s(c, "gopro_d3_A") is None
    v2 = REPO / "calibration_records/preregistration/preregistration_generic_v2.json"
    assert cr.Campaign.gate_closure_s(SimpleNamespace(options={}, fit_preregistration=lambda rid: v2), "calf_hk_old") is None
    assert cr.Campaign.review_scope(c, "calf_hk_old") == "gated" and cr.Campaign.review_scope(c, "gopro_d3_B") == "all"
    assert cr.Campaign.review_scope(SimpleNamespace(options={"review_scope": "all"}), "calf_hk_old") == "all"
    assert cr.Campaign.review_scope(SimpleNamespace(options={"review_scope": "gated"}), "gopro_d3_A") == "gated"


def _scoped_session(tmp_path):
    """A tiny prepared session: 4 frames (one per click) with 32x24 pictures, the preparation's gate table and a split."""
    import csv
    import hashlib
    from PIL import Image
    d = tmp_path / "sess"
    (d / "review_work").mkdir(parents=True)
    frames, events, pre = [], [], []
    gate = [("true", "mapped", "ok"), ("false", "mapped", "ok"), ("true", "ambiguous", "ok"), ("true", "mapped", "outside_image")]
    for k, (ok, sync, rough) in enumerate(gate):
        img = d / f"f{k}.png"
        Image.new("L", (32, 24), 128).save(img)
        frames.append({"frame_id": f"F{k}", "video_file": "v.mkv", "frame_index": k, "frame_pts_s": k / 20,
                       "video_global_time_s": k / 20, "image_path": str(img), "width": 32, "height": 24})
        events.append({"event_id": f"E{k}", "frame_id": f"F{k}"})
        pre.append({"event_id": f"E{k}", "frame_id": f"F{k}", "sync_status": sync, "single_rig_ok": ok, "rough_status": rough,
                    "heard_by_other_rig": ""})
    for name, rows in (("frames.csv", frames), ("events.csv", events), ("precheck_events.csv", pre)):
        with (d / name).open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
    sha = hashlib.sha256((d / "events.csv").read_bytes()).hexdigest()
    (d / "split.json").write_text(json.dumps({"events_sha256": sha}))
    return d


def test_review_scope_gated_frames_only(tmp_path):
    """Only the frames of gated, single-frame clicks are pre-marked and reviewed; the rest is sealed as excluded."""
    import clicker_session_v2 as cs
    import prelabel_runner as pr
    d = _scoped_session(tmp_path)
    c = SimpleNamespace(options={}, fit_preregistration=lambda rid: cr.GENERIC_FIT_PREREG)
    c.review_scope = lambda rid: cr.Campaign.review_scope(c, rid)
    c.review_scope_2 = lambda sid, rid: cr.Campaign.review_scope_2(c, sid, rid)     # T30c: per-session choice
    c.gate_closure_s = lambda rid: cr.Campaign.gate_closure_s(c, rid)
    s = {"session_dir": str(d), "rig_id": "calf_hk_old", "session_id": "x"}
    info = cr.Campaign._apply_review_scope(c, s)
    # F0 passes; F1 fails the gate; F2 has no single frame (ambiguous sync); F3 is outside the rough picture, which
    # the fit does not use, so it stays in scope
    assert info == {"scope": "gated", "n_frames": 4, "n_frames_in_scope": 2, "n_clicks_in_scope": 2}
    assert cs.review_scope_2(d) == {"F0", "F3"}
    assert [it["frame_id"] for it in cs._items(d)] == ["F0", "F3"]
    assert [f["frame_id"] for f in pr._frames(d)] == ["F0", "F3"]
    state = cs._load_state(d)
    state["decisions"] = {"F0": {"vis": "visible", "x": 10.0, "y": 12.0, "r": 3.0}, "F3": {"vis": "absent"}}
    cs.atomic_json(cs._state_path(d), state)
    rec = cs.ingest(d, "tester", python=sys.executable)
    assert rec["n_frames"] == 4 and rec["n_frames_in_review_scope"] == 2 and rec["counts"]["excluded"] == 2
    import csv
    ann = {r["frame_id"]: r for r in csv.DictReader((d / "annotations.csv").open())}
    assert ann["F1"]["visibility"] == ann["F2"]["visibility"] == "excluded" and ann["F1"]["x"] == ""
    assert ann["F0"]["visibility"] == "visible" and ann["F3"]["visibility"] == "absent"
    # 'all' removes the scope (before a review is finished)
    d2 = _scoped_session(tmp_path / "b")
    c.options = {"review_scope": "all"}
    cr.Campaign._apply_review_scope(c, {**s, "session_dir": str(d2)})
    assert cs.review_scope_2(d2) is None and len(cs._items(d2)) == 4
