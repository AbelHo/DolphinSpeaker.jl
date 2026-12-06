"""Tests of tools/calibrate_rig_reports.py (pre-check and reports). All data is synthetic, made at test time.

    .venv/bin/python -I -m pytest -q tools/test_calibrate_rig_reports.py
"""
import ast
import csv
import json
import ntpath
import os
import re
import subprocess
import sys
import urllib.parse
from pathlib import Path
from types import SimpleNamespace

import cv2
import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import calibrate_rig_reports as rr  # noqa: E402

W, H = 1280, 720
FIELDS = ["event_id", "video", "frame", "t_s", "rough_x", "rough_y", "rough_status", "gate_pass", "screening",
          "image", "level_db"]
CENTRES = {name: ((c0 + c1) / 2 / 16, (r0 + r1) / 2 / 9) for name, ((r0, r1), (c0, c1)) in rr.ccc.REGIONS.items()}


def clicks(regions, per_region, gate=True, level=-40.0, spread=12.0, screening="visible_candidate"):
    rows = []
    for name in regions:
        cx, cy = CENTRES[name]
        for i in range(per_region):
            rows.append({"event_id": f"{name}-{i}-{gate}-{screening}", "video": "clip.mov", "frame": i, "t_s": i * 0.5,
                         "rough_x": cx * W, "rough_y": cy * H, "rough_status": "ok",
                         "gate_pass": "true" if gate else "false", "screening": screening, "image": "",
                         "level_db": level - spread * (i % 2)})
    return rows


def write_session(path, rows, **info):
    path.mkdir(parents=True)
    picture = path / "frame.jpg"
    cv2.imwrite(str(picture), np.full((H // 2, W // 2, 3), 90, np.uint8))
    with open(path / "precheck_events.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        w.writerows([dict(r, image="frame.jpg") for r in rows])
    meta = {"rig_id": "my_rig", "setting_id": "wide", "setting_label": "Wide 1080p", "camera_name": "Pool camera",
            "width": W, "height": H, "rough_source": "test", "gate_rule": "test"}
    (path / "precheck_session.json").write_text(json.dumps({**meta, **info}))
    return path


def assert_links_resolve(root):
    """Every relative link and picture of every HTML page under root exists, and nothing is external."""
    pages = list(root.rglob("*.html"))
    assert pages
    for page in pages:
        for url in re.findall(r"(?:href|src)='([^']+)'", page.read_text(encoding="utf-8")):
            if url.startswith(("#", "data:")):
                continue
            assert not url.startswith(("http:", "https:", "//")), url
            target = (page.parent / urllib.parse.unquote(url.split("#")[0])).resolve()
            assert target.exists(), f"{page.name}: {url}"


# --- regions and verdicts ----------------------------------------------------------------------------

def test_regions_and_words():
    assert rr.region_of(1, 1, W, H) == "top_left"
    assert rr.region_of(W - 1, H - 1, W, H) == "bottom_right"
    assert rr.region_of(W, 5, W, H) is None and rr.region_of(None, 5, W, H) is None
    assert rr.describe_regions(["bottom_left", "bottom_centre", "bottom_right"]) == "the whole bottom third of the picture"
    assert rr.describe_regions(["top_left", "mid_right"]) == "the top-left and middle-right parts of the picture"


def test_clicker_verdict_good_and_missing():
    good = rr.clicker_coverage_verdict(clicks(rr.ccc.REGIONS, 6), W, H)
    assert good["status"] == "ok" and good["n_regions_ok"] == 9 and not good["missing"]
    assert good["events_per_region"]["centre"] == 6
    nothing = rr.clicker_coverage_verdict([], W, H)
    assert nothing["status"] == "missing" and nothing["instructions"]


def test_clicker_verdict_thin_top_third_is_listed_but_passes():
    regions = [n for n in rr.ccc.REGIONS if not n.startswith("top")]
    v = rr.clicker_coverage_verdict(clicks(regions, 10), W, H)
    assert v["status"] == "ok" and v["n_regions_ok"] == 6
    assert set(v["thin_regions"]) == {"top_left", "top_centre", "top_right"}
    assert any("whole top third" in i for i in v["instructions"])


def test_clicker_verdict_shortfalls():
    five = rr.clicker_coverage_verdict(clicks(list(rr.ccc.REGIONS)[:5], 12), W, H)
    assert five["status"] == "marginal"
    two = rr.clicker_coverage_verdict(clicks(list(rr.ccc.REGIONS)[:2], 40), W, H)
    assert two["status"] == "insufficient"
    ungated = rr.clicker_coverage_verdict(clicks(rr.ccc.REGIONS, 6, gate=False), W, H)
    assert ungated["status"] == "insufficient" and ungated["n_good"] == 0
    one_distance = rr.clicker_coverage_verdict(clicks(rr.ccc.REGIONS, 6, spread=0.5), W, H)
    assert one_distance["status"] == "marginal" and any("3 to 4 m" in i for i in one_distance["instructions"])
    unseen = rr.clicker_coverage_verdict(clicks(rr.ccc.REGIONS, 6, screening="absent_candidate"), W, H)
    assert unseen["status"] == "marginal"


def test_marked_positions_replace_rough_ones_after_review():
    rows = clicks(rr.ccc.REGIONS, 8)                          # rough: all 9 regions, including the top
    for r in rows:                                            # review: top clicks were really in the centre
        x, y = CENTRES["centre"] if r["event_id"].startswith("top") else CENTRES[r["event_id"].split("-")[0]]
        r["marked_x"], r["marked_y"] = x * W, y * H
    for r in rows[-8:]:                                       # and one region was never marked
        r["marked_x"] = r["marked_y"] = ""
    rough = rr.clicker_coverage_verdict(rows, W, H, positions="rough")
    marked = rr.clicker_coverage_verdict(rows, W, H)
    assert rough["position_source"] == "rough" and rough["n_regions_ok"] == 9 and rough["notes"]
    assert marked["position_source"] == "marked" and marked["n_good"] == 64 and marked["n_passed_sound_check"] == 72
    assert set(marked["thin_regions"]) == {"top_left", "top_centre", "top_right", "bottom_right"}
    assert marked["status"] == "marginal"
    mixed = rows + clicks(["centre"], 2)                      # an unreviewed session in the same setting
    assert rr.position_source(mixed) == "rough"


def test_board_message_says_what_fails():
    g = board(["centre"])
    g["regions"][4] = dict(g["regions"][4], corners=900, cells_covered=3, ok=False)
    assert "3 of 12 grid squares" in rr.checkerboard_verdict(g)["missing"][0]
    assert "too few board corners" in rr.checkerboard_verdict(board(["top_left"]))["missing"][0]


def test_thresholds_are_parameters():
    rows = clicks(rr.ccc.REGIONS, 4)
    assert rr.clicker_coverage_verdict(rows, W, H)["status"] == "marginal"            # 36 < 50
    assert rr.clicker_coverage_verdict(rows, W, H, {"clicker_min_gated": 30})["status"] == "ok"
    with pytest.raises(ValueError):
        rr.thresholds_with({"no_such_rule": 1})


def board(low=(), views=60):
    return {**rr.identity("my_rig", "wide", "Wide 1080p"), "frame_size": [W, H], "n_views_used": views, "videos": [],
            "regions": [{"region": n, "corners": 20 if n in low else 400, "views": 3, "cells_covered": 5, "cells": 12,
                         "ok": n not in low} for n in rr.ccc.REGIONS], "images": {}, "skipped": []}


def test_board_verdict():
    assert rr.checkerboard_verdict(board())["status"] == "ok"
    bottom = ["bottom_left", "bottom_centre", "bottom_right"]
    marginal = rr.checkerboard_verdict(board(bottom))
    assert marginal["status"] == "marginal" and marginal["pass"] is False and marginal["low_regions"] == bottom
    assert any("whole bottom third" in i for i in marginal["instructions"])
    assert rr.checkerboard_verdict(board(bottom + ["centre"]))["status"] == "insufficient"
    assert rr.checkerboard_verdict(board(views=5))["status"] == "insufficient"
    assert rr.checkerboard_verdict(None)["status"] == "missing"


def test_build_verdict_keys_and_missing_parts():
    coverage = rr.clicker_coverage_verdict(clicks(rr.ccc.REGIONS, 8), W, H)
    clicker = {**rr.identity("my_rig", "wide", "Wide 1080p"), "frame_size": [W, H], "coverage": coverage}
    v = rr.build_verdict([board()], [clicker], expected=[{"rig_id": "my_rig", "setting_id": "narrow"}])
    assert set(v["settings"]) == {"my_rig/wide", "my_rig/narrow"}
    assert v["settings"]["my_rig/wide"]["verdict"] == "sufficient"
    assert v["settings"]["my_rig/narrow"]["verdict"] == "insufficient"
    assert v["overall"] == "insufficient"
    only_clicker = rr.build_verdict([], [clicker])["settings"]["my_rig/wide"]
    assert only_clicker["verdict"] == "insufficient" and only_clicker["checkerboard"]["status"] == "missing"
    sizes = rr.build_verdict([dict(board(), frame_size=[640, 480])], [clicker])["settings"]["my_rig/wide"]
    assert sizes["verdict"] == "insufficient"


# --- PC2 end to end ----------------------------------------------------------------------------------

def test_precheck_clicker_report(tmp_path):
    rows = clicks(rr.ccc.REGIONS, 8)
    rows.append(dict(rows[0], event_id="off", rough_x=W * 1.4, rough_status="outside_image"))
    rows.append(dict(rows[0], event_id="imp", rough_x="", rough_y="", rough_status="impossible_tdoa", gate_pass="false"))
    session = write_session(tmp_path / "s1", rows)
    out = tmp_path / "out"
    verdict = rr.run_precheck(out, sessions=[session, tmp_path / "not_prepared"], workers=2, on_progress=lambda e: None)
    entry = verdict["settings"]["my_rig/wide"]
    assert entry["camera_name"] == "Pool camera" and entry["setting_label"] == "Wide 1080p"
    assert entry["clicker"]["n_events"] == 74 and entry["clicker"]["status"] == "ok"
    assert entry["verdict"] == "insufficient"                                  # no checkerboard
    assert verdict["inputs"]["skipped"][0]["file"].endswith("not_prepared")
    assert json.loads((out / "verdict.json").read_text(encoding="utf-8"))["schema"] == rr.VERDICT_SCHEMA
    pages = sorted((out / "galleries").rglob("*.html"))
    assert len(pages) == 2                                                     # 74 clicks, 60 per page
    assert "loading='lazy'" in pages[0].read_text(encoding="utf-8")
    assert_links_resolve(out)


def test_read_session_accepts_the_generic_prepare_writer(tmp_path):
    """tools of T21 write `camera` (not camera_name), extra columns and preview paths relative elsewhere."""
    session = write_session(tmp_path / "s", clicks(["centre"], 2))
    (session / "review_work" / "previews").mkdir(parents=True)
    (session / "frame.jpg").rename(session / "review_work" / "previews" / "frame.jpg")
    meta = json.loads((session / "precheck_session.json").read_text(encoding="utf-8"))
    del meta["camera_name"]
    (session / "precheck_session.json").write_text(json.dumps(dict(meta, camera="Reef camera", events=2)))
    s = rr.read_precheck_session(session)
    assert s["camera_name"] == "Reef camera" and all(r["image"].endswith("previews/frame.jpg") for r in s["rows"])


def test_clicks_outside_the_video_are_ignored_and_paths_are_shortened(tmp_path):
    rows = [dict(r, video="/very/long/" + "x" * 200 + "/GH010001.MP4") for r in clicks(["centre"], 3)]
    rows += [dict(r, event_id=f"o{i}", video="", frame="", t_s="") for i, r in enumerate(clicks(["centre"], 4))]
    v = rr.clicker_coverage_verdict(rows, W, H)
    assert v["n_events"] == 3 and v["n_outside_video"] == 4 and any("not recording" in n for n in v["notes"])
    (group,) = rr.precheck_clicker([write_session(tmp_path / "s", rows)], tmp_path / "out", on_progress=lambda e: None)
    assert [(x["video"], x["clicks"]) for x in group["videos"]] == [("GH010001.MP4", 3)]
    assert len(Path(group["videos"][0]["gallery"]).name) < 120


def test_missing_click_pictures_are_pointed_out(tmp_path):
    session = write_session(tmp_path / "s", clicks(["centre"], 3))
    (session / "frame.jpg").unlink()
    verdict = rr.run_precheck(tmp_path / "out", sessions=[session], workers=1, on_progress=lambda e: None)
    assert any("3 of 3 click pictures could not be found" in n for n in verdict["settings"]["my_rig/wide"]["notes"])
    assert "could not be found" in (tmp_path / "out" / "report.html").read_text(encoding="utf-8")


def test_read_session_refuses_bad_input(tmp_path):
    with pytest.raises(FileNotFoundError):
        rr.read_precheck_session(tmp_path)
    (tmp_path / "precheck_events.csv").write_text("event_id,video\n1,a\n")
    with pytest.raises(ValueError):
        rr.read_precheck_session(tmp_path)


# --- PC1 on synthetic videos -------------------------------------------------------------------------

def board_video(path, positions, size=(960, 540), cell=34, radius=None):
    """A 9x6 inner-corner checkerboard shown still at each position (centre as a fraction of the frame)."""
    frames = path.parent / (path.stem + "_frames")
    frames.mkdir(parents=True)
    board_img = np.full((9 * cell, 12 * cell), 255, np.uint8)
    for r in range(7):
        for c in range(10):
            if (r + c) % 2 == 0:
                board_img[(r + 1) * cell:(r + 2) * cell, (c + 1) * cell:(c + 2) * cell] = 0
    bh, bw = board_img.shape
    n = 0
    for k, (fx, fy) in enumerate(positions):
        canvas = np.full((size[1], size[0]), 150, np.uint8)
        scale = 0.8 + 0.05 * (k % 3)
        small = cv2.resize(board_img, None, fx=scale, fy=scale)
        h, w = small.shape
        x = int(np.clip(fx * size[0] - w / 2, 0, size[0] - w))
        y = int(np.clip(fy * size[1] - h / 2, 0, size[1] - h))
        canvas[y:y + h, x:x + w] = small
        if radius:                                        # lens with dark corners
            yy, xx = np.mgrid[0:size[1], 0:size[0]]
            canvas[np.hypot(xx - size[0] / 2, yy - size[1] / 2) > radius] = 3
        for _ in range(15):
            cv2.imwrite(str(frames / f"{n:04d}.png"), canvas)
            n += 1
    subprocess.run(["ffmpeg", "-nostdin", "-loglevel", "error", "-y", "-framerate", "15", "-i",
                    str(frames / "%04d.png"), "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "12", "-f", "mp4",
                    str(path)], check=True)
    return path


def test_precheck_checkerboard_generic_camera(tmp_path):
    top = [(0.15, 0.2), (0.5, 0.2), (0.85, 0.2), (0.3, 0.25), (0.7, 0.25)]
    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()
    one = board_video(tmp_path / "a" / "clip.video", top)                      # unusual extension
    two = board_video(tmp_path / "b" / "clip.video", [(0.5, 0.5), (0.2, 0.5)])  # same file name
    out = tmp_path / "out"
    groups = rr.precheck_checkerboard([one, two], out, rig_id="my_rig", setting_id="wide", pattern="9x6", workers=2,
                                      on_progress=lambda e: None)
    assert len(groups) == 1
    g = groups[0]
    assert (g["rig_id"], g["setting_id"], g["frame_size"]) == ("my_rig", "wide", [960, 540])
    assert g["n_views_used"] >= 5 and len(g["videos"]) == 2
    assert {Path(v["video"]).parent.name for v in g["videos"]} == {"a", "b"}
    counts = {r["region"]: r for r in g["regions"]}
    assert counts["top_centre"]["corners"] > 0 and counts["top_centre"]["views"] > 0
    assert counts["bottom_centre"]["corners"] == 0
    assert "near_duplicate" in g["status_counts"]
    assert set(g["images"]) >= {"regions", "overlay", "map"}
    verdict = rr.build_verdict(groups, [])
    rr.write_precheck_report(out, groups, [], verdict)
    assert_links_resolve(out)


def test_precheck_checkerboard_without_board_and_unreadable(tmp_path):
    video = tmp_path / "grey.mp4"
    subprocess.run(["ffmpeg", "-nostdin", "-loglevel", "error", "-y", "-f", "lavfi", "-i",
                    "color=c=gray:s=640x360:d=4:r=10", "-pix_fmt", "yuv420p", str(video)], check=True)
    out = tmp_path / "out"
    groups = rr.precheck_checkerboard([video], out, rig_id="my_rig", setting_id="wide", pattern="9x6", workers=2,
                                      on_progress=lambda e: None)
    assert groups[0]["n_views_used"] == 0 and groups[0]["videos"][0]["used"] == 0
    assert rr.checkerboard_verdict(groups[0])["status"] == "insufficient"
    junk = tmp_path / "junk.mp4"
    junk.write_bytes(b"not a video")
    groups = rr.precheck_checkerboard([junk], tmp_path / "out2", rig_id="my_rig", setting_id="wide",
                                      workers=1, on_progress=lambda e: None)
    assert groups[0]["n_views_used"] == 0 and groups[0]["skipped"]


def test_checkerboard_recorded_in_another_setting_is_reported(tmp_path, monkeypatch):
    video = board_video(tmp_path / "GH010001.MP4", [(0.2, 0.3), (0.6, 0.6)])
    probe = rr.ccr._probe
    monkeypatch.setattr(rr.ccr, "_probe", lambda p: dict(probe(p), EISA="HS EIS", ZFOV=138.0, CASN="X",
                                                         duration_s=2.0, width=960, height=540))
    groups = rr.precheck_checkerboard([video], tmp_path / "out", rig_id="gopro_d3_A", setting_id="off",
                                      pattern="9x6", workers=2, on_progress=lambda e: None)
    assert groups[0]["setting_id"] == "hs_eis" and "not Stabilisation off" in groups[0]["warning"]
    verdict = rr.build_verdict(groups, [], expected=[{"rig_id": "gopro_d3_A", "setting_id": "off"}])
    assert verdict["settings"]["gopro_d3_A/off"]["checkerboard"]["status"] == "missing"


# --- adapter -----------------------------------------------------------------------------------------

def test_adapter_gate_screening_and_keys(tmp_path):
    src = tmp_path / "prepare" / "Off" / "A"
    (src / "review_work" / "previews").mkdir(parents=True)
    cv2.imwrite(str(src / "review_work" / "previews" / "f1.jpg"), np.zeros((380, 676, 3), np.uint8))
    base = {"device": "A", "video_file": "/x/GH010001.MP4", "video_time_s": "1.5", "frame_index": "90", "fs": "192000",
            "gcc_d1": "1", "gcc_d2": "2", "gcc_d3": "0", "peak_envelope": "0.01", "width": "2704", "height": "1520",
            "session": "Off"}
    events = [dict(base, event_id="e1", frame_id="f1", gcc_closure_samples="0.1"),
              dict(base, event_id="e2", frame_id="f2", gcc_closure_samples="0.1"),      # not heard by the other rig
              dict(base, event_id="e3", frame_id="f1", gcc_closure_samples="3.0")]
    with open(src / "events.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(events[0]))
        w.writeheader()
        w.writerows(events)
    (src / "review_work" / "screening.csv").write_text("frame_id,auto_absent_candidate\nf1,false\nf2,true\n")
    (src.parent / "cross_device_matches.csv").write_text("event_id_a,event_id_b,residual_s\ne1,b1,0\ne3,b3,0\n")
    (src / "session.json").write_text(json.dumps({"device": "A", "eis_mode": "N/A", "zfov_deg": 148.277, "CASN": "C1"}))
    registry = tmp_path / "registry_v2.json"
    registry.write_text(json.dumps({"profiles": [
        {"device": "A", "eis_mode": "N/A", "zfov_deg": 148.277, "CASN": "C1", "valid_from": d, "file": f"{d}.json"}
        for d in ("2025-09-01", "2026-11-25")]}))
    seen = {}

    def project(rows):
        seen.update(rows[0])
        return {r["key"]: (100.0, 200.0, "ok") for r in rows}

    out = rr.adapt_prepare_v2_session(src, tmp_path / "out" / "s", registry=registry, project=project)
    assert seen["profile"].endswith("2026-11-25.json")
    s = rr.read_precheck_session(out)
    assert (s["rig_id"], s["setting_id"], s["width"]) == ("gopro_d3_A", "off", 2704)
    assert [r["gate_pass"] for r in s["rows"]] == ["true", "false", "false"]
    assert [r["screening"] for r in s["rows"]] == ["visible_candidate", "absent_candidate", "visible_candidate"]
    assert float(s["rows"][0]["level_db"]) == pytest.approx(-40.0)
    assert s["rows"][0]["image"] and not s["rows"][1]["image"]
    with pytest.raises(ValueError):
        rr.adapt_prepare_v2_session(src, src, registry=registry, project=project)
    with pytest.raises(ValueError):                           # no finished review yet
        rr.adapt_prepare_v2_session(src, tmp_path / "out" / "m", registry=registry, project=project, include_marks=True)
    (src / "annotations.complete.json").write_text("{}")
    (src / "annotations.csv").write_text("frame_id,x,y\nf1,5,6\nf2,,\n")
    marked = rr.adapt_prepare_v2_session(src, tmp_path / "out" / "m", registry=registry, project=project,
                                         include_marks=True)
    assert [(r["marked_x"], r["marked_y"]) for r in rr.read_precheck_session(marked)["rows"]] == [
        ("5", "6"), ("", ""), ("5", "6")]


# --- fit figures and final report --------------------------------------------------------------------

def fit_dir(path, with_circle=True):
    path.mkdir(parents=True)
    rows = []
    for i in range(30):
        off = i == 29
        rows.append({"event_id": i, "split": "heldout" if i % 3 == 0 else "train", "annotation_x": 100 + i * 40,
                     "annotation_y": 300, "v2_deploy_x": 5000 if off else 110 + i * 40,
                     "v2_deploy_y": -900 if off else 290, "v2_deploy_angle_deg": 40 if off else 1.0 + 0.01 * i,
                     "d3_baseline_angle_deg": "NaN" if off else 4.0})
    with open(path / "predictions.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    cal = {"device": "A", "eis_mode": "N/A", "width": W, "height": H, "model_ladder_choice": "M1",
           "fit_status": "fitted_constrained_session", "lens": {"family": "superview2d"},
           "event_gate": {"n_pass": 30, "n_eligible": 50}}
    if with_circle:
        cal["image_circle"] = {"cx": W / 2, "cy": H / 2, "r": 700}
    (path / "calibration_v2.json").write_text(json.dumps(cal))
    (path / "evaluation.json").write_text(json.dumps({
        "v2_training_only": {"penalized_median_deg": 2.5, "n_eligible": 10, "n_valid": 9},
        "d3_baseline": {"penalized_median_deg": 6.0, "n_eligible": 10, "n_valid": 10}}))
    return path


def test_fit_summary_and_figures(tmp_path):
    d = fit_dir(tmp_path / "fit")
    s = rr.fit_summary(d)
    assert s["v2_all"]["n"] == 30 and s["base_all"]["n_without_prediction"] == 1
    assert s["v2_all"]["median_deg"] == pytest.approx(1.145) and s["setting"] == "Off"
    assert s["v2_all"]["over_15_deg"] == pytest.approx(1 / 30)
    # held-out comes from evaluation.json (training-only fit), never from the refitted predictions.csv
    assert s["v2_heldout"] == {"n": 10, "n_without_prediction": 1, "median_deg": 2.5}
    assert s["base_heldout"]["median_deg"] == 6.0
    (d / "evaluation.json").unlink()
    assert rr.fit_summary(d)["v2_heldout"]["median_deg"] is None
    for name, fn in (("cdf.png", rr.plot_error_cdf), ("arrows.png", rr.plot_frame_arrows)):
        fn([(None, d), ("second", fit_dir(tmp_path / name[:3], with_circle=False))], tmp_path / name)
        assert cv2.imread(str(tmp_path / name)) is not None
    x, y, cut = rr.clip_segment(10, 10, 500, 10, 0, 100, 0, 100)
    assert (x, y, cut) == (100, 10, True)
    assert rr.clip_segment(10, 10, 20, 20, 0, 100, 0, 100)[2] is False


def test_final_report_from_what_exists(tmp_path):
    d = fit_dir(tmp_path / "fit")
    (d / "acceptance.json").write_text(json.dumps({          # layout of acceptance_v2.jl
        "status": "provisional", "summary": "Installed as PROVISIONAL.", "actions": ["Click at the top."],
        "warnings": ["Optimistic number."], "criteria": [
            {"id": "clicker_regions", "title": "Clicker spread", "result": "fail", "reason": "Only 4 regions.",
             "action": "Click at the top."},
            {"id": "rotation_stability", "title": "Rotation", "result": "not_applicable", "detail": "First time."}]}))
    registry = tmp_path / "registry_v2.json"
    registry.write_text(json.dumps({"profiles": [{"file": "p.json", "status": "provisional", "valid_from": "2026-01-01",
                                                  "sha256": rr._sha256(d / "calibration_v2.json")}]}))
    run = tmp_path / "smoke"
    run.mkdir()
    (run / "detection_pixels_status.csv").write_text("row,frame,status\n1,3,ok\n2,4,impossible_tdoa\n")
    (tmp_path / "checklist.json").write_text(json.dumps({"items": [
        {"level": "MISSING", "title": "Board B", "action": "Film the board."},
        {"level": "PASS", "title": "ok", "action": "nothing to do"}]}))
    (tmp_path / "inventory.json").write_text(json.dumps({"used": ["/v/a.mp4"], "skipped": [{"file": "x", "reason": "r"}]}))
    index = rr.build_final_report(tmp_path / "report", {
        "campaign": "test", "fits": [{"rig_id": "gopro_d3_A", "setting_id": "off", "fit_dir": str(d)}],
        "intrinsics": [{"run_dir": str(tmp_path / "nothing_here")}], "smoke": [{"rig_id": "gopro_d3_A", "res_dir": str(run)}],
        "checklist_path": str(tmp_path / "checklist.json"), "inventory_path": str(tmp_path / "inventory.json"),
        "registry": str(registry)})
    text = index.read_text(encoding="utf-8")
    for needle in ("provisional", "Only 4 regions.", "Click at the top.", "p.json", "Film the board.", "/v/a.mp4",
                   "impossible tdoa", "data:image/png", "could not be read", "Installed as PROVISIONAL.",
                   "not needed", "First time.", "Optimistic number."):
        assert needle in text, needle
    assert "nothing to do" not in text
    assert_links_resolve(tmp_path / "report")


def test_frame_rate_parsing():
    assert rr.parse_frame_rate("60000/1001\n\n60000/1001\n") == pytest.approx(59.94, abs=0.001)
    assert rr.parse_frame_rate("30/1,\n") == 30 and rr.parse_frame_rate("25\n") == 25
    assert rr.parse_frame_rate("0/0\n") is None and rr.parse_frame_rate("") is None
    assert rr.parse_frame_rate("30/x\n") is None


def test_smoke_frames_show_the_placed_sounds_on_the_right_frame(tmp_path):
    """Frame k of the test video is uniformly 20 + 2k grey, so an extracted picture says which frame it is."""
    frames = tmp_path / "frames"
    frames.mkdir()
    for k in range(100):
        cv2.imwrite(str(frames / f"{k:04d}.png"), np.full((120, 160), 20 + 2 * k, np.uint8))
    run = tmp_path / "run"
    run.mkdir()
    subprocess.run(["ffmpeg", "-nostdin", "-loglevel", "error", "-y", "-framerate", "30000/1001", "-i",
                    str(frames / "%04d.png"), "-c:v", "libx264", "-crf", "1", "-pix_fmt", "yuvj420p",
                    str(run / "combined__x.mp4")], check=True)
    (run / "combined__x_overlaid.mp4").write_bytes(b"not a video")          # must not be picked up
    wanted = [20, 55, 90]
    (run / "detection_pixels_valid.csv").write_text(
        "frame,px,py,radius,r,g,b,a,shape\n" + "".join(f"{k},40,60,12,1.0,0.0,0.0,0.8,circle\n" for k in wanted)
        + "5,900,60,12,1,0,0,1,circle\n7,NaN,NaN,12,1,0,0,1,circle\n")      # outside the picture / not placed
    (run / "detection_pixels_status.csv").write_text("row,frame,status\n1,20,ok\n2,7,impossible_tdoa\n")
    figures = tmp_path / "figures"
    figures.mkdir()
    text = rr._smoke_section({"rig_id": "r", "res_dir": str(run)}, figures)
    assert "placed in the picture" in text and "impossible tdoa" in text
    assert sorted(p.name for p in figures.iterdir()) == [f"smoke_r_{k}.jpg" for k in wanted]
    for k in wanted:
        picture = cv2.imread(str(figures / f"smoke_r_{k}.jpg"))
        assert abs(float(picture[:, 100:].mean()) - (20 + 2 * k)) < 3, k       # the right frame
        b_, g_, r_ = picture[60, 40].astype(int)
        assert r_ > 200 and g_ < 80 and b_ < 80, k                             # with the red dot drawn on it


def disc_frames(path, n=12, size=(960, 540), radius=500):
    """Grey frames of a lens with dark corners: bright inside the circle, black outside."""
    path.mkdir(parents=True)
    yy, xx = np.mgrid[0:size[1], 0:size[0]]
    inside = np.hypot(xx - size[0] / 2, yy - size[1] / 2) <= radius
    rng = np.random.default_rng(0)
    names = []
    for k in range(n):
        img = np.where(inside, rng.integers(120, 200, inside.shape), 3).astype(np.uint8)
        cv2.imwrite(str(path / f"f{k:03d}.png"), img)
        names.append(f"f{k:03d}.png")
    return names, inside


def test_image_circle_is_detected_not_assumed(tmp_path):
    names, _ = disc_frames(tmp_path / "disc")
    circle = rr.detect_image_circle(tmp_path / "disc", names, np.array([[480.0, 270.0]]))
    assert circle and abs(circle["r"] - 500) < 3 and abs(circle["cx"] - 480) < 2 and abs(circle["cy"] - 270) < 2
    far = np.array([[2.0, 2.0]] * 50)                                   # board corners seen out there
    assert rr.detect_image_circle(tmp_path / "disc", names, far) is None
    flat, _ = disc_frames(tmp_path / "flat", radius=5000)               # no dark corners at all
    assert rr.detect_image_circle(tmp_path / "flat", flat) is None
    assert rr.detect_image_circle(tmp_path, ["nothing.png"]) is None


def test_board_rule_on_the_visible_area_only(tmp_path):
    occupancy = np.full((9, 16), 30)
    everything = np.ones((9, 16))
    rows = rr.region_rows_with_circle(occupancy, everything)
    _, original = rr.ccc.check_cov({"occupancy": occupancy.tolist()})
    assert [(r["region"], r["corners"], r["cells_covered"], r["cells"], r["ok"]) for r in rows] == \
        [(n, p, c, k, ok) for n, p, c, k, _, ok in original]
    assert all(r["needed_corners"] == 150 for r in rows)
    # a corner region: only 5 of its 12 cells are visible and they hold 70 points in total
    occupancy = np.full((9, 16), 40)
    occupancy[0:3, 0:4] = 0
    visible = np.ones((9, 16))
    visible[0:3, 0:4] = 0
    visible[2, 0:4] = 1
    visible[1, 3] = 1
    occupancy[2, 0:4] = 14
    occupancy[1, 3] = 14
    full = {r["region"]: r for r in rr.region_rows_with_circle(occupancy, everything)}["top_left"]
    seen = {r["region"]: r for r in rr.region_rows_with_circle(occupancy, visible)}["top_left"]
    assert not full["ok"] and seen["ok"]
    assert (seen["cells"], seen["cells_covered"], seen["needed_corners"], seen["corners"]) == (5, 5, 63, 70)
    visible[0:3, 0:4] = 0                                    # nothing of the region is visible: nothing to cover
    assert {r["region"]: r for r in rr.region_rows_with_circle(occupancy * 0 + 40, visible)}["top_left"]["ok"]
    fractions = rr.cell_inside_fractions({"cx": 480, "cy": 270, "r": 500, "margin_px": 5}, 960, 540)
    assert fractions.shape == (9, 16) and fractions[4, 8] == 1 and fractions[0, 0] < 0.5


def test_checkerboard_with_dark_corners_is_judged_inside_the_circle(tmp_path):
    video = board_video(tmp_path / "off.mp4", [(0.2, 0.3), (0.5, 0.5), (0.75, 0.65), (0.3, 0.7)], radius=500)
    out = tmp_path / "out"
    (group,) = rr.precheck_checkerboard([video], out, rig_id="my_rig", setting_id="off_mode", pattern="9x6",
                                        workers=2, on_progress=lambda e: None)
    assert group["image_circle"] and abs(group["image_circle"]["r"] - 500) < 6
    corner = {r["region"]: r for r in group["regions"]}["top_left"]
    assert corner["inside_fraction"] < 1 and corner["needed_corners"] < 150 and corner["cells"] < 12
    assert group["images"]["regions"].startswith("plots/") and (out / group["images"]["regions"]).is_file()
    verdict = rr.build_verdict([group], [])
    assert any("dark corners" in n for n in verdict["settings"]["my_rig/off_mode"]["notes"])
    rr.write_precheck_report(out, [group], [], verdict)
    assert "Part the lens sees" in (out / "report.html").read_text(encoding="utf-8")
    assert_links_resolve(out)


def test_figures_and_result_frame_commands(tmp_path):
    d = fit_dir(tmp_path / "fit")
    assert rr.main(["figures", str(tmp_path / "figs"), str(d), "--label", "one", "--footnote", "a\\nb"]) == 0
    for name in ("results_error_cdf.png", "results_frame_coverage.png"):
        assert cv2.imread(str(tmp_path / "figs" / name)) is not None
    run = tmp_path / "run"
    run.mkdir()
    subprocess.run(["ffmpeg", "-nostdin", "-loglevel", "error", "-y", "-f", "lavfi", "-i",
                    "color=c=0x646464:s=320x240:r=10:d=3", "-pix_fmt", "yuv420p", str(run / "combined__a.mp4")],
                   check=True)
    (run / "detection_pixels_valid.csv").write_text("frame,px,py,radius,r,g,b\n4,100,50,10,0,1,0\n")
    out = tmp_path / "frame.png"
    assert rr.draw_result_frame(run, 4, out, width=160) == 1
    picture = cv2.imread(str(out))
    assert picture.shape == (120, 160, 3) and picture[25, 50, 1] > 200 and picture[25, 50, 2] < 80
    assert rr.draw_result_frame(run, 9, out) == 0 and sorted(p.name for p in tmp_path.glob("*.tmp.jpg")) == []
    with pytest.raises(FileNotFoundError):
        rr.draw_result_frame(tmp_path / "fit", 1, out)


def test_every_text_read_and_write_names_its_encoding():
    """Windows would otherwise use cp1252, garbling or refusing non-ASCII names."""
    tree = ast.parse(Path(rr.__file__).read_text(encoding="utf-8"))
    unnamed = []
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        name = getattr(node.func, "id", None) or getattr(node.func, "attr", None)
        keywords = {k.arg for k in node.keywords}
        mode = node.args[1] if len(node.args) > 1 and isinstance(node.args[1], ast.Constant) else None
        binary = mode is not None and "b" in str(mode.value)
        text_mode = (name in ("write_text", "read_text") or (name == "open" and isinstance(node.func, ast.Name))
                     or (name == "run" and "text" in keywords))
        if text_mode and not binary and "encoding" not in keywords:
            unnamed.append(node.lineno)
    assert unnamed == []


def refuse(*args, **kwargs):
    raise OSError(1314, "A required privilege is not held by the client")


def test_second_names_without_symbolic_links(tmp_path, monkeypatch):
    source = tmp_path / "clip.video"
    source.write_bytes(b"abc")
    monkeypatch.setattr(rr.Path, "symlink_to", refuse)                      # Windows without Developer Mode
    link = tmp_path / "hard.mp4"
    rr._link_or_copy(source, link)
    assert not link.is_symlink() and os.path.samefile(link, source)
    monkeypatch.setattr(rr.os, "link", refuse)                              # another drive
    copy = tmp_path / "copy.mp4"
    rr._link_or_copy(source, copy)
    assert copy.read_bytes() == b"abc" and not os.path.samefile(copy, source)
    stamp = copy.stat().st_ino
    rr._link_or_copy(source, copy)                                          # unchanged source: copy kept
    assert copy.stat().st_ino == stamp
    source.write_bytes(b"abcdef")
    rr._link_or_copy(source, copy)
    assert copy.read_bytes() == b"abcdef"
    monkeypatch.setattr(rr.shutil, "copy2", refuse)                         # disk full: nothing half-made stays
    with pytest.raises(OSError):
        rr._link_or_copy(source, tmp_path / "none.mp4")
    assert not (tmp_path / "none.mp4").exists()
    (group,) = rr.precheck_checkerboard([source], tmp_path / "out", rig_id="r", setting_id="s", workers=1,
                                        on_progress=lambda e: None)
    assert "could not be made" in group["message"] and rr.checkerboard_verdict(group)["status"] == "insufficient"


def test_checkerboard_without_symbolic_links_end_to_end(tmp_path, monkeypatch):
    """Same file name twice, unusual extension, non-ASCII folder, and no symbolic or hard links."""
    monkeypatch.setattr(rr.Path, "symlink_to", refuse)
    monkeypatch.setattr(rr.os, "link", refuse)
    videos = []
    for folder, positions in (("bassin_\u00e9", [(0.2, 0.3), (0.7, 0.3)]), ("\u6c34\u69fd", [(0.5, 0.6)])):
        (tmp_path / folder).mkdir()
        videos.append(board_video(tmp_path / folder / "clip.video", positions))
    out = tmp_path / "out"
    (group,) = rr.precheck_checkerboard(videos, out, rig_id="my_rig", setting_id="wide", pattern="9x6", workers=2,
                                        on_progress=lambda e: None)
    assert group["n_views_used"] >= 2 and [v["video"] for v in group["videos"]] == [str(v) for v in videos]
    assert sorted(p.suffix for p in out.rglob("links/*")) == [".mp4", ".mp4"] and not any(out.rglob("videos.csv"))
    rr.write_precheck_report(out, [group], [], rr.build_verdict([group], []))
    assert "\u6c34\u69fd" not in group["images"]["regions"] and "\\" not in group["videos"][0]["gallery"]
    assert_links_resolve(out)


def test_relative_links_use_forward_slashes_on_windows(monkeypatch):
    monkeypatch.setattr(rr, "os", SimpleNamespace(path=ntpath, sep="\\"))
    assert rr._rel("C:\\work\\pre\\galleries\\a b.html", "C:\\work\\pre") == "galleries/a b.html"
    assert rr._url("C:\\work\\pre\\galleries\\a b.html", "C:\\work\\pre") == "galleries/a%20b.html"


def test_final_report_with_nothing(tmp_path):
    text = rr.build_final_report(tmp_path / "r", {}).read_text(encoding="utf-8")
    assert "No calibration fit yet." in text and "The data check has not been run." in text


def test_driver_fit_unit_and_generic_profile(tmp_path):
    """The driver's S6 output gives out_dir = fits/<unit>/ (acceptance.json there, fit products in fit/); a generic fit
    writes calibration_v2_1.json and the baseline as uncalibrated_* (found on the old device, 2026-12-07)."""
    unit = tmp_path / "fits" / "rig__setting__abc"
    d = fit_dir(unit / "fit")
    cal = json.loads((d / "calibration_v2.json").read_text())
    (d / "calibration_v2.json").unlink()
    (d / "calibration_v2_1.json").write_text(json.dumps({**cal, "device": None, "rig_id": "calf_hk_old",
                                                         "setting_id": "uhd_20"}))
    text = (d / "predictions.csv").read_text().replace("d3_baseline_angle_deg", "uncalibrated_angle_deg")
    (d / "predictions.csv").write_text(text)
    ev = json.loads((d / "evaluation.json").read_text())
    (d / "evaluation.json").write_text(json.dumps({"v2_training_only": ev["v2_training_only"],
                                                   "uncalibrated_baseline": ev["d3_baseline"]}))
    (unit / "acceptance.json").write_text(json.dumps({"status": "provisional", "criteria": []}))
    f = rr.load_fit_dir(unit)
    assert f["acceptance"]["status"] == "provisional"
    s = rr.fit_summary(f)
    assert s["setting"] == "uhd_20" and s["base_all"]["n"] == 29 and s["base_heldout"]["median_deg"] == 6.0
    index = rr.build_final_report(tmp_path / "report", {"campaign": "t", "fits": [
        {"rig_id": "calf_hk_old", "setting_id": "uhd_20", "out_dir": str(unit),
         "acceptance_json": str(unit / "acceptance.json")}]})
    assert "could not be read" not in index.read_text(encoding="utf-8")


def test_a_failed_check_is_never_reported_as_zero_pictures(tmp_path):
    """T30: the data check's board engine died (2026-12-03: a worker process crashed) -> 'the check stopped', with a
    retry action, never '0 usable pictures from 0'."""
    failed = {**board(views=0), "check_failed": True, "error": "BrokenProcessPool: A process in the pool died",
              "n_sampled": 1005, "status_counts": {"not_found": 1005}}
    v = rr.checkerboard_verdict(failed)
    assert v["status"] == "check_failed" and v["check_failed"] and v["instructions"] == [rr.CHECK_AGAIN]
    assert not any("0 usable" in m or "0 from 0" in m for m in v["missing"])
    verdict = rr.build_verdict([failed], [])
    e = verdict["settings"]["my_rig/wide"]
    assert e["verdict"] == "insufficient" and e["checkerboard"]["check_failed"]
    rr.write_precheck_report(tmp_path, [failed], [], verdict)
    html = (tmp_path / "report.html").read_text(encoding="utf-8")
    assert "the check stopped with an error" in html and "usable pictures out of" not in html
    assert "Check my data again" in html
