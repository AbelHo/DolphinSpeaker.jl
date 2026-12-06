"""T29 v4: the driver's default fit protocol (preregistration_generic_v4) and the earlier review's marks shown as pre-marks
when a session is prepared again (other pictures chosen). Fast, no media.
    .venv/bin/python -I -m pytest -p no:cacheprovider -q test/calibrate_rig/driver/test_t29_v4.py
"""
import csv
import json
import sys
from pathlib import Path
from types import SimpleNamespace

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "tools"))

import calibrate_rig as cr  # noqa: E402
import clicker_session_v2 as cs  # noqa: E402

FRAME_FIELDS = ["frame_id", "video_file", "frame_index", "frame_pts_s", "video_global_time_s", "image_path", "width", "height"]


def _csv(path, rows, fields):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


def _frame(fid, video, k):
    return {"frame_id": fid, "video_file": video, "frame_index": k, "frame_pts_s": k * 0.05, "video_global_time_s": k * 0.05,
            "image_path": "", "width": 64, "height": 48}


def _sessions(root, video):
    old = root / "sessions" / "uhd_20_01__aaaa" / "calf_hk_old"
    new = root / "sessions" / "uhd_20_01__bbbb" / "calf_hk_old"
    for d in (old, new):
        d.mkdir(parents=True)
    # earlier review: frames 20, 24, 28 visible (x = 100, 140, 180), 40 absent; click E1 on frame 20, E9 on frame 40
    _csv(old / "frames.csv", [_frame(f"o{k}", video, k) for k in (20, 24, 28, 40)], FRAME_FIELDS)
    ann = [{"frame_id": "o20", "x": 100, "y": 50, "visibility": "visible", "medium": "underwater", "uncertainty_px": 20, "note": "",
            "annotator": "human:abel"},
           {"frame_id": "o24", "x": 140, "y": 54, "visibility": "visible", "medium": "underwater", "uncertainty_px": 20, "note": "",
            "annotator": "human:abel"},
           {"frame_id": "o28", "x": 180, "y": 58, "visibility": "visible", "medium": "underwater", "uncertainty_px": 20, "note": "",
            "annotator": "human:abel"},
           {"frame_id": "o40", "x": "", "y": "", "visibility": "absent", "medium": "underwater", "uncertainty_px": "", "note": "",
            "annotator": "human:abel"}]
    _csv(old / "annotations.csv", ann, list(ann[0]))
    _csv(old / "events.csv", [{"event_id": "E1", "frame_id": "o20"}, {"event_id": "E9", "frame_id": "o40"}], ["event_id", "frame_id"])
    (old / "human_confirmation.json").write_text("{}")
    # new preparation: frames 24 (same picture), 26 (between 24 and 28), 44 (click E9, picture 0.2 s later), 60 (nothing)
    _csv(new / "frames.csv", [_frame(f"n{k}", video, k) for k in (24, 26, 44, 60)], FRAME_FIELDS)
    _csv(new / "events.csv", [{"event_id": "E9", "frame_id": "n44"}, {"event_id": "E5", "frame_id": "n60"}], ["event_id", "frame_id"])
    return old, new


def test_default_fit_protocol_is_generic_4():
    v4 = json.loads(cr.GENERIC_FIT_PREREG.read_text())
    assert v4["protocol"]["version"] == cr.GENERIC_V4_PROTOCOL and v4["amends"] == "preregistration_generic_v3.json"
    c = SimpleNamespace(options={}, fit_preregistration=lambda rid: cr.GENERIC_FIT_PREREG)
    assert cr.Campaign.gate_closure_s(c, "calf_hk_old") == 0.5 / 192000          # the gate as generic-3
    assert cr.Campaign.board_options(c, "calf_hk_old") == ["--lens-rule", "generic-2", "--max-views", "100"]   # lens files unchanged


def test_previous_marks(tmp_path):
    video = str(tmp_path / "cam.mkv")
    old, new = _sessions(tmp_path, video)
    r = cs.previous_marks_2(new, [old])
    assert r["same_picture"] == 1 and r["between_pictures"] == 1 and r["same_click"] == 1 and r["none"] == 1 and r["n_frames"] == 4
    rows = {x["frame_id"]: x for x in cs.read_csv(new / "prelabels.csv")}
    assert float(rows["n24"]["x"]) == 140 and "same picture" in rows["n24"]["note"]
    assert float(rows["n26"]["x"]) == 160 and float(rows["n26"]["y"]) == 56 and "between" in rows["n26"]["note"]
    assert rows["n44"]["visibility"] == "absent" and "200 ms earlier" in rows["n44"]["note"]
    assert "n60" not in rows and all(x["annotator"] == "previous-review:human:abel" for x in rows.values())
    assert cs.previous_marks_2(new, [old]) is None                                   # never overwritten
    items = {it["frame_id"]: it for it in cs._items(new)}                            # the review screen shows them
    assert items["n24"]["pre"]["x"] == 140 and items["n24"]["pre"]["vis"] == "visible"


def test_previous_marks_only_from_finished_human_reviews(tmp_path):
    video = str(tmp_path / "cam.mkv")
    old, new = _sessions(tmp_path, video)
    (old / "human_confirmation.json").unlink()
    assert cs.previous_marks_2(new, [old]) is None and not (new / "prelabels.csv").exists()


def test_driver_finds_the_earlier_review(tmp_path):
    video = str(tmp_path / "cam.mkv")
    old, new = _sessions(tmp_path, video)
    c = SimpleNamespace(work_dir=tmp_path)
    r = cr.Campaign._previous_marks_2(c, {"session_dir": str(new)})
    assert r["same_picture"] == 1 and r["sources"] == [str(old)]
    assert cr.Campaign._previous_marks_2(c, {"session_dir": str(new)}) is None      # pre-marks exist now
    assert cr.Campaign._previous_marks_2(c, {"session_dir": str(old)}) is None      # a finished review is left alone
