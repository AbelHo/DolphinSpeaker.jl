"""Tests of the dolphin spot check (tools/calibrate_rig_spotcheck.py), the driver's S8 spot check and the app's
tick route. No Julia, no real data.

    .venv/bin/python -I -m pytest -p no:cacheprovider -q tools/test_calibrate_rig_spotcheck.py
"""
import csv
import json
import shutil
import subprocess
import sys
import threading
import urllib.error
import urllib.request
from pathlib import Path

import pytest

TOOLS = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOLS))

import calibrate_rig as cr  # noqa: E402
import calibrate_rig_reports as reports  # noqa: E402
import calibrate_rig_spotcheck as sc  # noqa: E402
from test_calibrate_rig import RIG4, data_root  # noqa: E402,F401
from test_calibrate_rig_app import recordings, served  # noqa: E402,F401

needs_ffmpeg = pytest.mark.skipif(shutil.which("ffmpeg") is None or shutil.which("ffprobe") is None,
                                  reason="needs ffmpeg and ffprobe")
METHOD = sc.DEFAULT_METHOD


def row(i, t, *, status="ok", snr=30.0, closure=0.2, closure_ok="true", train=12, px=100.0, py=80.0, frame=None, in_video="true",
        kind="impulsive"):
    return {"row": i, "frame": int(t * 10) if frame is None else frame, "time_s": t + 9.0, "t_video_s": t, "in_video": in_video,
            "kind": kind, "status": status, "closure_ok": closure_ok, "closure_samples": closure, "residual_samples": "NaN",
            "snr_db": snr, "level_db": snr - 40, "train_size": train, "px": px, "py": py, "uncertainty_px": 12.0}


# ---------------------------------------------------------------- selection

def test_only_acoustically_good_sounds_are_used():
    rows = [row(1, 1), row(2, 2, status="impossible_tdoa"), row(3, 3, status="nonfinite_tdoa"), row(4, 4, closure_ok="false"),
            row(5, 5, train=0), row(6, 6, in_video="false"), row(7, 7, kind="tonal"), row(8, 8, status="behind_camera", px="NaN"),
            row(9, 9, status="outside_image", px=5000), row(10, 10, closure_ok="")]   # N != 3: no closure gate
    assert [r["row"] for r in sc.good_detections(rows)] == [1, 8, 9, 10]


def test_picks_spread_evenly_over_time_and_take_the_best_of_each_part():
    # 300 s: loud sounds crowd the start, quiet ones later; a silent first minute
    rows = []
    for i in range(600):
        t = 60 + i * 0.4
        rows.append(row(i, t, snr=60 - 0.05 * i, closure=0.1 + (i % 7) * 0.1))
    picks, info = sc.select_picks(rows, n=30, bins=15)
    assert len(picks) == 30 and info["per_bin"] == 2 and info["from_s"] == 60
    times = [r["t_video_s"] for r in picks]
    width = (info["to_s"] - info["from_s"]) / 15
    assert sorted(set(int(min(14, (t - 60) / width)) for t in times)) == list(range(15))      # every part is shown
    assert all(abs(a - b) >= sc.MIN_SPACING_S for i, a in enumerate(times) for b in times[i + 1:])
    # within a part, the louder (here: earlier) ones
    assert all((t - 60) % width < width / 2 for t in times)
    # a chosen range, and silent parts give nothing
    picks, info = sc.select_picks(rows, n=30, bins=15, t_from=0, t_to=300)
    assert 0 < len(picks) < 30 and min(r["t_video_s"] for r in picks) >= 60
    assert sc.select_picks([], n=30, bins=15)[0] == []


def test_selection_never_depends_on_where_the_dot_lands():
    base = [row(i, i * 0.7, snr=20 + (i * 13) % 31, closure=((i * 7) % 11) / 20) for i in range(200)]
    moved = [dict(r, px=-5000 + 97 * r["row"], py=99999, status="outside_image" if r["row"] % 2 else "behind_camera") for r in base]
    a = [r["row"] for r in sc.select_picks(base)[0]]
    b = [r["row"] for r in sc.select_picks(moved)[0]]
    assert a == b and len(a) == 30


def test_frame_location_over_chapters():
    fm = {"fps": 10, "chapters": [{"path": "a", "cum_frames_before": 0}, {"path": "b", "cum_frames_before": 100}]}
    assert sc.locate_frame(fm, 99)[0]["path"] == "a" and sc.locate_frame(fm, 99)[1] == 99
    assert sc.locate_frame(fm, 100) == (fm["chapters"][1], 0)
    assert sc.seek_time(0.0, 0.0, 0, 10) == 0.0 and abs(sc.seek_time(0.5, 0.5, 7, 10) - 0.65) < 1e-9


# ---------------------------------------------------------------- gallery, ticks, report

def make_results(tmp_path):
    """A runner results folder: two chapters whose frames differ in brightness, and a status table."""
    res = tmp_path / "results" / "rec"
    res.mkdir(parents=True)
    chapters = []
    for k in range(2):
        v = tmp_path / f"chapter{k}.mp4"
        # frame n of chapter k has grey level 20 + 2 (n + 50 k)
        subprocess.run(["ffmpeg", "-v", "error", "-nostdin", "-y", "-f", "lavfi", "-i", "color=c=black:s=320x240:r=10:d=5",
                        "-vf", f"geq=lum='20+2*(N+{50 * k})':cb=128:cr=128", "-c:v", "libx264", "-g", "25", "-pix_fmt", "yuv420p",
                        str(v)], check=True)
        chapters.append({"path": str(v), "cum_frames_before": 50 * k, "n_frames": 50, "first_pts_s": 0.0})
    (res / "frame_map.json").write_text(json.dumps({"fps": 10.0, "chapters": chapters}))
    (res / "calibration_used.json").write_text(json.dumps({"calibration_path": "/x/profile.json",
                                                           "warnings": ["FORCED: using profile.json although it was refused"]}))
    rows = [row(i + 1, i * 0.3 + 0.05, frame=int((i * 0.3 + 0.05) * 10), px=60 + 5 * i, py=100) for i in range(32)]
    rows[3]["px"], rows[3]["status"] = 900.0, "outside_image"
    with open(res / f"{METHOD}_status.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    return res


@needs_ffmpeg
def test_gallery_pictures_offpicture_list_ticks_and_report(tmp_path):
    import cv2
    res = make_results(tmp_path)
    m = sc.spotcheck(res.parent, n=30, bins=10)                       # the parent folder is enough
    out = res / "spotcheck"
    assert m["out_dir"] == str(out) and (out / "index.html").is_file()
    shown = [p for p in m["picks"] if p["image"]]
    off = [p for p in m["picks"] if not p["image"]]
    assert m["counts"]["good"] == 32 and m["counts"]["good_in_picture"] == 31
    assert len(shown) == m["counts"]["picks_in_picture"] and all(p["reason"] == "outside the picture" for p in off)
    assert len(shown) > 5 and any("FORCED" in w for w in m["warnings"])
    # each picture is exactly the frame of its pick (also in the second chapter), with the dot on it
    for p in (shown[0], shown[-1]):
        img = cv2.imread(str(out / p["image"]))
        assert img.shape[1] == 960
        grey = float(img[20:60, 20:60].mean())
        expected = (20 + 2 * p["frame"] - 16) * 255 / 219            # limited-range luma to RGB
        assert abs(grey - expected) < 1.5, (p["frame"], grey, expected)
        x, y = int(round(p["px"] * 3)), int(round(p["py"] * 3))
        assert img[y, x, 2] > 180 and img[y, x, 1] < 90              # red dot
    assert shown[-1]["frame"] >= 50
    page = (out / "index.html").read_text(encoding="utf-8")
    assert "land in the picture" in page and "never by where the dot lands" in page and "data:image/jpeg" in page

    assert sc.hit_rate(out)["text"].startswith("Not judged yet")
    sc.save_answer(out, shown[0]["id"], "yes")
    sc.save_answer(out, shown[1]["id"], "no")
    sc.save_answer(out, shown[2]["id"], "unsure")
    rate = sc.hit_rate(out)
    assert (rate["yes"], rate["no"], rate["unsure"], rate["answered"]) == (1, 1, 1, 3)
    assert "1 of 3 judged pictures" in rate["text"] and "not judged yet" in rate["text"]
    sc.save_answer(out, shown[2]["id"], "")
    assert sc.hit_rate(out)["answered"] == 2
    with pytest.raises(ValueError):
        sc.save_answer(out, "nope:1", "yes")
    with pytest.raises(ValueError):
        sc.save_answer(out, shown[0]["id"], "maybe")
    section = reports._smoke_section({"rig_id": "gopro_d3_A", "res_dir": str(res.parent), "spotcheck": str(out)}, tmp_path)
    assert "1 of 2 judged pictures" in section and "On a dolphin" in section and "data:image/jpeg" in section
    # ticks survive a rebuild
    sc.spotcheck(res, n=30, bins=10)
    assert sc.hit_rate(out)["answered"] == 2

    # command line server
    server = sc.make_server(out)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{server.server_address[1]}"
    opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
    try:
        assert opener.open(base + "/index.html", timeout=20).status == 200
        req = urllib.request.Request(base + "/answer", data=json.dumps({"pick": shown[3]["id"], "answer": "yes"}).encode(),
                                     headers={"Content-Type": "application/json"})
        assert opener.open(req, timeout=20).status == 200
        assert sc.load_answers(out)[shown[3]["id"]] == "yes"
        with pytest.raises(urllib.error.HTTPError):
            opener.open(urllib.request.Request(base + "/answer", data=b"pick=1"), timeout=20)
    finally:
        server.shutdown()
        server.server_close()


def test_missing_results_are_a_plain_message(tmp_path):
    with pytest.raises(ValueError, match="What to do"):
        sc.spotcheck(tmp_path)


# ---------------------------------------------------------------- driver and app (simulated)

def finish_reviews(c):
    c.advance()
    for t in c.review_targets():
        assert c.finish_review(t["session_dir"], "abel")["ok"]
    return c.advance()


@needs_ffmpeg
def test_driver_spotcheck_stage_and_report_with_ticks(tmp_path, data_root):  # noqa: F811
    dolphin = tmp_path / "dolphin"
    dolphin.mkdir()
    c = cr.open_campaign(tmp_path / "work", paths=[data_root], rig=RIG4,
                         options={"simulate": True, "smoke": str(dolphin)})
    st = finish_reviews(c)
    status = {s["id"]: s["status"] for s in st["stages"]}
    assert status["S8_smoke"] == "done" and status["S9_report"] == "done", c.checklist()
    out = c.stage("S8_smoke")["outputs"]
    assert out["mode"] == "spotcheck"
    run = next(iter(out["runs"].values()))
    assert run["folder"] == str(dolphin) and Path(run["spotcheck"], "index.html").is_file()
    assert any(i["id"].startswith("S8.") and i["title"].startswith("Spot check ready") for i in c.detail_items())
    def full_report():      # the simulated run writes a short stand-in page; the real S9 builder, on its test-run entries
        spec = {"smoke": c.report_spec()["smoke"]}
        return reports.build_final_report(tmp_path / "full_report", spec).read_text(encoding="utf-8")

    page = full_report()
    assert "Spot check on a dolphin recording" in page and "Not judged yet" in page
    # ticking changes the report on the next Continue, and only the report
    runs8, runs9 = c.stage("S8_smoke")["runs"], c.stage("S9_report")["runs"]
    c.advance()
    assert c.stage("S9_report")["runs"] == runs9
    picks = json.loads(Path(run["spotcheck"], "spotcheck.json").read_text())["picks"]
    sc.save_answer(run["spotcheck"], picks[0]["id"], "yes")
    c.advance()
    assert c.stage("S8_smoke")["runs"] == runs8 and c.stage("S9_report")["runs"] == runs9 + 1
    assert "1 of 1 judged pictures" in full_report()
    # the full test run stays available
    c.set_options(smoke_mode="full")
    c.advance()
    assert c.stage("S8_smoke")["outputs"]["mode"] == "full"
    with pytest.raises(ValueError):
        c.set_options(smoke_mode="other")


def test_spotcheck_script_has_no_paths_and_one_julia_process(tmp_path):
    hooks_calls = []

    class Fake:
        work_dir = tmp_path
        options = {"smoke_method": METHOD, "smoke_n": 30, "smoke_force": False}

        def run_job(self, name, cmd, **kw):
            hooks_calls.append(cmd)
            for cfg in cmd[-2:]:
                d = Path(cfg).parent
                if d.name == "a":
                    cr.write_json(d / "spotcheck_status.json", {"status": "done", "results_dir": str(d / "rec")})
                else:
                    cr.write_json(d / "spotcheck_status.json", {"status": "failed", "message": "No calibration is installed. What to do: x"})

        def call_in_process(self, module, func, kwargs, **kw):
            assert (module, func) == ("calibrate_rig_spotcheck", "spotcheck") and kwargs["n"] == 30

    runs = [(str(tmp_path / "rig.json"), {"rig_id": r, "sound_speed_m_s": None}, str(tmp_path), str(tmp_path / d), None)
            for r, d in (("gopro_d3_A", "a"), ("gopro_d3_B", "b"))]
    out = cr.Hooks(Fake()).spotcheck_many(runs)
    assert len(hooks_calls) == 1 and out[str(tmp_path / "a")] is None
    assert "What to do" in out[str(tmp_path / "b")].message
    cfg = json.loads((tmp_path / "a" / "spotcheck_config.json").read_text())
    assert cfg["method"] == METHOD and cfg["force"] is False
    assert str(tmp_path) not in cr.SPOTCHECK_SCRIPT and "ARGS" in cr.SPOTCHECK_SCRIPT


@needs_ffmpeg
def test_app_spotcheck_ticks(served, recordings):  # noqa: F811
    cid = served.post("/api/new", {"paths": [str(recordings / "board")]})["id"]
    served.wait(cid)
    wd = served.app.work_dir(cid)
    d = wd / "smoke" / "run1" / "spotcheck"
    d.mkdir(parents=True)
    (d / "spotcheck.json").write_text(json.dumps({"picks": [{"id": "m:1", "in_picture": True}]}))
    (d / "index.html").write_text("<p>gallery</p>")
    # T28/I17: the gallery is served on the files origin, with the file token (never the app token)
    code, body = served.raw(f"{served.app.files_base}/files/{served.app.file_token}/{cid}/smoke/run1/spotcheck/index.html")
    assert code == 200 and b"gallery" in body
    assert served.raw(f"/files/{served.app.token}/{cid}/smoke/run1/spotcheck/index.html")[0] == 404   # not on the app origin
    r = served.post("/api/spotcheck/answer", {"id": cid, "folder": "smoke/run1/spotcheck", "pick": "m:1", "answer": "yes"})
    assert r["ok"] and "1 of 1" in r["text"] and sc.load_answers(d) == {"m:1": "yes"}
    served.post("/api/spotcheck/answer", {"id": cid, "folder": "../../..", "pick": "m:1", "answer": "yes"}, expect=404)
    served.post("/api/spotcheck/answer", {"id": cid, "folder": "smoke/run1/spotcheck", "pick": "zz", "answer": "yes"}, expect=400)
