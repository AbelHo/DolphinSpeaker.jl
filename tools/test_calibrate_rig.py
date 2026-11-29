"""Tests of tools/calibrate_rig.py (T15 driver) on synthetic folders generated with ffmpeg at test time.

Run:  .venv/bin/python -I -m pytest -q tools/test_calibrate_rig.py test/calibrate_rig/driver
Needs ffmpeg/ffprobe. No real data, no Julia; the stage implementations are SimulatedHooks or fakes.
"""
import re
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import calibrate_rig as cr  # noqa: E402

pytestmark = pytest.mark.skipif(shutil.which("ffmpeg") is None or shutil.which("ffprobe") is None,
                                reason="needs ffmpeg and ffprobe")


def ff(*args):
    subprocess.run(["ffmpeg", "-v", "error", "-y", *map(str, args)], check=True)


def make_video(path, seconds=3, audio=True, size="320x240", tags=()):
    path.parent.mkdir(parents=True, exist_ok=True)
    cmd = ["-f", "lavfi", "-i", f"testsrc=size={size}:rate=25:duration={seconds}"]
    if audio:
        cmd += ["-f", "lavfi", "-i", f"sine=frequency=1000:duration={seconds}", "-c:a", "aac", "-shortest"]
    else:
        cmd += ["-an"]
    meta = []
    for k, v in tags:
        meta += ["-metadata", f"{k}={v}"]
    fmt = ["-f", "mp4"] if path.suffix.lower() not in (".mov", ".mp4", ".mkv") else []
    ff(*cmd, "-c:v", "libx264", "-pix_fmt", "yuv420p", *meta, "-movflags", "use_metadata_tags", *fmt, path)


def make_flac4(path, seconds=3, creation="2026-01-01T10:00:00"):
    path.parent.mkdir(parents=True, exist_ok=True)
    expr = "|".join(f"0.1*sin(2*PI*{f}*t)" for f in (440, 550, 660, 770))
    ff("-f", "lavfi", "-i", f"aevalsrc={expr}:s=48000:d={seconds}", "-metadata", f"creation_time={creation}", path)


def make_bwf(path, seconds, time_reference, otime, channels=4):
    path.parent.mkdir(parents=True, exist_ok=True)
    ff("-f", "lavfi", "-i", f"aevalsrc={'|'.join(['0'] * channels)}:s=48000:d={seconds}", "-c:a", "pcm_s16le",
       "-write_bext", "1", "-metadata", f"time_reference={time_reference}", "-metadata", "origination_date=2026-01-01",
       "-metadata", f"origination_time={otime}", path)


RIG4 = {
    "schema_version": "calibrate_rig/rig/1", "rig_id": "test_rig4", "label": "Test camera + 4 hydrophones",
    "camera": {"name": "Test camera", "match": {},
               "settings": [{"id": "s320", "label": "320x240", "match": {"width": 320, "height": 240}}]},
    "array": {"array_id": "tetra", "sensors": [
        {"id": "a", "position_m": [0.1, 0.0, 0.0], "recorder_channel": 1},
        {"id": "b", "position_m": [-0.1, 0.0, 0.0], "recorder_channel": 2},
        {"id": "c", "position_m": [0.0, 0.1, 0.0], "recorder_channel": 3},
        {"id": "d", "position_m": [0.0, 0.0, 0.1], "recorder_channel": 4}],
        "reference": "a", "recorder": {"name": "test", "n_channels": 4, "sample_rate_hz": None}},
    "source": {"kind": "clicker", "band_hz": None, "threshold": None, "min_spacing_s": None},
    "sync": {"method": "camera_audio"}, "sound_speed_m_s": None,
    "frames": {"array": "x_right_y_up_z_forward", "camera": "x_right_y_up_z_forward"}}


@pytest.fixture(scope="session")
def data_root(tmp_path_factory):
    root = tmp_path_factory.mktemp("recordings")
    # clicker session: non-GoPro video with audio + a 4-channel FLAC, same time
    make_video(root / "clicker_day1" / "cam.mov", tags=(("make", "TestCam"), ("model", "X1"),
                                                        ("creation_time", "2026-01-01T10:00:00Z")))
    make_flac4(root / "clicker_day1" / "array.flac")
    # checkerboard: video only, GoPro-style chapter names (no GPMF) -> one recording
    make_video(root / "board_day1" / "GH010042.MP4", seconds=2, audio=False)
    make_video(root / "board_day1" / "GH020042.MP4", seconds=1, audio=False)
    make_video(root / "board_day1" / "GH010043.MP4", seconds=1, audio=False)
    (root / "board_day1" / "notes.txt").write_text("board 9x6, 30 mm\n")
    # recorder split into two BWF parts with contiguous timecode, plus a video
    make_video(root / "chained" / "cam2.mp4", seconds=4, tags=(("creation_time", "2026-01-01T10:00:10Z"),))
    make_bwf(root / "chained" / "take_0001.wav", 2, 480000, "10:00:10")
    make_bwf(root / "chained" / "take_0002.wav", 2, 480000 + 2 * 48000, "10:00:12")
    # junk with odd extensions
    junk = root / "junk"
    junk.mkdir()
    (junk / "empty.bin").write_bytes(b"")
    (junk / "data.xyz").write_bytes(os.urandom(4096))
    ff("-f", "lavfi", "-i", "testsrc=size=64x48:rate=1:duration=1", "-frames:v", "1", junk / "still.jpg")
    (junk / ".DS_Store").write_bytes(b"\x00\x00\x00\x01Bud1" + os.urandom(64))
    # a real video with a strange extension, in its own folder -> a checkerboard folder
    make_video(root / "odd_ext" / "clip.weird", seconds=1, audio=False)
    # an mp3 with cover art = audio only
    (root / "music").mkdir()
    ff("-f", "lavfi", "-i", "sine=frequency=500:duration=1", "-f", "lavfi", "-i", "color=c=red:s=32x32:d=1",
       "-map", "0:a", "-map", "1:v", "-frames:v", "1", "-c:v", "mjpeg", "-disposition:v", "attached_pic",
       root / "music" / "song.mp3")
    return root


@pytest.fixture(scope="session")
def inventory(data_root):
    return cr.discover([data_root])


def by_name(inv, name):
    return next(f for f in inv.files if f["name"] == name)


# ---------------------------------------------------------------- discovery

def test_classification_any_extension(inventory):
    kinds = {f["name"]: (f["kind"], f.get("reason")) for f in inventory.files}
    assert kinds["cam.mov"][0] == "video"
    assert kinds["array.flac"][0] == "audio"
    assert kinds["clip.weird"][0] == "video"           # classified by content, not extension
    assert kinds["song.mp3"][0] == "audio"             # cover art is not a video
    assert kinds["still.jpg"] == ("skipped", "a still image, not a video")
    assert kinds["empty.bin"] == ("skipped", "empty file")
    assert kinds["data.xyz"][0] == "skipped" and kinds["notes.txt"][0] == "skipped"
    assert kinds[".DS_Store"][0] == "skipped"
    assert by_name(inventory, "array.flac")["channels"] == 4
    assert by_name(inventory, "cam.mov")["camera_key"] == "TestCam|X1"
    assert by_name(inventory, "GH010042.MP4")["camera_key"].startswith("unnamed:320x240")
    assert {s["path"] for s in inventory["skipped"]} == {f["path"] for f in inventory.skipped_files}


def test_discovery_writes_nothing(data_root):
    before = sorted(p for p in data_root.rglob("*"))
    cr.discover([data_root])
    assert sorted(p for p in data_root.rglob("*")) == before


def test_recordings_are_chained(inventory):
    recs = {tuple(r["names"]): r for r in inventory.recordings}
    assert ("GH010042.MP4", "GH020042.MP4") in recs                       # GoPro chapters
    assert recs[("GH010042.MP4", "GH020042.MP4")]["chained_by"] == "camera chapters"
    assert ("GH010043.MP4",) in recs                                       # another recording
    assert recs[("take_0001.wav", "take_0002.wav")]["chained_by"] == "recorder timecode"
    assert abs(recs[("take_0001.wav", "take_0002.wav")]["duration_s"] - 4.0) < 0.05


def test_sessions_grouped_by_folder(inventory):
    kinds = {Path(s["folder"]).name: s["kind"] for s in inventory.sessions}
    assert kinds["clicker_day1"] == "clicker"
    assert kinds["chained"] == "clicker"
    assert kinds["board_day1"] == "checkerboard"
    assert kinds["odd_ext"] == "checkerboard"
    assert kinds["music"] == "audio_only"
    assert "junk" not in kinds
    clicker = next(s for s in inventory.sessions if Path(s["folder"]).name == "clicker_day1")
    assert clicker["pairing"] == "times overlap" and len(clicker["audio"]) == 1


def test_chain_numbered_parts_without_timecode():
    def f(name, start, dur):
        return {"kind": "audio", "name": name, "path": name, "folder": "/x", "channels": 4, "sample_rate_hz": 48000,
                "start": start, "duration_s": dur}
    chains = cr.chain_recordings([f("rec_0002.wav", "2026-01-01T10:01:00", 30), f("rec_0001.wav", "2026-01-01T10:00:30", 30),
                                  f("other.wav", "2026-01-01T12:00:00", 5)])
    names = sorted([c["name"] for c in ch] for ch in chains)
    assert ["rec_0001.wav", "rec_0002.wav"] in names and ["other.wav"] in names


def test_pairing_ignores_edge_overlap():
    v = {"id": "v", "kind": "video", "folder": "/f", "start": "2026-01-01T10:00:00", "end": "2026-01-01T10:10:00",
         "duration_s": 600}
    a1 = {"id": "a1", "kind": "audio", "folder": "/f", "start": "2026-01-01T09:55:00", "end": "2026-01-01T10:00:02",
          "duration_s": 302}
    a2 = {"id": "a2", "kind": "audio", "folder": "/f", "start": "2026-01-01T10:00:05", "end": "2026-01-01T10:09:00",
          "duration_s": 535}
    sessions, notes = cr.group_sessions([v, a1, a2])
    assert [s["audio"] for s in sessions] == [["a2"]]
    assert any(n["kind"] == "unused_audio" and n["audio"] == ["a1"] for n in notes)


# ---------------------------------------------------------------- rigs

def test_check_rig_messages():
    assert cr.check_rig(RIG4) == []
    bad = json.loads(json.dumps(RIG4))
    bad["array"]["sensors"] = bad["array"]["sensors"][:2]
    assert any("At least 3" in m for m in cr.check_rig(bad))
    line = json.loads(json.dumps(RIG4))
    for i, s in enumerate(line["array"]["sensors"]):
        s["position_m"] = [0.1 * i, 0.0, 0.0]
    assert any("one line" in m for m in cr.check_rig(line))
    assert set(cr.list_rig_presets()) >= {"gopro_d3_A", "gopro_d3_B"}
    for rig in cr.list_rig_presets().values():
        assert cr.check_rig(rig) == []


def test_new_rig_template_from_identity(inventory):
    t = cr.new_rig_template(by_name(inventory, "cam.mov")["identity"], n_channels=4)
    assert t["camera"]["match"] == {"make": "TestCam", "model": "X1"}
    assert t["camera"]["settings"][0]["match"] == {"width": 320, "height": 240, "fps": 25.0}
    assert t["array"]["recorder"]["n_channels"] == 4


# ---------------------------------------------------------------- campaign / state machine

def sim_campaign(tmp_path, data_root, rig=RIG4, **opts):
    return cr.open_campaign(tmp_path / "work", paths=[data_root], rig=rig,
                            options={"simulate": True, "smoke": False, **opts})


def test_work_dir_never_inside_sources(data_root):
    with pytest.raises(ValueError, match="never writes into the recording folders"):
        cr.open_campaign(data_root / "clicker_day1" / "work", paths=[data_root])


def test_default_work_dir_under_calf_root(data_root, tmp_path, monkeypatch):
    monkeypatch.delenv("CALIBRATE_RIG_WORK_ROOT", raising=False)
    monkeypatch.setenv("CALF_ROOT", str(tmp_path / "calf"))
    c = cr.open_campaign(paths=[data_root], options={"simulate": True})
    assert c.work_dir == (tmp_path / "calf/upload/results/calibrate_rig" / cr.campaign_name_for([data_root])).resolve()
    assert cr.open_campaign(paths=[data_root]).work_dir == c.work_dir      # same folders -> same campaign


def test_unknown_camera_needs_person_then_rig_resolves(tmp_path, data_root):
    c = cr.open_campaign(tmp_path / "work", paths=[data_root], options={"simulate": True})
    st = c.advance(until="S0_discover")
    assert st["stages"][0]["status"] == "needs_person"
    unk = [i for i in c.checklist() if i["title"] == "Unknown camera: please name it"]
    assert len(unk) >= 2                                   # TestCam|X1, the unnamed 320x240 camera, ...
    assert all(i["level"] == "MISSING" and i["form"]["kind"] == "new_rig" for i in unk)
    tm = next(i for i in unk if i["form"]["camera_key"] == "TestCam|X1")["form"]["template"]
    assert tm["array"]["recorder"]["n_channels"] == 4      # from the paired FLAC
    assert c.set_rig(RIG4)["problems"] == []
    st = c.advance(until="S0_discover")
    assert st["stages"][0]["status"] == "done", c.checklist()


def test_wrong_channel_count_is_a_fail(tmp_path, data_root):
    rig = json.loads(json.dumps(RIG4))
    rig["array"]["recorder"]["n_channels"] = 5
    c = sim_campaign(tmp_path, data_root, rig=rig)
    c.advance(until="S0_discover")
    assert c.stage("S0_discover")["status"] == "failed"
    fails = [i for i in c.checklist() if i["level"] == "FAIL"]
    assert any("Wrong number of sound channels" in i["title"] for i in fails)


def test_full_simulated_flow_resume_and_review(tmp_path, data_root):
    c = sim_campaign(tmp_path, data_root)
    st = c.advance()
    status = {s["id"]: s["status"] for s in st["stages"]}
    assert status["S0_discover"] == "done" and status["S3_prepare"] == "done"
    assert status["S5_review"] == "needs_person" and status["S6_fit"] == "pending"
    assert (c.work_dir / "precheck" / "verdict.json").is_file()
    targets = c.review_targets()
    assert len(targets) == 2 and not any(t["ingested"] for t in targets)
    assert all(t["review_command"][-2] == "review" for t in targets)
    # reopen from disk: same state, nothing reruns
    finished = {s: c.stage(s)["runs"] for s in cr.STAGES[:5]}
    c2 = cr.open_campaign(c.work_dir)
    assert c2.status()["stages"][5]["status"] == "needs_person"
    c2.advance()
    assert {s: c2.stage(s)["runs"] for s in cr.STAGES[:5]} == finished
    # finish review: errors are plain, success counts down
    assert not c2.finish_review(targets[0]["session_dir"], "")["ok"]
    assert "not one of the sessions" in c2.finish_review(str(tmp_path), "abel")["message"]
    r = c2.finish_review(targets[0]["session_dir"], "abel")
    assert r["ok"] and r["remaining"] == 1
    r = c2.finish_review(targets[1]["session_dir"], "abel")
    assert r["ok"] and r["remaining"] == 0 and "press Continue" in r["message"]
    st = c2.advance()
    status = {s["id"]: s["status"] for s in st["stages"]}
    assert status["S5_review"] == "done" and status["S6_fit"] == "done" and status["S7_install"] == "done"
    assert status["S8_smoke"] == "skipped" and status["S9_report"] == "done" and st["finished"]
    assert (c2.work_dir / "report" / "index.html").is_file()
    page = (c2.work_dir / "report" / "index.html").read_text(encoding="utf-8")
    assert "<tr><td>Final report</td><td>Done</td>" in page and ">running<" not in page and ".." not in page
    cfgs = list((c2.work_dir / "fits").rglob("config_fit_acceptance.json"))
    assert cfgs and all(json.loads(p.read_text())["schema_version"] == cr.FIT_CONFIG_SCHEMA for p in cfgs)
    cfg = json.loads(cfgs[0].read_text())
    assert len(cfg["sessions"]) == 1 and cfg["lens_prior"] and cfg["stages"] == ["fit", "acceptance"]
    assert any(i["title"].startswith("Calibration installed") for i in c2.checklist())


def test_input_change_invalidation(tmp_path, data_root):
    c = sim_campaign(tmp_path, data_root)
    c.advance()
    fin = {s: c.stage(s).get("runs") for s in cr.STAGES}
    # an option that only S4 reads: S4 reruns, S0-S3 do not
    c.set_options(prelabel="off")
    c.advance()
    assert all(c.stage(s)["runs"] == fin[s] for s in cr.STAGES[:4])
    assert c.stage("S4_prelabel")["runs"] != fin["S4_prelabel"] and c.stage("S4_prelabel")["status"] == "skipped"
    # a new recording: S0 reruns and every later stage whose inputs changed reruns
    fin = {s: c.stage(s).get("runs") for s in cr.STAGES}
    extra = tmp_path / "extra_board"
    make_video(extra / "board2.mp4", seconds=1, audio=False)
    c = cr.open_campaign(c.work_dir, paths=[data_root, extra])
    c.advance(until="S2_intrinsics")
    assert c.stage("S0_discover")["runs"] != fin["S0_discover"]
    assert c.stage("S2_intrinsics")["runs"] != fin["S2_intrinsics"]
    # a changed rig invalidates preparation (new session dirs, old ones kept)
    old_dirs = {s["session_dir"] for s in c.stage("S3_prepare")["outputs"]["sessions"]}
    rig = json.loads(json.dumps(RIG4))
    rig["array"]["sensors"][3]["position_m"] = [0.0, 0.0, 0.12]
    c.set_rig(rig)
    c.advance(until="S3_prepare")
    new_dirs = {s["session_dir"] for s in c.stage("S3_prepare")["outputs"]["sessions"]}
    assert new_dirs and not (new_dirs & old_dirs) and all(Path(d).is_dir() for d in old_dirs)


def test_stub_stage_unavailable_is_plain_fail(tmp_path, data_root, monkeypatch):
    c = cr.open_campaign(tmp_path / "work", paths=[data_root], rig=RIG4, options={"smoke": False})
    monkeypatch.setattr(cr, "TOOLS", tmp_path / "no_tools")         # no T21/T22/T17 files there
    v = c.precheck()
    assert v["status"] == "failed"
    it = [i for i in v["items"] if i["title"].startswith("Not available yet")]
    assert it and it[0]["level"] == "FAIL" and "nothing is lost" in it[0]["action"]
    st = c.advance()
    s1 = next(s for s in st["stages"] if s["id"] == "S1_board_coverage")
    assert s1["status"] == "failed"


def test_interrupted_stage_recovers(tmp_path, data_root):
    c = sim_campaign(tmp_path, data_root)
    c.advance(until="S0_discover")
    c.state["stages"]["S1_board_coverage"]["status"] = "running"
    c.save()
    c2 = cr.open_campaign(c.work_dir)
    assert c2.stage("S1_board_coverage")["status"] == "failed"
    assert "Press Continue" in c2.stage("S1_board_coverage")["message"]


def test_busy_lock(tmp_path, data_root):
    c = sim_campaign(tmp_path, data_root)
    lock = cr.campaign_lock(c.work_dir)
    assert lock.try_acquire()
    try:
        assert c.is_busy()
        with pytest.raises(cr.CampaignBusy, match="already running"):
            c.advance()
        with pytest.raises(cr.CampaignBusy):
            cr.launch(c.work_dir, "advance")
    finally:
        lock.release()
    assert not c.is_busy()


def test_sync_and_exclusion_answers(tmp_path, data_root):
    c = sim_campaign(tmp_path, data_root)
    c.advance(until="S0_discover")
    plan = c.resolve()
    sid = plan["clickers"][0]["session_id"]
    c.set_sync(sid, "offset", offset_s=1.5)
    c.exclude_session(plan["clickers"][1]["session_id"])
    plan = c.resolve()
    assert len(plan["clickers"]) == 1 and plan["clickers"][0]["sync"] == {"method": "offset", "offset_s": 1.5}


# ---------------------------------------------------------------- checklist wording

JARGON = ("ffprobe", "gpmf", "tdoa", "json", "hash", "stage", "traceback", "exception", " none", " null")


def test_checklist_wording(tmp_path, data_root):
    c = cr.open_campaign(tmp_path / "work", paths=[data_root], options={"simulate": True, "smoke": False})
    c.advance()                                   # unknown cameras -> items with forms
    items = c.checklist()
    c.set_rig(RIG4)
    c.advance()
    items += c.checklist()
    assert items
    for i in items:
        assert set(i) >= {"id", "stage", "level", "title", "detail", "action"}
        assert i["level"] in cr.LEVELS
        assert i["title"] and i["action"] and isinstance(i["detail"], str)
        assert i["action"].rstrip().endswith((".", ")")), i
        text = (i["title"] + " " + i["action"]).lower()
        assert not any(j in text for j in JARGON), i
        assert not re.search(r"\bS\d_[a-z]", i["title"] + " " + i["action"]), i
    md = (c.work_dir / "checklist.md").read_text()
    assert "What to do next" in md
    saved = json.loads((c.work_dir / "checklist.json").read_text())
    assert saved["schema"] == cr.CHECKLIST_SCHEMA and saved["items"]
    levels = [cr.LEVEL_ORDER[i["level"]] for i in saved["items"]]
    assert levels == sorted(levels)              # worst first


# ---------------------------------------------------------------- CLI

def test_cli_discover_and_status(tmp_path, data_root):
    py = cr.python_exe()
    out = subprocess.run([py, "-I", str(Path(cr.__file__)), "discover", str(data_root)], capture_output=True, text=True)
    assert out.returncode == 0, out.stderr
    assert json.loads(out.stdout)["counts"]["video_files"] >= 5
    work = tmp_path / "w"
    out = subprocess.run([py, "-I", str(Path(cr.__file__)), "run", str(data_root), "--work-dir", str(work),
                          "--rig", str(write_rig(tmp_path)), "--simulate", "--no-smoke", "--until", "S0_discover"],
                         capture_output=True, text=True)
    assert out.returncode == 0, out.stderr
    assert "What to do next" in out.stdout
    out = subprocess.run([py, "-I", str(Path(cr.__file__)), "status", "--work-dir", str(work)], capture_output=True, text=True)
    assert json.loads(out.stdout)["stages"][0]["status"] == "done"


def write_rig(tmp_path):
    p = tmp_path / "rig.json"
    p.write_text(json.dumps(RIG4))
    return p


def test_existing_prelabels_are_reused_without_ai(tmp_path, data_root):
    c = sim_campaign(tmp_path, data_root)
    c.advance(until="S3_prepare")
    sessions = c.stage("S3_prepare")["outputs"]["sessions"]
    (Path(sessions[0]["session_dir"]) / "prelabels.csv").write_text("frame_id,x,y,visibility\n")
    calls = []
    c.hooks.prelabel = lambda d, choice, on_progress=None: calls.append(d) or {"status": "manual", "message": "x"}
    c.advance(until="S4_prelabel")
    res = c.stage("S4_prelabel")["outputs"]["results"]
    assert res[sessions[0]["session_id"]]["reused"] is True
    assert calls == [sessions[1]["session_dir"]]       # the AI hook ran only where no pre-marks exist
