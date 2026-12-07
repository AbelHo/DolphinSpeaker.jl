"""Tests of tools/calibrate_rig.py (T15 driver) on synthetic folders generated with ffmpeg at test time.

Run:  .venv/bin/python -I -m pytest -q tools/test_calibrate_rig.py test/calibrate_rig/driver
Needs ffmpeg/ffprobe. No real data, no Julia; the stage implementations are SimulatedHooks or fakes.
"""
import re
import csv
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
    fitted = [f["session_dir"] for f in c2.stage("S6_fit")["outputs"]["fits"].values()]
    assert fitted and all((Path(d) / "estimator_review.csv").is_file() for d in fitted)      # delay tables
    assert "ARGS[1]" in cr.DELAY_TABLES_SCRIPT and str(cr.REPO) not in cr.DELAY_TABLES_SCRIPT
    page = (c2.work_dir / "report" / "index.html").read_text(encoding="utf-8")
    assert "<tr><td>Final report</td><td>Done</td>" in page and ">running<" not in page and ".." not in page
    cfgs = list((c2.work_dir / "fits").rglob("config_fit_acceptance.json"))
    assert cfgs and all(json.loads(p.read_text())["schema_version"] == cr.FIT_CONFIG_SCHEMA for p in cfgs)
    cfg = json.loads(cfgs[0].read_text())
    assert len(cfg["sessions"]) == 1 and cfg["lens_prior"] and cfg["stages"] == ["fit", "acceptance"]
    assert cfg["valid_from"] == cfg["campaign_date"] == "2026-01-01"   # no re-mount: the earliest clicker recording
    assert any(i["title"].startswith("Calibration installed") for i in c2.detail_items())
    cards = [i for i in c2.checklist() if i.get("card")]
    assert cards and all(i["card"]["verdict"] == "Provisional" for i in cards)    # simulated installs are provisional


def test_input_change_invalidation(tmp_path, data_root):
    c = sim_campaign(tmp_path, data_root, prelabel="default")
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
    saved = json.loads((c.work_dir / "checklist.json").read_text())
    assert saved["schema"] == cr.CHECKLIST_SCHEMA and saved["items"]
    cards = [i for i in saved["items"] if i.get("card")]
    levels = [cr.LEVEL_ORDER[i["level"]] for i in cards]
    assert levels == sorted(levels)              # worst first
    for i in cards:                               # one verdict, at most 3 short actions
        assert i["card"]["verdict"] in {w for w, _ in cr.cards.VERDICTS.values()}
        assert len(i["card"]["actions"]) <= 3 and all(len(a) < 200 for a in i["card"]["actions"])
    assert len({i["id"] for i in cards}) == len(cards) and all(f"**{i['card']['verdict']}**" in md for i in cards)
    assert json.loads((c.work_dir / "checklist_details.json").read_text())["items"]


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
    c = sim_campaign(tmp_path, data_root, prelabel="default")
    c.advance(until="S3_prepare")
    sessions = c.stage("S3_prepare")["outputs"]["sessions"]
    (Path(sessions[0]["session_dir"]) / "prelabels.csv").write_text("frame_id,x,y,visibility\n")
    calls = []
    c.hooks.prelabel = lambda d, choice, on_progress=None: calls.append(d) or {"status": "manual", "message": "x"}
    c.advance(until="S4_prelabel")
    res = c.stage("S4_prelabel")["outputs"]["results"]
    assert res[sessions[0]["session_id"]]["reused"] is True
    assert calls == [sessions[1]["session_dir"]]       # the AI hook ran only where no pre-marks exist


def test_merge_sessions_with_an_earlier_campaign(tmp_path, data_root):
    """T30c: extra_sessions (sealed sessions of an earlier campaign) join the fit of the same rig and setting when
    merge_sessions is on; the config lists every session, the merge rules and the transfer test; bad folders are left
    out with a plain item; with the options at their defaults the S6 key has no merge part (earlier keys unchanged)."""
    old = cr.open_campaign(tmp_path / "old", paths=[data_root], rig=RIG4, options={"simulate": True, "smoke": False, "prelabel": "off"})
    old.advance()
    for t in old.review_targets():
        assert old.finish_review(t["session_dir"], "abel")["ok"]
    old.advance()
    sealed = [t["session_dir"] for t in old.review_targets() if t["ingested"]]
    fitted = [d for d in sealed if (Path(d) / "estimator_review.csv").is_file()]     # the one session the old fit used
    assert len(sealed) == 2 and len(fitted) == 1
    c = cr.open_campaign(tmp_path / "new", paths=[data_root], rig=RIG4, options={"simulate": True, "smoke": False, "prelabel": "off"})
    c.advance()
    for t in c.review_targets():
        assert c.finish_review(t["session_dir"], "abel")["ok"]
    c.advance()
    plan = c.resolve()
    assert "merge" not in c._stage_inputs("S6_fit", plan)                        # defaults: key as before T30c
    units, _ = c._fit_units(plan)
    assert all(len(u["sessions"]) == 1 for u in units) and not c.merge_sessions("test_rig4") and c.merge_sessions("gopro_d3_A")
    assert any(n["id"].endswith(".one_session") for n in _)          # this campaign has two sessions of the setting
    single_key = {u["setting_id"]: u["fit_key"] for u in units}
    c.set_options(extra_sessions=sealed + [str(tmp_path / "nope")], merge_sessions=True)    # one without a delay table
    c.advance()
    plan = c.resolve()
    assert c._stage_inputs("S6_fit", plan)["merge"]["extra_sessions"][0] == str(Path(sealed[0]).resolve())
    units, notes = c._fit_units(plan)
    u = next(u for u in units if len(u["sessions"]) > 1)
    assert u["fit_key"] != single_key[u["setting_id"]] and [bool(t.get("extra")) for t in u["sessions"]].count(True) == 1
    cfg = json.loads((Path(u["out_dir"]) / "config_fit_acceptance.json").read_text())
    assert len(cfg["sessions"]) == 3 and cfg["transfer_previous_profile"] is True
    assert all((Path(d) / "estimator_review.csv").is_file() for d in cfg["sessions"])       # own sessions got their tables
    assert cfg["merge_preregistration"].endswith("preregistration_v8_merge.json")
    fit = c.stage("S6_fit")["outputs"]["fits"][f"test_rig4/{u['setting_id']}"]
    assert len(fit["session_dirs"]) == 3
    ids = [i["id"] for i in c.detail_items()]
    assert f"test_rig4/{u['setting_id']}" in next(i for i in ids if i.endswith(".merged"))
    assert sum(i.startswith("S6.extra.") and i.endswith(".refused") for i in ids) == 2      # no delay table; no folder
    c.set_options(merge_sessions=False)
    units, notes = c._fit_units(c.resolve())
    assert all(len(u["sessions"]) == 1 for u in units)
    assert any(n["id"].endswith(".one_session") and "switched off" in n["detail"] for n in notes)


def test_review_scope_per_session(tmp_path, data_root):
    """T30c: the review scope is chosen per calibration with a per-session override; the overview counts the pictures of
    both choices with the review time; S4 applies each session's choice; a reviewed session's choice is frozen."""
    c = sim_campaign(tmp_path, data_root, prelabel="off")
    c.advance(until="S3_prepare")
    sess = c.stage("S3_prepare")["outputs"]["sessions"]
    s0, s1 = sess[0], sess[1]
    d0 = Path(s0["session_dir"])
    with (d0 / "frames.csv").open(encoding="utf-8") as f:
        frames = [r["frame_id"] for r in csv.DictReader(f)]
    with (d0 / "precheck_events.csv").open("w", newline="", encoding="utf-8") as f:     # one gated click
        w = csv.writer(f)
        w.writerow(["event_id", "frame_id", "sync_status", "single_rig_ok", "rough_status", "heard_by_other_rig"])
        for i, fr in enumerate(frames):
            w.writerow([f"e{i}", fr, "mapped", "true" if i == 0 else "false", "ok", ""])
    ov = {x["session_id"]: x for x in c.review_scope_overview()["sessions"]}
    x0 = ov[s0["session_id"]]
    assert x0["n_all"] == len(frames) and x0["n_gated"] == 1 and not x0["frozen"]
    assert x0["minutes"]["gated"] == {"ai": 1, "manual": 1} and x0["minutes"]["all"]["manual"] >= x0["minutes"]["all"]["ai"]
    assert ov[s1["session_id"]]["n_gated"] is None                       # simulated session without a gate table
    assert "sound checks" in c.review_scope_overview()["explanation"]
    assert not c.set_review_scope(default="most")["ok"]
    assert not c.set_review_scope(sessions={"nope": "all"})["ok"]
    r = c.set_review_scope(default="all", sessions={s0["session_id"]: "gated"})
    assert r["ok"] and c.options["review_scope"] == {"*": "all", s0["session_id"]: "gated"}
    assert c.review_scope_2(s0["session_id"], "test_rig4") == "gated" and c.review_scope_2(s1["session_id"], "test_rig4") == "all"
    assert c._stage_inputs("S4_prelabel", c.resolve())["review_scope"] == {"*": "all", s0["session_id"]: "gated"}
    c.advance()
    targets = {t["session_id"]: t for t in c.review_targets()}
    assert targets[s0["session_id"]]["n_frames"] == 1 and (d0 / "review_scope.json").is_file()
    assert not (Path(s1["session_dir"]) / "review_scope.json").exists()
    assert c.finish_review(s0["session_dir"], "abel")["ok"]
    r = c.set_review_scope(default="all", sessions={s0["session_id"]: "all"})
    assert not r["ok"] and "already reviewed" in r["message"]
    r = c.set_review_scope(default="gated")                                # the reviewed session keeps "gated"
    assert r["ok"] and c.options["review_scope"][s0["session_id"]] == "gated"
    assert next(x for x in r["overview"]["sessions"] if x["session_id"] == s0["session_id"])["frozen"]


def test_pairing_by_simultaneous_recording():
    """T30c (merge rules rule 6): rigs recorded at the same time are paired whatever their camera settings; one setting
    keeps the earlier label; a rig is never paired with itself; recordings at other times are not paired."""
    def clk(sid, rig, setting, start, end):
        return {"session_id": sid, "rig_id": rig, "setting_id": setting, "start": start, "end": end}
    t = lambda h, m: f"2026-12-03T{h:02d}:{m:02d}:00+00:00"   # noqa: E731
    cs = [clk("off_A", "gopro_d3_A", "off", t(14, 47), t(15, 7)), clk("off_B", "gopro_d3_B", "off", t(14, 47), t(15, 8)),
          clk("bo_A", "gopro_d3_A", "hs_boost", t(15, 20), t(15, 40)), clk("bo_B", "gopro_d3_B", "hs_eis", t(15, 21), t(15, 41)),
          clk("late_A", "gopro_d3_A", "hs_boost", t(16, 0), t(16, 10)), clk("late_A2", "gopro_d3_A", "hs_boost", t(16, 5), t(16, 15)),
          clk("lone_B", "gopro_d3_B", "hs_eis", t(17, 0), t(17, 5))]
    cr._label_clicker_groups(cs)
    g = {c["session_id"]: c["group"] for c in cs}
    assert g["off_A"] == g["off_B"] == "off_01"                                   # as before T30c
    assert g["bo_A"] == g["bo_B"] == "hs_boost-hs_eis_01"                          # mixed settings, recorded together
    assert g["late_A"] == "hs_boost_01" and g["late_A2"] == "hs_boost_02"         # one rig is never its own partner
    assert g["lone_B"] == "hs_eis_01"


def test_merge_cli_options():
    """T30c: --extra-session (repeatable) and --merge-sessions reach the options."""
    p = Path(cr.__file__)
    src = p.read_text(encoding="utf-8")
    assert '"--extra-session"' in src and '"--merge-sessions"' in src
    assert cr.DEFAULT_OPTIONS["merge_sessions"] == "auto" and cr.DEFAULT_OPTIONS["extra_sessions"] == []


def test_lens_borrowed_from_another_rig_in_the_same_setting(tmp_path, data_root):
    rig_b = json.loads(json.dumps(RIG4))
    rig_b.update(rig_id="test_rig4_b", label="Second camera")
    rig_b["camera"].update(name="Second camera", match={"make": "TestCam"})      # cam.mov only; no boards
    c = cr.open_campaign(tmp_path / "work", paths=[data_root], rig=[RIG4, rig_b],
                         options={"simulate": True, "smoke": False, "prelabel": "off"})
    c.advance()
    for t in c.review_targets():
        assert c.finish_review(t["session_dir"], "abel")["ok"]
    c.advance()
    fits = c.stage("S6_fit")["outputs"]["fits"]
    assert set(fits) == {"test_rig4/s320", "test_rig4_b/s320"}
    cfg = json.loads(next(Path(fits["test_rig4_b/s320"]["out_dir"]).glob("config_fit_acceptance.json")).read_text())
    a_lens = c.stage("S2_intrinsics")["outputs"]["runs"]["test_rig4/s320"]["intrinsics_json"]
    assert cfg["lens_prior"] == a_lens and "borrowed" in cfg["note"]
    it = next(i for i in c.detail_items() if i["id"] == "S6.test_rig4_b/s320.borrowed_lens")
    assert it["level"] == "WARN" and "Test camera" in it["detail"]
    c.set_options(borrow_lens=False)
    c.advance()
    assert "test_rig4_b/s320" not in c.stage("S6_fit")["outputs"]["fits"]


def test_set_mount_keeps_sessions_and_review(tmp_path, data_root):
    c = sim_campaign(tmp_path, data_root, prelabel="off")
    c.advance()
    for t in c.review_targets():
        assert c.finish_review(t["session_dir"], "abel")["ok"]
    c.advance()
    assert c.status()["finished"]
    runs = {s: c.stage(s)["runs"] for s in cr.STAGES}
    old_fit = c.stage("S6_fit")["outputs"]["fits"]["test_rig4/s320"]["out_dir"]
    late = c.set_mount("test_rig4", "2026-02-03", True)["problems"]            # after the 2026-01-01 recordings
    assert late and "after the clicker recordings" in late[0]
    assert c.set_mount("test_rig4", "2025-12-20", True)["problems"] == []
    assert c.set_mount("test_rig4", "3 Feb")["problems"]                       # plain message, nothing changed
    assert c.set_mount("nope", "2026-02-03")["problems"]
    st = c.advance()
    assert st["finished"] and not st["needs_person"]
    for s in ("S0_discover", "S1_board_coverage", "S2_intrinsics", "S3_prepare", "S4_prelabel"):
        assert c.stage(s)["runs"] == runs[s], s                               # nothing before the fit reran
    assert all(t["ingested"] for t in c.review_targets())                      # the review is kept
    assert c.stage("S6_fit")["runs"] == runs["S6_fit"] + 1
    new_fit = c.stage("S6_fit")["outputs"]["fits"]["test_rig4/s320"]["out_dir"]
    assert new_fit != old_fit and (Path(new_fit) / "fit" / "report.json").is_file()   # fit products reused
    cfg = json.loads((Path(new_fit) / "config_fit_acceptance.json").read_text())
    assert cfg["remount_declared"] is True and cfg["valid_from"] == "2025-12-20"
    assert cfg["campaign_date"] == "2026-01-01"
    rig = json.loads(Path(c.state["rigs"]["test_rig4"]["path"]).read_text())
    assert rig["mount"] == {"mounted_on": "2025-12-20", "remount_declared": True}
    # a real rig change (sensor moved) still invalidates the preparation
    rig["array"]["sensors"][3]["position_m"] = [0.0, 0.0, 0.13]
    c.set_rig(rig)
    c.advance(until="S3_prepare")
    assert c.stage("S3_prepare")["runs"] == runs["S3_prepare"] + 1


def test_lens_prior_for_rough_positions(tmp_path):
    p = tmp_path / "intrinsics.json"
    p.write_text(json.dumps({"resolution": {"width": 2704, "height": 1520},
                             "selection": {"selected_variant": "superview2d_pinhole", "variants_central_focal_px": {
                                 "superview2d_pinhole": {"horizontal": 1325.7, "vertical": 1289.0}}},
                             "pinhole": {"camera_matrix": [[2379.6, 0, 1320.0], [0, 2160.3, 670.5], [0, 0, 1]]}}))
    assert cr._lens_prior_from_intrinsics(p) == {"fx": 1325.7, "fy": 1289.0, "cx": 1351.5, "cy": 759.5,
                                                 "width": 2704, "height": 1520}
    p.write_text(json.dumps({"camera": {"fx": 1, "fy": 1, "cx": 0, "cy": 0}}))
    assert cr._lens_prior_from_intrinsics(p) == str(p)             # a profile-style file is passed as a path
    p.write_text("{}")
    assert cr._lens_prior_from_intrinsics(p) is None


def test_pass_verdict_does_not_say_missing():
    it = cr._verdict_item("S3_prepare", "x", "Cam, Off", {"status": "ok", "missing": ["Clicker: the top-right region has 1 good click(s) (needs 3)."],
                                                         "instructions": ["Click in the top-right part."]}, kind="clicker positions")
    assert it["level"] == "PASS" and "Missing" not in it["detail"] and "could still be better" in it["detail"]
    assert it["action"].startswith("Nothing needed now. To improve it next time: Click")


def test_install_refusal_is_not_an_error(tmp_path, data_root):
    c = sim_campaign(tmp_path, data_root, prelabel="off")
    c.advance()
    for t in c.review_targets():
        c.finish_review(t["session_dir"], "abel")
    orig = c.hooks.fit_install

    def refuse(config_path, name, stage, on_progress=None):
        cfg = json.loads(Path(config_path).read_text())
        if cfg["stages"] == ["install"]:
            msg = ("The fit/install step stopped with an error: Not installed: rig test_rig4, setting s320 already has "
                   "a profile valid on or after 2026-01-01.")
            cr.write_json(Path(cfg["out_dir"]) / "fit_install_log.json",
                          {"stages": {"install": {"status": "failed", "message": msg}, "fit": {"status": "not_requested"}}})
            raise cr.StageFailed("A calculation step stopped with an error.", "job x")
        return orig(config_path, name, stage, on_progress)

    c.hooks.fit_install = refuse
    st = c.advance()
    status = {s["id"]: s["status"] for s in st["stages"]}
    assert status["S7_install"] == "done" and status["S8_smoke"] == "skipped" and status["S9_report"] == "done"
    it = next(i for i in c.detail_items() if i["id"].endswith(".refused"))
    assert it["level"] == "FAIL" and it["title"].startswith("Not installed: ")
    assert not it["detail"].startswith("The fit/install step") and "Press Continue to try again" not in it["action"]
    card = next(i for i in c.checklist() if i["id"] == "card.test_rig4/s320")
    assert card["level"] == "FAIL" and card["card"]["verdict"] == "Not installed"
    assert card["card"]["actions"] == [cr.cards.RETIRE]


def test_acceptance_actions_deduplicated():
    a = "Record a new clicker session in this setting."
    it = cr._acceptance_item("r/s", "Cam, Boost", {"status": "provisional", "reasons": ["x"],
                                                    "actions": ["Record a board.", a, a + " Until then, no better."]})
    assert it["action"].count("Record a new clicker session") == 1 and "Until then" in it["action"]


def test_sessions_recorded_together_share_a_parent_dir(tmp_path, data_root):
    rig_b = json.loads(json.dumps(RIG4))
    rig_b.update(rig_id="test_rig4_b")
    rig_b["camera"].update(name="Second camera", match={"make": "TestCam"})
    c = cr.open_campaign(tmp_path / "work", paths=[data_root], rig=[RIG4, rig_b], options={"simulate": True})
    c.advance(until="S0_discover")
    plan = c.resolve()
    clickers = [dict(x, group="s320_01") for x in plan["clickers"]]          # pretend they were recorded together
    assert {x["rig_id"] for x in clickers} == {"test_rig4", "test_rig4_b"}
    specs = c._prepare_specs(clickers, plan, "full", tmp_path / "sessions")
    parents = {str(Path(s["session_dir"]).parent) for s in specs}
    assert len(parents) == 1 and {Path(s["session_dir"]).name for s in specs} == {"test_rig4", "test_rig4_b"}
    # a change to ONE member moves the whole group (the cross-rig check must be redone for both)
    clickers[0]["sync"] = {"method": "offset", "offset_s": 1.0}
    specs2 = c._prepare_specs(clickers, plan, "full", tmp_path / "sessions")
    assert {str(Path(s["session_dir"]).parent) for s in specs2} != parents


def test_new_lens_does_not_lose_the_review(tmp_path, data_root):
    c = sim_campaign(tmp_path, data_root, prelabel="off")
    c.advance()
    for t in c.review_targets():
        c.finish_review(t["session_dir"], "abel")
    c.advance()
    dirs = {t["session_dir"] for t in c.review_targets()}
    c.set_options(pattern="9x6")                                   # S2 reruns: a new lens measurement
    st = c.advance()
    assert st["finished"] and c.stage("S2_intrinsics")["runs"] == 2
    assert {t["session_dir"] for t in c.review_targets()} == dirs and all(t["ingested"] for t in c.review_targets())


# ---------------------------------------------------------------- T25: speed and the per-setting checklist

def test_workers_default_to_every_core(tmp_path, data_root):
    c = sim_campaign(tmp_path, data_root)
    assert c.options["workers"] is None and c.workers() == cr.default_workers() >= 1
    if hasattr(os, "sched_getaffinity"):
        assert cr.default_workers() == len(os.sched_getaffinity(0))
    c.set_options(workers=3)
    assert c.workers() == 3


def test_data_check_prepares_once_for_s3(tmp_path, data_root):
    c = sim_campaign(tmp_path, data_root)
    calls, orig = [], c.hooks.prepare
    c.hooks.prepare = lambda plan, sessions, mode, on_progress=None, stage=None: (
        calls.append((mode, [s["session_dir"] for s in sessions], json.loads(Path(plan).read_text()))),
        orig(plan, sessions, mode, on_progress, stage))[1]
    c.precheck()
    assert len(calls) == 1 and calls[0][0] == "full"
    dirs = calls[0][1]
    assert all(Path(d).is_relative_to(c.work_dir / "sessions") for d in dirs)
    assert calls[0][2]["session_tasks"] >= 1 and calls[0][2]["options"]["frame_tasks"] >= 2
    events = {d: (Path(d) / "events.csv").read_bytes() for d in dirs}
    c.advance(until="S3_prepare")
    # S3 uses the same dirs; it prepares again only to add the measured lens to the rough positions
    assert [s["session_dir"] for s in c.stage("S3_prepare")["outputs"]["sessions"]] == dirs
    assert all(m == "full" and d == dirs for m, d, _ in calls[1:]) and len(calls) <= 2
    assert all((Path(d) / "events.csv").read_bytes() == events[d] for d in dirs)
    used = [json.loads((Path(d) / "calibrate_rig_session.json").read_text())["lens_prior_used"] for d in dirs]
    c.advance(until="S3_prepare")
    assert len(calls) <= 2 and used == [json.loads((Path(d) / "calibrate_rig_session.json").read_text())["lens_prior_used"]
                                         for d in dirs]


def test_board_size_found_by_the_data_check_goes_to_the_lens_step(tmp_path, data_root):
    c = sim_campaign(tmp_path, data_root)
    orig_pc, orig_in, seen = c.hooks.run_precheck, c.hooks.intrinsics, []

    def precheck(*a, **k):
        v = orig_pc(*a, **k)
        v["pattern"] = "9x6"
        return v
    c.hooks.run_precheck = precheck
    c.hooks.intrinsics = lambda g, root, pattern, on_progress=None: seen.append(pattern) or orig_in(g, root, pattern, on_progress)
    c.advance(until="S2_intrinsics")
    assert seen and set(seen) == {"9x6"} and c.state["precheck"]["pattern"] == "9x6"


def test_fits_and_installs_run_in_one_julia_process(tmp_path, monkeypatch):
    (tmp_path / "rec").mkdir()
    c = cr.open_campaign(tmp_path / "work", paths=[tmp_path / "rec"], options={"simulate": True})
    hooks, calls = cr.Hooks(c), []
    cfgs = []
    for n in range(3):
        out = tmp_path / f"fit{n}"
        cr.write_json(out / "fit_install_log.json", {"status": "done"})        # stale: must not be read as new
        cr.write_json(tmp_path / f"cfg{n}.json", {"out_dir": str(out), "registry": str(tmp_path / "reg")})
        cfgs.append(str(tmp_path / f"cfg{n}.json"))

    def job(name, cmd, **kw):
        calls.append((cmd, kw.get("env")))
        for n, p in enumerate(cfgs[:2]):                                     # the third CONFIG wrote no log
            cr.write_json(tmp_path / f"fit{n}" / "fit_install_log.json", {"status": "done" if n == 0 else "failed",
                                                                         "message": "Not installed: x"})
        raise cr.StageFailed("A calculation step stopped with an error.", "job")
    monkeypatch.setattr(c, "run_job", job)
    out = hooks.fit_install_many(cfgs, "fit", "S6_fit")
    assert len(calls) == 1 and calls[0][0][-3:] == cfgs and calls[0][1] == {"CLICKER_REGISTRY_V2": str(tmp_path / "reg")}
    assert out[cfgs[0]][1] is None and out[cfgs[1]][0]["message"] == "Not installed: x"
    assert isinstance(out[cfgs[1]][1], cr.StageFailed) and isinstance(out[cfgs[2]][1], cr.StageFailed)
    smoke = tmp_path / "s"
    runs = [(str(tmp_path / "rig.json"), cr.list_rig_presets()[r], str(tmp_path), str(smoke / r), None)
            for r in ("gopro_d3_A", "gopro_d3_B")]
    calls.clear()
    monkeypatch.setattr(c, "run_job", lambda name, cmd, **kw: calls.append(cmd) or
                        cr.write_json(smoke / "gopro_d3_A" / "smoke_status.json", {"status": "done"}))
    res = hooks.smoke_many(runs)
    assert len(calls) == 1 and calls[0][-2:] == [str(smoke / r / "smoke_config.json") for r in ("gopro_d3_A", "gopro_d3_B")]
    assert res[str(smoke / "gopro_d3_A")] is None and isinstance(res[str(smoke / "gopro_d3_B")], cr.StageFailed)
    assert "flag_overlayvideo=false" in cr.SMOKE_SCRIPT and "for path in ARGS" in cr.SMOKE_SCRIPT


def test_setting_cards():
    C = cr.cards
    acc = {"status": "provisional", "criteria": [
        {"id": "lens_coverage", "result": "fail", "value": {"lens_camera_key": "A1", "camera_key": "B1",
                                                            "low_regions": ["bottom_left", "bottom_centre", "bottom_right"]}},
        {"id": "heldout_accuracy", "result": "fail", "value": {"statistic": "leave_block_out", "leave_block_out_median_deg": 5.16}},
        {"id": "rotation_stability", "result": "fail", "value": {"angle_deg": 3.13}},
        {"id": "beats_baseline", "result": "pass"}]}
    items = [{"id": "S6.cam_b/off.borrowed_lens", "stage": "S6_fit", "level": "WARN"},
             {"id": "S7.cam_b/off", "stage": "S7_install", "level": "WARN"}]
    card = C.build_card("cam_b/off", "GoPro B", "Stabilisation off", items=items, acceptance=acc,
                        install={"status": "provisional"}, lens_run=None, finished=True, report="/r/report/index.html")
    c = card["card"]
    assert c["verdict"] == "Provisional" and card["level"] == "WARN" and card["stage"] == "S7_install"
    assert c["actions"] == [C.board_own("GoPro B"), C.CLICKER_NEW, C.MOUNT]
    assert all(len(a) < 200 for a in c["actions"]) and "another camera" in card["detail"] and "5.2°" in card["detail"]
    ready = C.build_card("cam_a/off", "GoPro A", "Stabilisation off", items=[], acceptance={"criteria": []},
                         install={"status": "fitted"}, lens_run={"x": 1}, finished=True)
    assert ready["card"]["verdict"] == "Ready" and ready["card"]["actions"] == [] and ready["level"] == "PASS"
    more = C.build_card("cam_a/on", "GoPro A", "On", items=[], precheck={"verdict": "insufficient",
                        "checkerboard": {"status": "marginal", "low_regions": ["top_left"]},
                        "clicker": {"thin_regions": ["mid_right", "top_right"]}})
    assert more["card"]["verdict"] == "Needs more recordings" and more["level"] == "MISSING"
    assert more["card"]["actions"] == [C.board_regions(["top_left"]), C.clicker_regions(["mid_right", "top_right"])]
    assert "top-right and middle-right parts" in more["card"]["actions"][1]
    refused = C.build_card("cam_a/off", "GoPro A", "Off", items=[{"id": "S7.cam_a/off.refused", "stage": "S7_install",
                                                                   "level": "FAIL", "title": "Not installed"}],
                           acceptance={"criteria": []}, finished=True)
    assert refused["card"]["verdict"] == "Not installed" and refused["card"]["actions"] == [C.RETIRE]
    # a data-check item of the setting is replaced by its card; a general question stays, first
    q = {"id": "S0.camera.x", "stage": "S0_discover", "level": "MISSING", "title": "Unknown camera", "detail": "",
         "action": "Name it.", "form": {"kind": "new_rig"}}
    pc = {"id": "S1.cam_a/on", "stage": "S1_board_coverage", "level": "MISSING", "title": "Not enough data"}
    ok = {"id": "S0.found", "stage": "S0_discover", "level": "PASS", "title": "files found"}
    out = C.build_checklist([pc, q, ok], {"cam_a/on": dict(camera="GoPro A", setting="On", precheck={"verdict": "marginal"})})
    assert [i["id"] for i in out] == ["S0.camera.x", "card.cam_a/on"]
    assert C.regions_phrase(["bottom_left", "bottom_centre", "bottom_right", "top_left"]) == "the bottom third and the top-left part"


def test_board_frame_cache(tmp_path, monkeypatch):
    import checkerboard_intrinsics as ci
    img = tmp_path / "f.png"
    img.write_bytes(b"not really a png")
    calls = []
    fn = lambda a: calls.append(a) or {"ok": False, "n": len(calls)}  # noqa: E731
    monkeypatch.delenv(ci.FRAME_CACHE_ENV, raising=False)
    assert ci._frame_cached("detect", img, [1], fn, 1) == {"ok": False, "n": 1}
    monkeypatch.setenv(ci.FRAME_CACHE_ENV, str(tmp_path / "cache"))
    assert ci._frame_cached("detect", img, [1], fn, 2) == {"ok": False, "n": 2}
    assert ci._frame_cached("detect", img, [1], fn, 3) == {"ok": False, "n": 2}       # same pixels, same sizes
    assert ci._frame_cached("detect", img, [2], fn, 4)["n"] == 3                     # other sizes: computed
    img.write_bytes(b"other pixels")
    assert ci._frame_cached("detect", img, [1], fn, 5)["n"] == 4                     # other pixels: computed


def test_failed_board_check_card_and_item():
    """T30: a data check that stopped (a worker died) is a FAIL to retry, on the card and in the step items."""
    C = cr.cards
    pc = {"verdict": "insufficient", "checkerboard": {"status": "check_failed", "check_failed": True, "low_regions": []},
          "clicker": {"thin_regions": []}, "missing": ["Checkerboard: the check of these videos stopped"],
          "instructions": ["Press Check my data again."]}
    card = C.build_card("cam_a/off", "GoPro A", "Off", items=[], precheck=pc)
    assert card["level"] == "FAIL" and card["card"]["actions"] == [C.CHECK_AGAIN]
    assert "stopped with an error" in card["detail"] and "0 usable" not in card["detail"]
    plan = {"rigs": {"cam_a": {"camera": {"name": "GoPro A"}}}}
    items = cr._precheck_items({"settings": {"cam_a/off": pc}}, plan)
    assert items[0]["level"] == "FAIL" and "Check my data again" in items[0]["action"]


def test_card_before_data_check_trusts_found_boards():
    """T30b: before the data check, only a setting without a board video (S0.no_board item) is told to film one."""
    C = cr.cards
    found = C.build_card("cam_a/off", "GoPro A", "Off", items=[])
    assert found["card"]["actions"] == [C.CONTINUE]
    missing = C.build_card("cam_a/on", "GoPro A", "On", items=[{"id": "S0.no_board.cam_a/on", "stage": "S0_discover",
                                                                 "level": "MISSING", "title": "No checkerboard video"}])
    assert missing["card"]["actions"] == [C.board_own("GoPro A"), C.CONTINUE]


def test_board_scan_option(tmp_path, monkeypatch):
    """T30: the dense board scan is the default (data check and lens); 'sampled' restores the 3 frames/s sampling."""
    from types import SimpleNamespace
    assert cr.DEFAULT_OPTIONS["board_scan"] == "dense" and cr.DEFAULT_OPTIONS["board_scan_step"] == 3
    step = lambda **o: cr.Campaign.board_scan_step(SimpleNamespace(options=o))   # noqa: E731
    assert step() == 3 and step(board_scan_step=1) == 1 and step(board_scan="sampled") is None
    # the lens command carries --scan only when dense
    calls = []
    for opts, expect in (({}, ["--scan", "--scan-step", "3"]), ({"board_scan": "sampled"}, None)):
        c = SimpleNamespace(options=opts, workers=lambda: 2, board_options=lambda rid: [],
                            board_scan_step=lambda o=opts: step(**o),
                            run_job=lambda name, cmd, **kw: calls.append(cmd) or (_ for _ in ()).throw(cr.StageFailed("stop", "")))
        hooks = cr.Hooks(c)
        group = {"rig_id": "gopro_d3_A", "setting_id": "off", "eis_mode": "Off", "identity": {}, "files": []}
        with pytest.raises(cr.StageFailed):
            hooks.intrinsics(group, tmp_path / str(len(calls)), "9x6")
        cmd = calls[-1]
        if expect:
            assert cmd[cmd.index("--scan"):cmd.index("--scan") + 3] == expect
        else:
            assert "--scan" not in cmd


def test_ai_pre_marks_off_by_default():
    assert cr.DEFAULT_OPTIONS["prelabel"] == "off"        # the user decides; no AI run unless chosen (2026-12-08)
