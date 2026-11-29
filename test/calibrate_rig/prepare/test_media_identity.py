"""Tests for tools/media_identity.py (T21). Fixtures are made with ffmpeg at test time under
$PG_TEST_SCRATCH or calibration_runs/test_media_identity (never /tmp).
  .venv/bin/python -I -m pytest -q test/calibrate_rig/prepare/test_media_identity.py
"""
import importlib.util
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[3]
SCRATCH = Path(os.environ.get("PG_TEST_SCRATCH", REPO / "calibration_runs" / "test_media_identity"))
pytestmark = pytest.mark.skipif(shutil.which("ffmpeg") is None or shutil.which("ffprobe") is None,
                                reason="ffmpeg/ffprobe not installed")


def _load():
    spec = importlib.util.spec_from_file_location("media_identity", REPO / "tools" / "media_identity.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules["media_identity"] = mod
    spec.loader.exec_module(mod)
    return mod


mi = _load()


def ff(*args):
    subprocess.run(["ffmpeg", "-v", "error", "-nostdin", "-y", *args], check=True)


@pytest.fixture(scope="module")
def media():
    d = SCRATCH
    d.mkdir(parents=True, exist_ok=True)
    out = {"video": d / "cam.mp4", "rotated": d / "cam_rot.mp4", "flac": d / "rec.flac",
           "cover": d / "song.m4a", "text": d / "notes.txt", "png": d / "cover.png"}
    if True:   # always rebuilt: a cached file can be truncated by a crash
        ff("-f", "lavfi", "-i", "testsrc=size=320x240:rate=25:duration=2", "-f", "lavfi", "-i", "sine=f=440:d=2",
           "-c:v", "libx264", "-pix_fmt", "yuv420p", "-c:a", "aac", "-shortest", "-movflags", "use_metadata_tags",
           "-metadata", "make=TestMaker", "-metadata", "model=X1", str(out["video"]))
    if True:   # always rebuilt: a cached file can be truncated by a crash
        ff("-display_rotation:v:0", "90", "-i", str(out["video"]), "-c", "copy", str(out["rotated"]))
    if True:   # always rebuilt: a cached file can be truncated by a crash
        ff("-f", "lavfi", "-i", "sine=f=1000:d=1:sample_rate=48000", "-ac", "4", "-c:a", "flac", str(out["flac"]))
    if True:   # always rebuilt: a cached file can be truncated by a crash
        ff("-f", "lavfi", "-i", "testsrc=size=64x64:rate=1:duration=1", "-frames:v", "1", str(out["png"]))
        ff("-f", "lavfi", "-i", "sine=f=440:d=1", "-i", str(out["png"]), "-map", "0", "-map", "1", "-c:a", "aac",
           "-c:v", "png", "-disposition:v", "attached_pic", str(out["cover"]))
    out["text"].write_text("not media\n")
    return out


def test_video_container_identity(media):
    r = mi.identify(media["video"])
    assert r["kind"] == "video"
    ci = r["camera_identity"]
    assert ci["source"] == "container" and ci["gpmf"] is None
    c = ci["container"]
    assert (c["make"], c["model"], c["width"], c["height"], c["codec"]) == ("TestMaker", "X1", 320, 240, "h264")
    assert abs(c["fps"] - 25) < 1e-6 and c["has_audio"] is True and c["rotation_deg"] == 0
    assert r["camera_key"] == "TestMaker|X1"
    assert r["stabilisation"]["eis_mode"] == "Off" and r["stabilisation"]["stabilised"] is False
    assert r["setting_identity"]["width"] == 320 and r["audio_streams"][0]["sample_rate_hz"] == 44100


def test_rotation_read_from_display_matrix(media):
    assert mi.identify(media["rotated"])["camera_identity"]["container"]["rotation_deg"] in (90, 270)


def test_audio_only_and_cover_art(media):
    r = mi.identify(media["flac"])
    assert r["kind"] == "audio" and r["camera_identity"] is None
    assert r["audio_streams"][0]["channels"] == 4 and r["audio_streams"][0]["sample_rate_hz"] == 48000
    cover = mi.identify(media["cover"])
    assert cover["kind"] == "audio", "an attached picture is cover art, not a video"


def test_unreadable_file_has_reason(media):
    r = mi.identify(media["text"])
    assert r["kind"] == "unreadable" and r["reason"]


def test_ffprobe_env_override_missing(media, monkeypatch):
    monkeypatch.setenv("FFPROBE", str(SCRATCH / "no_such_ffprobe"))
    with pytest.raises(SystemExit) as e:
        mi.identify(media["video"])
    assert "FFPROBE" in str(e.value)


def test_setting_match_tolerances():
    ident = {"eis_mode": "N/A", "zfov_deg": 148.2805, "width": 2704, "height": 1520, "fps": 59.94, "codec": "hevc"}
    assert mi.setting_matches({"eis_mode": "Off", "zfov_deg": 148.277}, ident)        # N/A == Off, ±0.01 deg
    assert not mi.setting_matches({"zfov_deg": 148.25}, ident)
    assert mi.setting_matches({"fps": 60.0}, ident)                                   # ±0.5 %
    assert not mi.setting_matches({"fps": 50.0}, ident)
    assert not mi.setting_matches({"lens_mode": "S"}, ident)                          # missing key never matches


def test_match_rig_messages(media):
    r = mi.identify(media["video"])
    rig = {"camera": {"name": "TestCam", "match": {"make": "TestMaker"},
                      "settings": [{"id": "small", "match": {"width": 320}}, {"id": "big", "match": {"width": 1920}}]}}
    m = mi.match_rig(r, rig)
    assert m["camera_ok"] and m["setting_id"] == "small"
    rig["camera"]["settings"].append({"id": "also_small", "match": {"height": 240}})
    m = mi.match_rig(r, rig)
    assert m["setting_id"] is None and "several" in m["message"]
    rig["camera"]["match"] = {"serial": "ABC"}
    m = mi.match_rig(r, rig)
    assert not m["camera_ok"] and "serial" in m["message"]


def test_cli_writes_json(media):
    out = SCRATCH / "identity.json"
    res = subprocess.run([sys.executable, "-I", str(REPO / "tools" / "media_identity.py"), "identify", "--out", str(out),
                          str(media["video"]), str(media["flac"])], capture_output=True, text=True, check=True)
    assert json.loads(res.stdout)["files"] == 2
    recs = json.loads(out.read_text())
    assert [r["kind"] for r in recs] == ["video", "audio"]
