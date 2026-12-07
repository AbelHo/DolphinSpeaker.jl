"""Tests of tools/calibrate_rig_app.py (T16): the server routes against the driver's simulated mode
(options.simulate), the review hand-off, the setup check and the launcher. No Julia, no AI, no real data.

    .venv/bin/python -I -m pytest -p no:cacheprovider -q tools/test_calibrate_rig_app.py
"""
import csv
import json
import os
import shutil
import subprocess
import sys
import threading
import time
import urllib.error
import urllib.request
from pathlib import Path

import pytest

TOOLS = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOLS))

import calibrate_rig as cr  # noqa: E402
import calibrate_rig_app as app_mod  # noqa: E402
import prelabel_runner as pr  # noqa: E402
from test_calibrate_rig import RIG4, make_flac4, make_video  # noqa: E402

needs_ffmpeg = pytest.mark.skipif(shutil.which("ffmpeg") is None or shutil.which("ffprobe") is None,
                                  reason="needs ffmpeg and ffprobe")
FAKE_AI = {"harnesses": [{"id": "codex", "label": "Codex", "ready": True, "installed": True, "logged_in": True,
                          "message": "Codex: found, logged in, model gpt-9-terra", "models": ["gpt-9-terra"],
                          "model_efforts": {}, "default_model": "gpt-9-terra", "efforts": ["high"],
                          "default_effort": "high"}],
           "default": {"harness": "codex", "model": "gpt-9-terra", "effort": "high"},
           "default_message": "Automatic would use Codex with the model gpt-9-terra."}


class Client:
    def __init__(self, server, app):
        self.base = f"http://127.0.0.1:{server.server_address[1]}"
        self.app = app
        self.opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))

    def raw(self, path, data=None, headers=None):
        url = path if path.startswith("http") else self.base + path     # file URLs are absolute (files origin)
        req = urllib.request.Request(url, data=data, headers=headers or {})
        try:
            with self.opener.open(req, timeout=60) as r:
                return r.status, r.read()
        except urllib.error.HTTPError as e:
            return e.code, e.read()

    def get(self, path, expect=200):
        code, body = self.raw(path, headers={"X-CA-Token": self.app.token})
        assert code == expect, (path, code, body[:500])
        return json.loads(body)

    def post(self, path, obj, expect=200):
        code, body = self.raw(path, data=json.dumps(obj).encode(),
                              headers={"X-CA-Token": self.app.token, "Content-Type": "application/json"})
        assert code == expect, (path, code, body[:800])
        return json.loads(body)

    def wait(self, cid, timeout=120):
        end = time.monotonic() + timeout
        while time.monotonic() < end:
            r = self.get(f"/api/run?id={cid}")
            if not r["busy"]:
                assert not r["run"] or r["run"]["state"] == "done", r
                return r
            time.sleep(0.2)
        raise AssertionError("the background run did not finish")


@pytest.fixture
def served(tmp_path, monkeypatch):
    monkeypatch.setenv("CALIBRATION_ASSISTANT_HOME", str(tmp_path / "home"))
    monkeypatch.setenv("CALIBRATION_ASSISTANT_ERROR_LOG", str(tmp_path / "app_errors.log"))
    monkeypatch.setattr(pr, "detect_all", lambda registry=None: FAKE_AI)
    app = app_mod.App(home=tmp_path / "home", demo=True)
    server = app_mod.make_server(app, 0)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    yield Client(server, app)
    app.close_reviews()
    server.shutdown()
    server.server_close()


@pytest.fixture(scope="module")
def recordings(tmp_path_factory):
    """A clicker session (unknown camera) and a checkerboard folder."""
    root = tmp_path_factory.mktemp("app_recordings")
    make_video(root / "clicker day 1" / "cam.mov", tags=(("make", "TestCam"), ("model", "X1"),
                                                         ("creation_time", "2026-01-01T10:00:00Z")))
    make_flac4(root / "clicker day 1" / "array.flac")
    make_video(root / "board" / "board.mov", audio=False, tags=(("make", "TestCam"), ("model", "X1")))
    (root / "board" / "notes <b>.txt").write_text("9x6\n")
    return root


# ---------------------------------------------------------------- pages and protection

def test_pages_and_protection(served):
    code, page = served.raw("/")
    assert code == 200 and served.app.token.encode() in page and b"__TOKEN__" not in page
    for path in ("/static/app.js", "/static/app.css", "/help"):
        assert served.raw(path)[0] == 200, path
    assert served.raw("/api/home")[0] == 403                                           # no token
    assert served.raw("/api/home", headers={"X-CA-Token": "nonsense"})[0] == 403
    assert served.raw("/", headers={"Host": "evil.example"})[0] == 403                 # DNS rebinding
    assert served.raw("/api/quit", data=b"{}", headers={"X-CA-Token": served.app.token,
                                                       "Content-Type": "text/plain"})[0] == 400
    for path in ("/static/../calibrate_rig_app.py", "/static/%2e%2e/calibrate_rig_app.py",
                 "/files/wrongtoken/x/report/index.html"):
        assert served.raw(path)[0] in (403, 404), path
    assert served.get("/api/ping")["app"] == "calibration-assistant"
    assert served.get("/api/campaign?id=nope", expect=404)["error"]
    assert served.post("/api/new", {"paths": []}, expect=400)["error"].startswith("Tick at least one folder")
    assert "not there" in served.post("/api/new", {"paths": ["/no/such/folder"]}, expect=400)["error"]
    assert served.post("/api/setting", {}, expect=400)["error"].startswith("The page sent an incomplete request")


def test_running_instance_is_found(served, tmp_path):
    home = tmp_path / "home"
    port = int(served.base.rsplit(":", 1)[1])
    app_mod.write_json(home / "server.json", {"port": port, "token": served.app.token})
    assert app_mod.running_instance(home) == served.base + "/"
    app_mod.write_json(home / "server.json", {"port": port, "token": "old"})
    assert app_mod.running_instance(home) is None


def test_folder_browser(served, recordings):
    top = served.get("/api/browse?path=")
    assert top["roots"] and not top["path"]
    d = served.get("/api/browse?path=" + urllib.request.quote(str(recordings)))
    assert [x["name"] for x in d["dirs"]] == ["board", "clicker day 1"]
    d = served.get("/api/browse?path=" + urllib.request.quote(str(recordings / "clicker day 1")))
    assert (d["videos"], d["sounds"], d["others"]) == (1, 1, 0) and d["parent"] == str(recordings)
    assert "not there" in served.get("/api/browse?path=%2Fno%2Fsuch", expect=400)["error"]


# ---------------------------------------------------------------- the whole flow (simulated)

@needs_ffmpeg
def test_full_flow(served, recordings):
    sources = sorted(str(p) for p in recordings.rglob("*"))
    cid = served.post("/api/new", {"paths": [str(recordings)]})["id"]
    served.wait(cid)
    d = served.get(f"/api/campaign?id={cid}")
    assert d["demo"] and d["status"]["code"] == "answer", d["status"]
    camera = [i for i in d["checklist"] if (i.get("form") or {}).get("kind") == "new_rig"]
    assert len(camera) == 1
    key = camera[0]["form"]["camera_key"]
    assert d["found"]["counts"]["skipped_files"] == 1 and d["found"]["videos"][0]["rig_id"] is None
    assert "Answer the questions" in d["next"]

    # rig wizard: template -> problems in plain words -> save
    t = served.get(f"/api/rig/template?id={cid}&camera_key={urllib.request.quote(key)}")
    assert t["camera_key"] == key and t["template"]["array"]["sensors"] == []
    # prefilled from every video of the camera: sound -> camera sync, channels from the clicker recording
    assert t["template"]["sync"]["method"] == "camera_audio" and t["template"]["array"]["recorder"]["n_channels"] == 4
    assert [s["match"]["width"] for s in t["template"]["camera"]["settings"]] == [320]
    problems = served.post("/api/rig/check", {"rig": t["template"]})["problems"]
    assert any("sensor" in p for p in problems) and any("camera a name" in p for p in problems)
    bad = served.post("/api/rig/save", {"id": cid, "rig": t["template"], "camera_key": key})
    assert not bad["ok"] and bad["problems"]
    offset = {**RIG4, "sync": {"method": "offset"}}
    assert any("offset" in p for p in served.post("/api/rig/check", {"rig": offset})["problems"])
    assert served.post("/api/rig/save", {"id": cid, "rig": RIG4, "camera_key": key})["ok"]
    served.wait(cid)
    assert any(p["rig_id"] == "test_rig4" and p["source"] == "yours" for p in served.get("/api/presets")["presets"])
    d = served.get(f"/api/campaign?id={cid}")
    assert [c["camera"] for c in d["found"]["clickers"]] == ["Test camera"] and len(d["found"]["boards"]) == 1
    assert d["status"]["code"] == "new" and "Check my data" in d["next"]

    # check my data
    served.post("/api/precheck", {"id": cid})
    served.wait(cid)
    d = served.get(f"/api/campaign?id={cid}")
    pc = d["precheck"]
    assert pc["status"] == "done" and pc["cards"] and d["status"]["code"] == "checked", pc
    assert pc["cards"][0]["title"].startswith("Test camera") and pc["cards"][0]["words"]
    code, report = served.raw(pc["report_url"])
    assert code == 200 and b"<" in report
    assert served.raw(pc["report_url"].replace(served.app.file_token, "x" * len(served.app.file_token)))[0] == 403
    assert served.app.token not in pc["report_url"] and pc["report_url"].startswith(served.app.files_base)   # T28/I17
    base = pc["report_url"].rsplit("/", 2)[0]
    assert served.raw(base + "/..%2F..%2F..%2Fconfig.json")[0] == 404      # nothing outside the work folder

    # park ("I'll record more") and add folders
    assert served.post("/api/park", {"id": cid})["ok"]
    assert served.get("/api/home")["campaigns"][0]["word"] == "Needs more recordings (demo)"

    # calculate until the review
    served.post("/api/continue", {"id": cid})
    served.wait(cid)
    d = served.get(f"/api/campaign?id={cid}")
    assert d["status"]["code"] == "review", (d["status"], d["checklist"])
    assert d["reviews"] and not d["reviews"][0]["done"] and d["reviews"][0]["minutes"] >= 1
    sc = served.get(f"/api/review_scope?id={cid}")                       # T30c: review scope before the review
    assert sc["sessions"] and sc["explanation"] and all(x["n_all"] is not None and not x["frozen"] for x in sc["sessions"])
    first = sc["sessions"][0]["session_id"]
    res = served.post("/api/review_scope", {"id": cid, "default": "gated", "sessions": {first: "all"}})
    assert res["ok"] and res["overview"]["default"] == "gated" and res["overview"]["sessions"][0]["choice"] == "all"
    assert not served.post("/api/review_scope", {"id": cid, "default": "most"})["ok"]
    session = d["reviews"][0]["session_dir"]
    assert "name" in served.post("/api/review/open", {"id": cid, "session_dir": session, "reviewer": " "},
                                 expect=400)["error"]
    assert "not one of the sessions" in served.post(
        "/api/review/open", {"id": cid, "session_dir": str(recordings), "reviewer": "Ana"}, expect=400)["error"]
    opened = served.post("/api/review/open", {"id": cid, "session_dir": session, "reviewer": "Ana"})
    assert opened["demo"]
    res = served.post("/api/review/finish", {"id": cid, "session_dir": session, "reviewer": ""})
    assert not res["ok"] and "name" in res["message"]
    for r in d["reviews"]:
        assert served.post("/api/review/finish", {"id": cid, "session_dir": r["session_dir"], "reviewer": "Ana"})["ok"]
    assert served.get("/api/home")["reviewer"] == "Ana"
    res = served.post("/api/review_scope", {"id": cid, "default": "gated", "sessions": {first: "gated"}})
    assert not res["ok"] and "already reviewed" in res["message"]          # frozen once reviewed

    # finish
    served.post("/api/continue", {"id": cid})
    served.wait(cid)
    d = served.get(f"/api/campaign?id={cid}")
    assert d["status"]["code"] == "done" and d["status"]["word"].startswith("Finished"), (d["status"], d["checklist"])
    assert d["results"]["report_url"] and d["results"]["profiles"]
    assert d["results"]["profiles"][0]["status"] == "provisional" and d["results"]["profiles"][0]["reasons"]
    assert served.raw(d["results"]["report_url"])[0] == 200
    assert sorted(str(p) for p in recordings.rglob("*")) == sources          # the recordings are never changed

    # the same folders open the same calibration
    again = served.post("/api/new", {"paths": [str(recordings)]})
    assert again == {"id": cid, "existed": True}
    served.wait(cid)


@needs_ffmpeg
def test_busy_campaign_refuses_changes(served, recordings):
    cid = served.post("/api/new", {"paths": [str(recordings / "board")]})["id"]
    served.wait(cid)
    wd = served.app.work_dir(cid)
    lock = cr.campaign_lock(wd)
    assert lock.try_acquire()
    try:
        d = served.get(f"/api/campaign?id={cid}")
        assert d["busy"] and d["status"]["code"] == "busy" and "working" in d["next"]
        err = served.post("/api/setting", {"id": cid, "recording_id": "x", "setting_id": "y"}, expect=409)
        assert "still working" in err["error"]
        assert served.post("/api/continue", {"id": cid}, expect=409)["error"]
        assert "Nothing started from this app" in served.post("/api/stop", {"id": cid}, expect=400)["error"]
    finally:
        lock.release()
    assert not served.get(f"/api/campaign?id={cid}")["busy"]


def test_progress_messages_are_plain():
    plain = app_mod.plain_message
    assert plain("in your terminal shell to install Julia 1.13.4 and update the `release` channel to that version.") == ""
    assert plain("  juliaup update") == "" and plain("\u2514 @ Main file.jl:3") == ""
    assert plain("\u250c Info: session Off/A: 380 events") == "session Off/A: 380 events"
    assert plain("\x1b[32mPC1: reading video 2 of 6\x1b[0m") == "PC1: reading video 2 of 6"


def test_next_action_for_missing_data():
    state = {"stages": {"S0_discover": {"status": "done"}, "S2_intrinsics": {"status": "pending"}}}
    text = app_mod.App.next_action(state, {"code": "more"}, {"status": "done", "overall": "insufficient"}, False)
    assert "Record more" in text and "Continue anyway" in text
    text = app_mod.App.next_action(state, {"code": "checked"}, {"status": "done", "overall": "marginal"}, False)
    assert "Continue to full calibration" in text


# ---------------------------------------------------------------- camera or hydrophones moved / re-mounted

def remounted(date, rig=RIG4):
    return {**rig, "mount": {"mounted_on": date, "remount_declared": True}}


def finish_all(served, cid):
    """Continue to the review, confirm every session (simulated) and continue to the end."""
    served.post("/api/continue", {"id": cid})
    served.wait(cid)
    for r in served.get(f"/api/campaign?id={cid}")["reviews"]:
        assert served.post("/api/review/finish", {"id": cid, "session_dir": r["session_dir"], "reviewer": "Ana"})["ok"]
    served.post("/api/continue", {"id": cid})
    served.wait(cid)


@needs_ffmpeg
def test_remount_reaches_acceptance_and_is_not_kept_for_later(served, recordings):
    cid = served.post("/api/new", {"paths": [str(recordings)]})["id"]
    served.wait(cid)
    key = next(i["form"]["camera_key"] for i in served.get(f"/api/campaign?id={cid}")["checklist"] if i.get("form"))
    served.get(f"/api/campaign?id={cid}")

    def check(rig):
        return served.post("/api/rig/check", {"rig": rig, "id": cid, "camera_key": key})

    assert any("Type the date" in p for p in check(remounted(None))["problems"])
    assert any("future" in p for p in check(remounted("2999-01-01"))["problems"])
    late = check(remounted("2026-02-01"))                          # the clicker was recorded on 2026-01-01
    assert not late["problems"] and "before that date" in late["warnings"][0] and "2026-01-01" in late["warnings"][0]
    assert check(remounted("2025-12-20")) == {"problems": [], "warnings": []}
    assert check(RIG4) == {"problems": [], "warnings": []}

    assert served.post("/api/rig/save", {"id": cid, "rig": remounted("2025-12-20"), "camera_key": key})["ok"]
    served.wait(cid)
    mount = served.get(f"/api/campaign?id={cid}")["rigs"]["test_rig4"]["mount"]
    assert mount == {"mounted_on": "2025-12-20", "remount_declared": True}
    saved = {p["rig_id"]: p["rig"] for p in served.get("/api/presets")["presets"]}["test_rig4"]
    assert saved["mount"]["remount_declared"] is False and saved["mount"]["mounted_on"] == "2025-12-20"

    finish_all(served, cid)
    configs = list(served.app.work_dir(cid).glob("fits/*/config_fit_acceptance.json"))
    assert configs and all(json.loads(p.read_text())["remount_declared"] is True for p in configs)


@needs_ffmpeg
def test_remount_after_the_review_keeps_the_review(served, recordings):
    cid = served.post("/api/new", {"paths": [str(recordings)]})["id"]
    served.wait(cid)
    key = next(i["form"]["camera_key"] for i in served.get(f"/api/campaign?id={cid}")["checklist"] if i.get("form"))
    assert served.post("/api/rig/save", {"id": cid, "rig": RIG4, "camera_key": key})["ok"]
    served.wait(cid)
    finish_all(served, cid)
    before = served.get(f"/api/campaign?id={cid}")
    assert before["status"]["code"] == "done"
    stored = before["rigs"]["test_rig4"]
    # as the rig screen sends it: the stored rig, empty optional texts added, the box ticked
    sent = remounted("2025-12-20", {**stored, "camera": {**stored["camera"], "settings": [
        {**s, "label": s.get("label", "")} for s in stored["camera"]["settings"]]}})
    warnings = served.post("/api/rig/check", {"rig": sent, "id": cid})["warnings"]
    assert any("already installed" in w for w in warnings), warnings
    assert served.post("/api/rig/save", {"id": cid, "rig": sent})["ok"]
    d = served.get(f"/api/campaign?id={cid}")
    assert d["rigs"]["test_rig4"] == remounted("2025-12-20", stored)            # nothing but the mount changed
    assert [r["session_dir"] for r in d["reviews"]] == [r["session_dir"] for r in before["reviews"]]
    served.post("/api/continue", {"id": cid})
    served.wait(cid)
    d = served.get(f"/api/campaign?id={cid}")
    assert all(r["done"] for r in d["reviews"]) and d["status"]["code"] == "done", d["status"]
    configs = served.app.work_dir(cid).glob("fits/*/config_fit_acceptance.json")
    assert any(json.loads(p.read_text())["remount_declared"] for p in configs)


def test_only_mount_changed_is_recognised():
    a = {"rig_id": "r", "label": "x", "camera": {"settings": [{"id": "s"}]}, "mount": {"remount_declared": False}}
    b = {"rig_id": "r", "label": "x", "camera": {"settings": [{"id": "s", "label": ""}]},
         "mount": {"remount_declared": True, "mounted_on": "2026-01-01"}}
    assert app_mod.rig_without_mount(a) == app_mod.rig_without_mount(b)
    assert app_mod.rig_without_mount(a) != app_mod.rig_without_mount({**a, "label": "y"})
    assert app_mod.remount_of(a) == (False, None) and app_mod.remount_of(b) == (True, "2026-01-01")


# ---------------------------------------------------------------- AI settings, config, setup check

def test_ai_settings_without_any_ai_run(served, monkeypatch):
    d = served.get("/api/ai")
    assert d["choice"] == "off" and "Codex" in d["default_message"]      # AI off by default since 2026-12-07
    assert served.post("/api/ai", {"choice": "default"})["ok"] and served.get("/api/ai")["choice"] == "default"
    assert served.post("/api/ai", {"choice": "off"})["ok"] and served.get("/api/ai")["choice"] == "off"
    assert served.post("/api/ai", {"choice": {"harness": "claude", "model": "haiku", "effort": ""}})["ok"]
    assert served.get("/api/ai")["choice"] == {"harness": "claude", "model": "haiku", "effort": None}
    assert served.post("/api/ai", {"choice": "banana"}, expect=400)["error"]
    assert "off" in served.post("/api/ai/test", {"choice": "off"})["message"]
    calls = []
    monkeypatch.setattr(pr, "check_choice", lambda choice, send_test=False, registry=None:
                        calls.append((choice, send_test)) or {"ok": True, "message": "ready"})
    assert served.post("/api/ai/test", {"choice": "default"})["ok"]
    assert calls == [("default", False)]                          # nothing is sent unless asked
    served.post("/api/ai", {"choice": {"harness": "command"}, "command": "mytool --out {out_csv}"})
    assert served.get("/api/ai")["command"] == "mytool --out {out_csv}"


def test_config(served, tmp_path):
    assert "not a folder" in served.post("/api/config", {"results_dir": str(tmp_path / "nope")}, expect=400)["error"]
    assert served.post("/api/config", {"results_dir": str(tmp_path), "reviewer": "Bo"})["ok"]
    assert served.app.config()["results_dir"] == str(tmp_path.resolve())


@pytest.mark.parametrize("system,ffmpeg_command", [("linux", "apt install ffmpeg"), ("macos", "brew install ffmpeg"),
                                                   ("windows", "winget install Gyan.FFmpeg")])
def test_setup_check_says_how_to_fix(tmp_path, monkeypatch, system, ffmpeg_command):
    monkeypatch.setattr(pr, "find_exe", lambda name: None)
    res = app_mod.setup_check(tmp_path / "results", FAKE_AI, system=system)
    by_id = {c["id"]: c for c in res["checks"]}
    assert not res["ok"]
    assert ffmpeg_command in by_id["ffmpeg"]["command"] and by_id["ffmpeg"]["url"].startswith("https://")
    assert by_id["julia"]["level"] == "missing" and by_id["julia"]["command"]
    assert by_id["uv"]["level"] == "optional" and by_id["ai_codex"]["ok"]
    assert ("os" in by_id) == (system != "linux")
    assert by_id["python"]["ok"], by_id["python"]


def test_setup_route(served):
    d = served.get("/api/setup")
    assert d["os"] in ("linux", "macos", "windows") and any(c["id"] == "python" for c in d["checks"])


# ---------------------------------------------------------------- review hand-off (T21's UI)

def test_review_server(served, tmp_path):
    from PIL import Image
    d = tmp_path / "session"
    (d / "frames").mkdir(parents=True)
    img = d / "frames" / "f0.png"
    Image.new("RGB", (64, 48), (9, 9, 9)).save(img)
    with open(d / "frames.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["frame_id", "image_path", "video_file", "frame_pts_s", "width", "height"])
        w.writeheader()
        w.writerow({"frame_id": "f0", "image_path": str(img), "video_file": "a.mp4", "frame_pts_s": 1, "width": 64,
                    "height": 48})
    url = served.app._review_server(d, "Ana")
    assert served.app._review_server(d, "Bo") == url                     # one server per session
    opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
    with opener.open(url + "api/items", timeout=20) as r:
        items = json.load(r)
    assert items["items"][0]["frame_id"] == "f0" and items["reviewer"] == "Bo"

    def code(path, data=None, headers=None):
        try:
            with opener.open(urllib.request.Request(url + path, data=data, headers=headers or {}), timeout=20) as r:
                return r.status
        except urllib.error.HTTPError as e:
            return e.code

    body = json.dumps({"decisions": {"f0": {"vis": "absent", "medium": "unknown"}}}).encode()
    assert code("api/items", headers={"Host": "evil.example"}) == 403
    assert code("api/save", body, {"Content-Type": "text/plain"}) == 403
    assert code("api/save", body, {"Content-Type": "application/json", "Origin": "http://evil.example"}) == 403
    assert code("api/save", body, {"Content-Type": "application/json"}) == 200
    assert json.loads((d / "review_work" / "review_state.json").read_text())["decisions"]["f0"]["vis"] == "absent"
    assert not (d / "annotations.csv").exists()


# ---------------------------------------------------------------- help page (the biologist guide)

def test_markdown_is_rendered_and_escaped(tmp_path, monkeypatch):
    monkeypatch.setattr(app_mod, "GUIDE_SCREENS", tmp_path)
    (tmp_path / "demo_01_home.png").write_bytes(b"png")
    out = app_mod.render_markdown("# T <script>x</script>\n\n- **bold** item\n\n| A | B |\n|---|---|\n"
                                  "| [here](../x/demo_01_home.png) | [gone](../x/demo_02_missing.png) |\n"
                                  "[bad](javascript:alert(1)) [web](https://example.org/a)\n")
    assert "<h1>T &lt;script&gt;" in out and "<script>" not in out
    assert "<li><b>bold</b> item</li>" in out and "<th>A</th>" in out and "---" not in out
    assert 'href="/guide-screens/demo_01_home.png"' in out and "<td>gone</td>" in out
    assert 'href="javascript' not in out
    assert 'href="https://example.org/a"' in out


def test_help_page_shows_the_guide(served):
    code, page = served.raw("/help")
    text = page.decode()
    assert code == 200 and "one-page guide" in text and "<table>" in text and "**" not in text
    assert "demo_" not in text.replace("/guide-screens/demo_", "")           # no raw relative links left
    guide = app_mod.GUIDE.read_text(encoding="utf-8")
    for name in sorted(set(__import__("re").findall(r"demo_\d\d_[a-z0-9_]+\.png", guide))):
        if (app_mod.GUIDE_SCREENS / name).is_file():
            assert served.raw("/guide-screens/" + name)[0] == 200, name
    for bad in ("/guide-screens/real_01_home.png", "/guide-screens/..%2Fx.png", "/guide-screens/demo_99_no.png"):
        assert served.raw(bad)[0] == 404, bad


# ---------------------------------------------------------------- launcher

def fake_install(tmp_path) -> Path:
    here = tmp_path / "install with space" / "tools" / "launchers"
    here.mkdir(parents=True)
    for name in ("run_calibration_assistant.sh", "Calibration Assistant.command", "venv_missing.html",
                 "start_failed.html"):
        shutil.copy2(TOOLS / "launchers" / name, here / name)
    return here


def run_launcher(here, tmp_path, name="run_calibration_assistant.sh"):
    env = {**os.environ, "CALIBRATION_ASSISTANT_NO_OPEN": "1", "CALIBRATION_ASSISTANT_HOME": str(tmp_path / "h")}
    return subprocess.run(["sh", str(here / name), "--demo"], env=env, capture_output=True, text=True, timeout=60)


@pytest.mark.skipif(os.name == "nt", reason="POSIX launcher")
def test_launcher_without_venv_shows_the_help_page(tmp_path):
    here = fake_install(tmp_path)
    for name in ("run_calibration_assistant.sh", "Calibration Assistant.command"):
        r = run_launcher(here, tmp_path, name)
        assert r.returncode == 1 and "not set up" in r.stdout and "venv_missing.html" in r.stdout, r


@pytest.mark.skipif(os.name == "nt", reason="POSIX launcher")
def test_launcher_runs_the_app_with_the_repo_python(tmp_path):
    here = fake_install(tmp_path)
    python = here.parents[1] / ".venv" / "bin" / "python"
    python.parent.mkdir(parents=True)
    python.write_text('#!/bin/sh\necho "args: $*"\nexit 0\n')
    python.chmod(0o755)
    r = run_launcher(here, tmp_path)
    assert r.returncode == 0 and "calibrate_rig_app.py --demo" in r.stdout and "-I -X utf8" in r.stdout, r
    python.write_text('#!/bin/sh\necho boom >&2\nexit 3\n')
    r = run_launcher(here, tmp_path)
    assert r.returncode == 3 and "start_failed.html" in r.stdout, r
    assert "boom" in (tmp_path / "h" / "launcher.log").read_text()


@pytest.mark.skipif(os.name == "nt" or shutil.which("desktop-file-validate") is None, reason="Linux desktop tools")
def test_linux_shortcut_install(tmp_path):
    home = tmp_path / "user"
    (home / "Desktop").mkdir(parents=True)
    env = {**os.environ, "HOME": str(home), "XDG_DATA_HOME": str(home / "share"), "XDG_CONFIG_HOME": str(home / "cfg")}
    r = subprocess.run(["sh", str(TOOLS / "launchers" / "install_linux_shortcut.sh")], env=env, capture_output=True,
                       text=True, timeout=60)
    assert r.returncode == 0, r.stderr
    entry = home / "share" / "applications" / "calibration-assistant.desktop"
    text = entry.read_text()
    assert f'Exec="{TOOLS}/launchers/run_calibration_assistant.sh"' in text
    for path in (entry, TOOLS / "launchers" / "Calibration Assistant.desktop"):
        assert subprocess.run(["desktop-file-validate", str(path)]).returncode == 0
    assert (home / "Desktop" / "Calibration Assistant.desktop").is_file()


def test_windows_launcher_files_use_crlf():
    for name in ("Calibration Assistant.bat", "Create desktop shortcut (Windows).bat", "make_windows_shortcut.ps1"):
        data = (TOOLS / "launchers" / name).read_bytes()
        assert b"\r\n" in data and data.count(b"\n") == data.count(b"\r\n"), name


# ---------------------------------------------------------------- network access (--host)

def test_remote_host_checks_and_key(tmp_path):
    """--host 0.0.0.0: another computer needs the ?key= address for the page, any allowed host name works, URLs use
    the name the page used, and the custom AI command cannot be changed from another computer."""
    app = app_mod.App(home=tmp_path / "home", demo=True)
    server = app_mod.make_server(app, 0, host="0.0.0.0", allow_hosts=["reviewer-pc.lan"])
    port = server.server_address[1]
    try:
        assert app.remote and "reviewer-pc.lan" in app.allowed_names
        assert app.host_ok(f"reviewer-pc.lan:{port}", port) and app.url_host() == "reviewer-pc.lan"
        assert app.files_url_base() == f"http://reviewer-pc.lan:{app.files_port}"
        assert not app.host_ok(f"evil.example:{port}", port) and not app.host_ok("reviewer-pc.lan:1", port)
        assert app.url_host() == "127.0.0.1"
    finally:
        server.server_close()
        server.files_server.server_close()
    local = app_mod.App(home=tmp_path / "home2", demo=True)
    s2 = app_mod.make_server(local, 0)
    try:
        assert not local.remote and local.allowed_names == {"127.0.0.1", "localhost"}
    finally:
        s2.server_close()
        s2.files_server.server_close()


def test_remote_page_needs_key_and_command_is_local_only(tmp_path):
    import types
    app = app_mod.App(home=tmp_path / "home", demo=True)
    app.bind_host = "0.0.0.0"
    sent = []
    h = types.SimpleNamespace(app=app, client_address=("192.168.1.20", 5555), path="/",
                              send_bytes=lambda code, body, ctype, cache=False: sent.append(code),
                              _host_ok=lambda: True, _file=None)
    h._from_this_computer = lambda: app_mod.Handler._from_this_computer(h)
    app_mod.Handler._get(h)
    assert sent == [403]                                  # no key: refused
    h.path = f"/?key={app.token}"
    app_mod.Handler._get(h)
    assert sent[-1] == 200
    h.client_address = ("127.0.0.1", 5555)
    h.path = "/"
    app_mod.Handler._get(h)
    assert sent[-1] == 200                                # this computer's own browser needs no key
