"""Tests of tools/prelabel_runner.py with FAKE AI commands only: no AI tool is ever started.

    .venv/bin/python -I -m pytest -p no:cacheprovider -q tools/test_prelabel_runner.py
"""
import csv
import json
import os
import sys
from pathlib import Path

import pytest

TOOLS = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOLS))

import prelabel_runner as pr  # noqa: E402

# A stand-in for any harness CLI. argv: MODE then --out FILE [--prompt FILE]; stdin may carry the prompt.
FAKE = r'''
import sys, re, time, json, os
mode = sys.argv[1]
args = sys.argv[2:]
if mode == "version": print("fake-cli 1.0"); sys.exit(0)
if mode == "login_ok": print("Logged in using Test"); sys.exit(0)
if mode == "login_bad": print("Not logged in"); sys.exit(1)
if mode == "models":
    print(json.dumps({"models": [
        {"slug": "gpt-5.6-terra", "visibility": "list", "supported_reasoning_levels": [{"effort": "low"}]},
        {"slug": "gpt-6.1-terra", "visibility": "list", "supported_reasoning_levels": [{"effort": "high"}]},
        {"slug": "gpt-9-terra", "visibility": "hide"},
        {"slug": "gpt-6-sol", "visibility": "list"}]})); sys.exit(0)
opts = dict(zip(args[0::2], args[1::2]))
prompt = sys.stdin.read() if "--prompt" not in opts else open(opts["--prompt"], encoding="utf-8").read()
if "single word OK" in prompt: print("OK"); sys.exit(0)
if mode == "crash": print("boom: no quota"); sys.exit(3)
if mode == "hang": time.sleep(60); sys.exit(0)
if mode == "silent": sys.exit(0)
out = re.search(r"Write ONLY (\S+) \(save", prompt).group(1) if "--out" not in opts else opts["--out"]
lst = re.search(r"listed in (\S+) \(one per line", prompt).group(1)
ids = open(lst).read().split()[1:]
with open(out, "w") as f:
    f.write("frame_id,x,y,visibility,medium,uncertainty_px,note,annotator\n")
    for i, fid in enumerate(ids):
        if mode == "partial" and i == 0: continue
        if mode == "bad":
            f.write(f"{fid},999999,5,visible,underwater,10,outside,me\n")
            f.write("not_a_frame,1,1,visible,underwater,10,x,me\n")
            continue
        f.write(f"{fid},{10 + i},20,visible,weird,12,ok,someone-else\n")
if mode == "forge":
    d = os.path.dirname(os.path.dirname(os.path.dirname(out)))
    open(os.path.join(d, "annotations.csv"), "w").write("frame_id\n")
'''


@pytest.fixture
def fake(tmp_path, monkeypatch):
    monkeypatch.setenv("CALIBRATION_ASSISTANT_HOME", str(tmp_path / "home"))
    path = tmp_path / "fake_cli.py"
    path.write_text(FAKE, encoding="utf-8")
    return path


def entry(fake, hid, mode, login="login_ok", models=True, default_model=None, prompt_via="stdin"):
    py = sys.executable
    e = {"id": hid, "label": hid.title(), "detect_cmd": [py, str(fake), "version"],
         "login_cmd": [py, str(fake), login], "login_check": "regex", "login_regex": r"(?i)^\s*logged in",
         "default_model": default_model, "default_effort": "high", "efforts": ["low", "high"],
         "prompt_via": prompt_via, "run_template": ["{exe}", str(fake), mode]}
    if models:
        e.update(models_cmd=[py, str(fake), "models"], models_format="codex_catalog",
                 default_model_regex=r"^gpt-(\d+(?:\.\d+)*)-terra$")
    return e


def registry(*entries, **kw):
    return {"default_chain": [e["id"] for e in entries], "chunk_size": 4, "parallel": 2,
            "chunk_timeout_s": 60, "test_timeout_s": 30, "harnesses": list(entries), **kw}


@pytest.fixture
def session(tmp_path):
    from PIL import Image
    d = tmp_path / "session"
    (d / "frames").mkdir(parents=True)
    rows = []
    for i in range(10):
        img = d / "frames" / f"f{i:02d}.png"
        Image.new("RGB", (320, 240), (10 * i, 40, 40)).save(img)
        rows.append({"frame_id": f"f{i:02d}", "image_path": str(img), "video_file": "a.mp4", "frame_pts_s": i,
                     "width": 320, "height": 240})
    with open(d / "frames.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    return d


def read(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def test_latest_model():
    names = ["gpt-5.6-terra", "gpt-6.1-terra", "gpt-6-terra", "gpt-6.2-sol"]
    assert pr.latest_model(names, r"^gpt-(\d+(?:\.\d+)*)-terra$") == "gpt-6.1-terra"
    assert pr.latest_model(["x"], r"^gpt-(\d+)-terra$") is None


def test_shipped_registry_matches_the_default_chain():
    reg = pr.load_registry(pr.REGISTRY_PATH)
    assert reg["default_chain"] == ["codex", "claude"]
    assert pr.entry_of(reg, "claude")["default_model"] == "haiku"
    assert pr.latest_model(["gpt-6.1-terra"], pr.entry_of(reg, "codex")["default_model_regex"]) == "gpt-6.1-terra"
    codex = pr.build_command(pr.entry_of(reg, "codex"), "/x/codex", {"model": "m", "effort": None, "out_dir": "/o"})
    assert codex[0] == "/x/codex" and codex[-1] == "-" and "-c" not in codex  # no effort -> option dropped
    claude = pr.build_command(pr.entry_of(reg, "claude"), "claude", {"model": "haiku", "effort": "low"})
    assert claude[claude.index("--effort") + 1] == "low" and "--model" in claude


def test_detection_and_default_chain(fake):
    reg = registry(entry(fake, "codex", "ok"), entry(fake, "claude", "ok", models=False, default_model="haiku"))
    info = pr.detect_all(reg)
    assert info["default"] == {"harness": "codex", "model": "gpt-6.1-terra", "effort": "high"}
    assert "found, logged in" in info["harnesses"][0]["message"]
    # codex not signed in -> claude with haiku
    reg = registry(entry(fake, "codex", "ok", login="login_bad"),
                   entry(fake, "claude", "ok", models=False, default_model="haiku"))
    r = pr.resolve_choice("default", reg)
    assert (r["ok"], r["harness"], r["model"]) == (True, "claude", "haiku")
    # nothing ready -> manual, with a plain reason
    reg = registry(entry(fake, "codex", "ok", login="login_bad"))
    r = pr.resolve_choice("default", reg)
    assert not r["ok"] and "not signed in" in r["message"]


def test_unknown_model_and_effort_are_refused(fake):
    reg = registry(entry(fake, "codex", "ok"))
    assert "does not offer" in pr.resolve_choice({"harness": "codex", "model": "gpt-1"}, reg)["message"]
    bad = pr.resolve_choice({"harness": "codex", "model": "gpt-6.1-terra", "effort": "ultra"}, reg)
    assert not bad["ok"] and "not available" in bad["message"]
    assert not pr.resolve_choice({"harness": "nope"}, reg)["ok"]


def test_run_all_frames(fake, session):
    messages = []
    res = pr.run_prelabel(session, "default", on_progress=messages.append, registry=registry(entry(fake, "codex", "ok")))
    assert (res["status"], res["harness"], res["model"]) == ("done", "codex", "gpt-6.1-terra"), res
    assert res["labelled"] == res["frames"] == 10
    rows = read(session / "prelabels.csv")
    assert len(rows) == 10
    assert {r["annotator"] for r in rows} == {"gpt-6.1-terra"}   # the real model, whatever the tool wrote
    assert {r["medium"] for r in rows} == {"unknown"}            # an unknown word is not kept
    assert not (session / "annotations.csv").exists()            # pre-marks never become annotations
    prompt = (session / "review_work" / "terra_chunks" / "prompt_chunk_01.txt").read_text()
    assert "320x240" in prompt and "HEADLESS RUN" in prompt
    assert messages and all(m["stage"] == "S4_prelabel" for m in messages)
    # a second run reuses the file and starts nothing
    again = pr.run_prelabel(session, "default", registry=registry(entry(fake, "codex", "crash")))
    assert again["status"] == "done" and again["reused"]


def test_generic_command_with_prompt_file(fake, session):
    e = entry(fake, "command", "ok", prompt_via="file", models=False)
    e.update(detect_cmd=None, login_cmd=None,
             run_template=[sys.executable, str(fake), "ok", "--prompt", "{prompt_file}"])
    res = pr.run_prelabel(session, {"harness": "command", "model": None, "effort": None}, registry=registry(e))
    assert res["status"] == "done", res


@pytest.mark.parametrize("mode,words", [("crash", "stopped with an error"), ("silent", "wrote no usable marks"),
                                        ("bad", "wrote no usable marks")])
def test_failures_fall_back_to_manual(fake, session, mode, words):
    res = pr.run_prelabel(session, "default", registry=registry(entry(fake, "codex", mode)))
    assert res["status"] == "manual" and words in res["message"], res
    assert "mark the frames yourself" in res["message"].lower()
    assert res["labelled"] == 0
    assert not (session / "annotations.csv").exists()


def test_timeout_kills_the_tool(fake, session):
    res = pr.run_prelabel(session, "default",
                          registry=registry(entry(fake, "codex", "hang"), chunk_timeout_s=1.5))
    assert res["status"] == "manual" and "took longer" in res["message"], res


def test_partial_marks_are_kept_and_reported(fake, session):
    res = pr.run_prelabel(session, "default", registry=registry(entry(fake, "codex", "partial")))
    assert res["status"] == "manual" and res["labelled"] == 7, res      # 3 chunks, one frame skipped in each
    assert "7 of 10" in res["message"]


def test_a_tool_that_writes_annotations_is_set_aside(fake, session):
    res = pr.run_prelabel(session, "default", registry=registry(entry(fake, "codex", "forge")))
    assert not (session / "annotations.csv").exists()
    assert list(session.glob("annotations.csv.rejected_ai_*")) and "set aside" in res["message"]


def test_off_missing_frames_and_missing_pictures(fake, session, tmp_path):
    reg = registry(entry(fake, "codex", "ok"))
    assert pr.run_prelabel(session, "off", registry=reg)["status"] == "skipped"
    assert pr.run_prelabel(tmp_path / "nothing", "default", registry=reg)["status"] == "manual"
    (session / "frames" / "f03.png").unlink()
    res = pr.run_prelabel(session, "default", registry=reg)
    assert res["status"] == "manual" and "pictures to mark are missing" in res["message"]


def test_no_tool_ready_is_manual(fake, session):
    res = pr.run_prelabel(session, "default", registry=registry(entry(fake, "codex", "ok", login="login_bad")))
    assert res["status"] == "manual" and "No AI tool is ready" in res["message"]


def test_check_choice_sends_nothing_unless_asked(fake):
    reg = registry(entry(fake, "codex", "crash"))   # any real run of this tool would fail
    r = pr.check_choice("default", registry=reg)
    assert r["ok"] and not r["sent_test_message"] and "Nothing was sent" in r["message"]
    r = pr.check_choice("default", send_test=True, registry=reg)   # the fake answers the test message with OK
    assert r["ok"] and r["sent_test_message"]


def test_custom_command_is_saved_and_loaded(fake, tmp_path):
    cmd = f'"{sys.executable}" "{fake}" ok --prompt {{prompt_file}}'
    args = pr.save_custom_command(cmd)
    assert args[-1] == "{prompt_file}" and len(args) == 5
    reg = pr.load_registry()
    e = pr.entry_of(reg, "command")
    assert e["run_template"] == args and e["prompt_via"] == "file" and e["label"] == "Other command"
    assert pr.detect(e)["ready"]
