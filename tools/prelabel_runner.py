#!/usr/bin/env python3
"""AI pre-marking of the clicker (calibrate_rig stage S4, T16).

    run_prelabel(session_dir, choice, on_progress=None)
        -> {status: done|manual|skipped, harness, model, message, effort, frames, labelled}

`choice` is "default" (first ready tool of the registry's default chain: Codex with its newest Terra
model, then Claude Code with Haiku), "off", or {harness, model, effort}. Any problem gives status
"manual" with a plain message: the person then marks the frames. The marks go to prelabels.csv only; they
are suggestions that a person confirms in the review, never annotations.

The tools are described in tools/prelabel_harnesses.json; a personal file with the same name in the app
settings folder (CALIBRATION_ASSISTANT_HOME, default ~/.calibration_assistant) overrides entries. The
frame list, contact sheets, prompts and the merge are T21's tools/clicker_session_v2.py.

CLI (maintainer):
    prelabel_runner.py detect                        which tools are ready (sends no prompt)
    prelabel_runner.py run SESSION_DIR [--harness H --model M --effort E]
"""
from __future__ import annotations

import argparse
import concurrent.futures
import csv
import json
import math
import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
TOOLS = REPO / "tools"
if str(TOOLS) not in sys.path:
    sys.path.insert(0, str(TOOLS))

REGISTRY_PATH = TOOLS / "prelabel_harnesses.json"
STAGE = "S4_prelabel"
TEST_PROMPT = "Reply with the single word OK. Do not use any tools and do not write any file."
# Files a person's review owns; a tool that creates one during pre-marking has it set aside.
HUMAN_FILES = ("annotations.csv", "annotations.complete.json", "human_confirmation.json")


# ------------------------------------------------------------------ settings and registry

def app_home() -> Path:
    env = os.environ.get("CALIBRATION_ASSISTANT_HOME")
    return Path(env) if env else Path.home() / ".calibration_assistant"


def load_registry(path=None) -> dict:
    """The harness registry; entries of the personal override file replace those with the same id."""
    reg = json.loads(Path(path or REGISTRY_PATH).read_text(encoding="utf-8"))
    user = app_home() / "prelabel_harnesses.json"
    if path is None and user.is_file():
        try:
            over = json.loads(user.read_text(encoding="utf-8"))
        except ValueError:
            return reg
        by_id = {h["id"]: h for h in reg["harnesses"]}
        for h in over.get("harnesses", []):
            by_id[h["id"]] = {**by_id.get(h["id"], {}), **h}
        reg["harnesses"] = list(by_id.values())
        for k, v in over.items():
            if k != "harnesses":
                reg[k] = v
    return reg


def split_command(text: str) -> list[str]:
    """Split a command typed by the user into arguments (keeps Windows backslashes)."""
    posix = os.name != "nt"
    parts = shlex.split(str(text or ""), posix=posix)
    if not posix:
        parts = [p[1:-1] if len(p) >= 2 and p[0] == p[-1] and p[0] in "\"'" else p for p in parts]
    return parts


def save_custom_command(command_text: str) -> list[str]:
    """Store the user's own command for the "Other command" entry. Returns its arguments."""
    args = split_command(command_text)
    user = app_home() / "prelabel_harnesses.json"
    data = {}
    if user.is_file():
        try:
            data = json.loads(user.read_text(encoding="utf-8"))
        except ValueError:
            data = {}
    others = [h for h in data.get("harnesses", []) if h.get("id") != "command"]
    data["harnesses"] = others + [{"id": "command", "run_template": args, "command_text": command_text}]
    user.parent.mkdir(parents=True, exist_ok=True)
    user.write_text(json.dumps(data, indent=1) + "\n", encoding="utf-8")
    return args


def entry_of(registry: dict, harness_id: str) -> dict | None:
    return next((h for h in registry["harnesses"] if h["id"] == harness_id), None)


# ------------------------------------------------------------------ finding and running programs

def augmented_path(base: str | None = None) -> str:
    """PATH plus the usual install folders: a desktop icon often starts with a short PATH."""
    home = Path.home()
    extra = [home / ".local" / "bin", home / ".juliaup" / "bin", home / ".npm-global" / "bin"]
    if os.name == "nt":
        for var, sub in (("APPDATA", "npm"), ("LOCALAPPDATA", r"Microsoft\WindowsApps"),
                         ("LOCALAPPDATA", r"Microsoft\WinGet\Links")):
            if os.environ.get(var):
                extra.append(Path(os.environ[var]) / sub)
    else:
        extra += [Path("/opt/homebrew/bin"), Path("/usr/local/bin")]
    parts = [p for p in (base if base is not None else os.environ.get("PATH", "")).split(os.pathsep) if p]
    parts += [str(p) for p in extra if str(p) not in parts and p.is_dir()]
    return os.pathsep.join(parts)


def find_exe(name: str) -> str | None:
    return shutil.which(name, path=augmented_path())


def _child_env() -> dict:
    return {**os.environ, "PATH": augmented_path()}


def kill_tree(proc: subprocess.Popen) -> None:
    """Stop a process and everything it started (any OS), without changing its process group, so that a
    caller that cancels the whole run still reaches these children."""
    import psutil
    try:
        children = psutil.Process(proc.pid).children(recursive=True)
    except psutil.Error:
        children = []
    proc.kill()
    for child in children:
        try:
            child.kill()
        except psutil.Error:
            pass


def run_command(argv: list[str], *, cwd=None, stdin_text: str | None = None, timeout_s: float = 60,
                log_path: Path | None = None) -> dict:
    """Run one command (argument list, no shell). Returns {rc, out, timed_out, error}."""
    out_file = tempfile.TemporaryFile()
    try:
        try:
            proc = subprocess.Popen(argv, cwd=cwd, env=_child_env(), stdout=out_file, stderr=subprocess.STDOUT,
                                    stdin=subprocess.PIPE if stdin_text is not None else subprocess.DEVNULL)
        except OSError as e:
            return {"rc": None, "out": "", "timed_out": False, "error": str(e)}
        timed_out = False
        try:
            proc.communicate(None if stdin_text is None else stdin_text.encode("utf-8"), timeout=timeout_s)
        except subprocess.TimeoutExpired:
            timed_out = True
            kill_tree(proc)
            try:
                proc.communicate(timeout=15)
            except (subprocess.TimeoutExpired, ValueError, OSError):
                pass
        out_file.seek(0)
        out = out_file.read().decode("utf-8", errors="replace")
        if log_path is not None:
            log_path.parent.mkdir(parents=True, exist_ok=True)
            log_path.write_text(out[-200000:], encoding="utf-8")
        return {"rc": proc.returncode, "out": out, "timed_out": timed_out, "error": None}
    finally:
        out_file.close()


# ------------------------------------------------------------------ availability (sends no prompt)

def latest_model(slugs, pattern: str) -> str | None:
    """Highest version among the model names matching `pattern` (group 1 = dotted version)."""
    best = None
    for s in slugs:
        m = re.match(pattern, s)
        if m:
            version = tuple(int(x) for x in m.group(1).split("."))
            if best is None or version > best[0]:
                best = (version, s)
    return best[1] if best else None


def _codex_models(text: str) -> tuple[list[str], dict]:
    start = text.find("{")
    data = json.loads(text[start:]) if start >= 0 else {}
    models, efforts = [], {}
    for m in data.get("models", []):
        slug = m.get("slug")
        if slug and m.get("visibility", "list") == "list":
            models.append(slug)
            efforts[slug] = [e.get("effort") if isinstance(e, dict) else e
                             for e in m.get("supported_reasoning_levels") or []]
    return models, efforts


def detect(entry: dict) -> dict:
    """Is this tool installed and signed in, and which models does it offer? No prompt is sent."""
    label = entry.get("label") or entry["id"]
    res = {"id": entry["id"], "label": label, "installed": False, "logged_in": False, "ready": False,
           "version": None, "exe": None, "models": list(entry.get("models") or []), "model_efforts": {},
           "default_model": entry.get("default_model"), "efforts": list(entry.get("efforts") or []),
           "default_effort": entry.get("default_effort"), "message": ""}
    if entry["id"] == "command" or not entry.get("detect_cmd"):
        args = entry.get("run_template") or []
        if not args:
            res["message"] = "No command has been typed yet."
            return res
        exe = find_exe(args[0]) or (args[0] if Path(args[0]).is_file() else None)
        res.update(installed=bool(exe), logged_in=bool(exe), ready=bool(exe), exe=exe,
                   message="The command was found." if exe else f"The program '{args[0]}' was not found.",
                   command_text=entry.get("command_text") or " ".join(args))
        return res
    exe = find_exe(entry["detect_cmd"][0])
    if not exe:
        res["message"] = f"{label}: not installed. {entry.get('install_help', '')}".strip()
        return res
    res["exe"] = exe
    ver = run_command([exe, *entry["detect_cmd"][1:]], timeout_s=60)
    if ver["rc"] != 0:
        res["message"] = f"{label}: found, but it does not start. Install it again."
        return res
    res["installed"] = True
    res["version"] = (ver["out"].strip().splitlines() or [""])[0][:80]
    login_cmd = entry.get("login_cmd")
    if login_cmd:
        r = run_command([exe, *login_cmd[1:]], timeout_s=60)
        check, logged = entry.get("login_check", "exit0"), False
        if r["rc"] == 0:
            if check == "regex":
                logged = bool(re.search(entry.get("login_regex", "."), r["out"], re.MULTILINE))
            elif check == "json_true":
                try:
                    start = r["out"].find("{")
                    logged = json.JSONDecoder().raw_decode(r["out"][start:])[0].get(entry["login_key"]) is True
                except (ValueError, IndexError):
                    logged = False
            else:
                logged = True
        if not logged:
            res["message"] = f"{label}: found, but not signed in. Open a terminal once and sign in ({entry['id']})."
            return res
    res["logged_in"] = True
    if entry.get("models_cmd"):
        r = run_command([exe, *entry["models_cmd"][1:]], timeout_s=120)
        try:
            if r["rc"] == 0 and entry.get("models_format") == "codex_catalog":
                res["models"], res["model_efforts"] = _codex_models(r["out"])
            elif r["rc"] == 0:
                res["models"] = [x.strip() for x in r["out"].splitlines() if x.strip()]
        except ValueError:
            res["models"] = []
    if entry.get("default_model_regex"):
        res["default_model"] = latest_model(res["models"], entry["default_model_regex"])
        if res["default_model"] is None:
            res["message"] = f"{label}: signed in, but no suitable model was found in its model list."
            return res
    res["ready"] = True
    res["message"] = f"{label}: found, logged in" + (f", model {res['default_model']}" if res["default_model"] else "")
    return res


def detect_all(registry=None) -> dict:
    """{harnesses: [...], default: {harness, model, effort} | None, default_message}."""
    reg = registry or load_registry()
    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, len(reg["harnesses"]))) as ex:
        found = list(ex.map(detect, reg["harnesses"]))
    by_id = {f["id"]: f for f in found}
    default = None
    for hid in reg.get("default_chain", []):
        d = by_id.get(hid)
        if d and d["ready"]:
            default = {"harness": hid, "model": d["default_model"], "effort": d["default_effort"]}
            break
    if default:
        msg = f"Automatic would use {by_id[default['harness']]['label']} with the model {default['model']}."
    else:
        msg = "No AI tool is ready, so you would mark every frame yourself."
    return {"harnesses": found, "default": default, "default_message": msg}


# ------------------------------------------------------------------ choosing a tool

def _model_problem(det: dict, model: str | None) -> str | None:
    """Why `model` cannot be used with this tool (None: fine, as far as can be told without a prompt)."""
    hid, label = det["id"], det["label"]
    if hid == "command":
        return None
    if not model:
        return f"{label}: no model is chosen."
    if hid == "claude":
        if model in det["models"] or str(model).startswith("claude-"):
            return None
        return f"{label} does not know the model '{model}'. Use one of: {', '.join(det['models'])}."
    if det["models"] and model not in det["models"]:
        return f"{label} does not offer the model '{model}'. It offers: {', '.join(det['models'][:8])}."
    return None


def resolve_choice(choice, registry=None) -> dict:
    """{ok, entry, detection, harness, model, effort, message} for "default" or {harness, model, effort}."""
    reg = registry or load_registry()
    fail = {"ok": False, "entry": None, "detection": None, "harness": None, "model": None, "effort": None}
    if choice in (None, "", "default") or (isinstance(choice, dict) and not choice.get("harness")):
        reasons = []
        for hid in reg.get("default_chain", []):
            entry = entry_of(reg, hid)
            if entry is None:
                continue
            det = detect(entry)
            if det["ready"]:
                return {"ok": True, "entry": entry, "detection": det, "harness": hid, "model": det["default_model"],
                        "effort": det["default_effort"], "message": det["message"]}
            reasons.append(det["message"])
        return {**fail, "message": "No AI tool is ready. " + " ".join(reasons)}
    hid = choice.get("harness")
    entry = entry_of(reg, hid)
    if entry is None:
        return {**fail, "message": f"The AI tool '{hid}' is not known. Pick another one in the AI settings."}
    det = detect(entry)
    model = choice.get("model") or det["default_model"]
    effort = choice.get("effort") or det["default_effort"]
    out = {**fail, "entry": entry, "detection": det, "harness": hid, "model": model, "effort": effort}
    if not det["ready"]:
        return {**out, "message": det["message"]}
    problem = _model_problem(det, model)
    if problem:
        return {**out, "message": problem}
    allowed = det["model_efforts"].get(model) or det["efforts"]
    if choice.get("effort") and allowed and effort not in allowed:
        return {**out, "message": f"The effort '{effort}' is not available for {model}. Use one of: {', '.join(allowed)}."}
    return {**out, "ok": True, "message": det["message"]}


def build_command(entry: dict, exe: str, values: dict) -> list[str]:
    """Fill the placeholders of run_template. A nested list is dropped when a placeholder in it is empty."""
    values = {**values, "exe": exe}

    def fill(token):
        return re.sub(r"\{(\w+)\}", lambda m: str(values[m.group(1)] or "") if m.group(1) in values else m.group(0), token)

    argv = []
    for token in entry.get("run_template") or []:
        if isinstance(token, list):
            names = [n for t in token for n in re.findall(r"\{(\w+)\}", t)]
            if all(values.get(n) for n in names):
                argv += [fill(t) for t in token]
        else:
            argv.append(fill(token))
    if entry["id"] == "command" and argv:
        argv[0] = find_exe(argv[0]) or argv[0]
    return argv


def check_choice(choice, send_test=False, registry=None) -> dict:
    """The "Test" button. By default nothing is sent to the AI (installed, signed in, model listed).
    With send_test=True one very short message is sent, which uses a few tokens."""
    reg = registry or load_registry()
    r = resolve_choice(choice, reg)
    out = {k: r[k] for k in ("ok", "harness", "model", "effort", "message")}
    out["sent_test_message"] = False
    if not r["ok"]:
        return out
    label = r["detection"]["label"]
    if not send_test:
        out["message"] = f"{r['message']}. Nothing was sent to the AI."
        return out
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        prompt = tmp / "prompt.txt"
        prompt.write_text(TEST_PROMPT, encoding="utf-8")
        argv = build_command(r["entry"], r["detection"]["exe"], {
            "model": r["model"], "effort": r["effort"], "prompt_file": prompt, "images_dir": tmp,
            "out_csv": tmp / "out.csv", "out_dir": tmp, "session_dir": tmp})
        res = run_command(argv, cwd=tmp, timeout_s=reg.get("test_timeout_s", 180),
                          stdin_text=TEST_PROMPT if r["entry"].get("prompt_via") == "stdin" else None)
    out["sent_test_message"] = True
    if res["timed_out"]:
        return {**out, "ok": False, "message": f"{label} did not answer in time. Check the internet connection."}
    if res["rc"] != 0:
        tail = " ".join((res["error"] or res["out"] or "").strip().splitlines()[-2:])[:300]
        return {**out, "ok": False, "message": f"{label} stopped with an error: {tail}"}
    return {**out, "message": f"{label} answered. It is ready to pre-mark."}


# ------------------------------------------------------------------ one pre-marking run

def _frames(d: Path) -> list[dict]:
    """The frames to pre-mark: frames.csv, limited to the session's review scope when it has one (T29 phase 2)."""
    import clicker_session_v2 as cs
    scope = cs.review_scope_2(d)
    with open(d / "frames.csv", newline="") as f:
        return [r for r in csv.DictReader(f) if scope is None or r["frame_id"] in scope]


def _labelled_ids(path: Path, visibility) -> set[str]:
    if not path.is_file():
        return set()
    with open(path, newline="", encoding="utf-8", errors="replace") as f:
        return {r["frame_id"] for r in csv.DictReader(f) if r.get("frame_id") and r.get("visibility") in visibility}


def sanitize_rows(path: Path, sizes: dict, annotator: str) -> int:
    """Keep only well-formed rows of an AI output file (listed frames, known words, points inside the
    picture) and record who made them. Nothing is invented; a bad row is dropped. Returns the row count."""
    import clicker_session_v2 as cs

    def num(v):
        try:
            x = float(v)
        except (TypeError, ValueError):
            return None
        return x if math.isfinite(x) else None

    if not path.is_file():
        return 0
    good = {}
    with open(path, newline="", encoding="utf-8", errors="replace") as f:
        for r in csv.DictReader(f):
            r = {(k or "").strip(): (v or "").strip() for k, v in r.items() if isinstance(v, (str, type(None)))}
            fid, vis = r.get("frame_id"), (r.get("visibility") or "").lower()
            if fid not in sizes or fid in good or vis not in cs.VISIBILITY:
                continue
            row = {k: "" for k in cs.PRELABEL_FIELDS}
            row.update(frame_id=fid, visibility=vis, annotator=annotator, note=r.get("note", "")[:200],
                       medium=r.get("medium") if r.get("medium") in cs.MEDIA else "unknown")
            if vis in ("visible", "uncertain"):
                x, y, radius = num(r.get("x")), num(r.get("y")), num(r.get("uncertainty_px"))
                w, h = sizes[fid]
                if x is None or y is None or not (0 <= x < w and 0 <= y < h):
                    continue
                row.update(x=f"{x:g}", y=f"{y:g}", uncertainty_px=f"{radius:g}" if radius and radius > 0 else "")
            good[fid] = row
    cs.write_csv(path, list(good.values()), cs.PRELABEL_FIELDS)
    return len(good)


def _headless_appendix(width: int, height: int, out_csv: str) -> str:
    return f"""
HEADLESS RUN. Nobody can answer questions and there is no parent to message: when every listed frame has
a row, print the DONE line and stop. The picture size of THIS session is {width}x{height} pixels (this
replaces any other size written above); the previews are half that size, so multiply preview coordinates
by 2. The only file you may write is {out_csv}.
"""


def _set_aside_new_human_files(d: Path, before: set[str]) -> list[str]:
    moved = []
    for name in HUMAN_FILES:
        p = d / name
        if p.is_file() and name not in before:
            p.replace(d / f"{name}.rejected_ai_{int(time.time())}")
            moved.append(name)
    return moved


def run_prelabel(session_dir, choice="default", on_progress=None, registry=None) -> dict:
    """Pre-mark the frames of one prepared clicker session (see the module docstring)."""
    d = Path(session_dir).resolve()
    result = {"status": "manual", "harness": None, "model": None, "effort": None, "message": "",
              "frames": 0, "labelled": 0}

    def done(status, message, **extra):
        return {**result, "status": status, "message": message, **extra}

    def progress(message, fraction=None):
        if on_progress is not None:
            try:
                on_progress({"stage": STAGE, "message": message, "fraction": fraction})
            except Exception:  # a broken progress display never stops the work
                pass

    if choice in ("off", False):
        return done("skipped", "AI pre-marking is switched off. You mark every frame yourself.")
    try:
        import clicker_session_v2 as cs
        if not (d / "frames.csv").is_file():
            return done("manual", "There are no frames to pre-mark in this session.")
        frames = _frames(d)
        result["frames"] = len(frames)
        ids = [f["frame_id"] for f in frames]
        had = _labelled_ids(d / "prelabels.csv", cs.VISIBILITY)
        if frames and set(ids) <= had:
            return done("done", "Existing AI pre-marks were reused; no AI was run.", labelled=len(ids), reused=True)
        if not frames or not all(f.get("image_path") and Path(f["image_path"]).is_file() for f in frames):
            return done("manual", "The pictures to mark are missing, so the AI was not run. Prepare the "
                                  "recordings again, or mark the frames yourself.")

        reg = registry or load_registry()
        progress("Looking for an AI tool", 0.0)
        r = resolve_choice(choice, reg)
        result.update(harness=r["harness"], model=r["model"], effort=r["effort"])
        if not r["ok"]:
            return done("manual", f"{r['message']} You mark the frames yourself.")
        entry, det = r["entry"], r["detection"]
        label = det["label"]
        annotator = r["model"] or r["harness"]

        work = d / "review_work"
        if not (work / "screening.csv").is_file() or not (work / "previews").is_dir():
            progress("Making small pictures for the AI", 0.02)
            cs.previews(d)
        sheets = cs.contact_sheets(d)
        plan = cs.terra_chunks(d, size=int(reg.get("chunk_size", 60)), parent="the program that started you")
        chunks = plan["chunks"]
        sizes = {f["frame_id"]: (int(float(f["width"])), int(float(f["height"]))) for f in frames}
        width, height = sizes[ids[0]]
        before = {n for n in HUMAN_FILES if (d / n).is_file()}
        logs = work / "prelabel_logs"
        timeout = float(reg.get("chunk_timeout_s", 1800))

        def run_chunk(chunk):
            out_csv = Path(chunk["out"])
            text = cs.terra_prompt(d, "the program that started you", only=chunk["list"], out_csv=out_csv,
                                   sheets=sheets, write=False, model=annotator, effort=r["effort"] or "default")
            text += _headless_appendix(width, height, str(out_csv))
            prompt_file = Path(chunk["prompt"])
            cs.atomic_write(prompt_file, text)
            argv = build_command(entry, det["exe"], {
                "model": r["model"], "effort": r["effort"], "prompt_file": prompt_file,
                "images_dir": work / "previews", "out_csv": out_csv, "out_dir": out_csv.parent, "session_dir": d})
            res = run_command(argv, cwd=out_csv.parent, timeout_s=timeout,
                              stdin_text=text if entry.get("prompt_via") == "stdin" else None,
                              log_path=logs / f"chunk_{chunk['chunk']:02d}.log")
            listed = set(Path(chunk["list"]).read_text().split()[1:])
            kept = sanitize_rows(out_csv, {k: v for k, v in sizes.items() if k in listed}, annotator)
            if res["timed_out"]:
                return f"{label} took longer than {timeout / 60:.0f} minutes"
            if res["rc"] != 0:
                return f"{label} stopped with an error"
            if kept == 0:
                return f"{label} wrote no usable marks"
            return None

        problems = []
        if chunks:
            total = len(chunks)
            progress(f"{label} is pre-marking part 1 of {total}", 0.05)
            first = run_chunk(chunks[0])
            if first:
                problems.append(first)
            elif total > 1:
                finished = 1
                with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, int(reg.get("parallel", 2)))) as ex:
                    for fut in concurrent.futures.as_completed([ex.submit(run_chunk, c) for c in chunks[1:]]):
                        finished += 1
                        progress(f"{label} has pre-marked {finished} of {total} parts", finished / total)
                        if fut.result():
                            problems.append(fut.result())
        moved = _set_aside_new_human_files(d, before)
        try:
            merged = cs.merge_prelabels(d)
        except SystemExit as e:
            return done("manual", "The AI marks could not be combined, so mark the frames yourself.", detail=str(e))
        result["labelled"] = merged["labelled"]
        note = f" (It also tried to write {', '.join(moved)}; that was set aside.)" if moved else ""
        if merged["missing"] == 0:
            return done("done", f"{label} suggested positions for all {merged['frames']} frames. "
                                f"Check them in the review.{note}", labelled=merged["labelled"])
        why = problems[0] if problems else f"{label} skipped some frames"
        have = (f"It suggested positions for {merged['labelled']} of {merged['frames']} frames; mark the rest yourself."
                if merged["labelled"] else "Mark the frames yourself.")
        return done("manual", f"{why}. {have}{note}", labelled=merged["labelled"])
    except Exception as e:  # any failure falls back to the human review
        return done("manual", "AI pre-marking failed. You can mark every frame yourself in the review.",
                    detail=f"{type(e).__name__}: {e}")


# ------------------------------------------------------------------ CLI

def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("detect")
    a = sub.add_parser("run")
    a.add_argument("session_dir")
    a.add_argument("--harness")
    a.add_argument("--model")
    a.add_argument("--effort")
    args = ap.parse_args(argv)
    if args.cmd == "detect":
        print(json.dumps(detect_all(), indent=1, default=str))
        return 0
    choice = {"harness": args.harness, "model": args.model, "effort": args.effort} if args.harness else "default"
    res = run_prelabel(args.session_dir, choice, on_progress=lambda p: print(p["message"], file=sys.stderr))
    print(json.dumps(res, indent=1))
    return 0 if res["status"] != "manual" else 1


if __name__ == "__main__":
    raise SystemExit(main())
