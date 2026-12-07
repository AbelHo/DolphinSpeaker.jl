#!/usr/bin/env python3
"""Calibration Assistant: the local web app of the calibrate_rig driver (T16).

Start it with the launcher in tools/launchers/ (double-click), or:

    .venv/bin/python -I tools/calibrate_rig_app.py [--demo] [--port N] [--no-browser]

A small server listens on 127.0.0.1 (or --host 0.0.0.0 for review from another computer: one port, T30d) and the
browser opens. Everything goes through the Python API of
tools/calibrate_rig.py (T15); long work runs in a separate process (cr.launch), so closing the app does
not stop it. The review screen is T21's (tools/clicker_session_v2.py), served from inside this app.
--demo uses the driver's simulated mode: nothing is measured or installed.

Settings are kept in ~/.calibration_assistant (CALIBRATION_ASSISTANT_HOME). Cross-platform (Linux, macOS,
Windows): pathlib, argument lists, no shell.
"""
from __future__ import annotations

import argparse
import datetime as _dt
import hashlib
import hmac
import html
import json
import math
import mimetypes
import os
import re
import secrets
import shutil
import socket
import string
import subprocess
import sys
import tempfile
import threading
import time
import traceback
import urllib.error
import urllib.parse
import urllib.request
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
TOOLS = REPO / "tools"
STATIC = TOOLS / "calibrate_rig_app"
GUIDE = REPO / "docs" / "calibrate_rig_biologist_guide.md"
GUIDE_SCREENS = REPO / "docs" / "images" / "calibrate_rig"   # committed demo screenshots the guide links to
LAUNCHERS = TOOLS / "launchers"
if str(TOOLS) not in sys.path:
    sys.path.insert(0, str(TOOLS))

import prelabel_runner as pr  # noqa: E402

DEFAULT_PORT = 8765
SECONDS_PER_FRAME = 5          # review time estimate
IDLE_EXIT_S = 3 * 3600         # the server stops itself when no page has been open this long
VIDEO_EXT = {".mp4", ".mov", ".mkv", ".avi", ".m4v", ".mts", ".m2ts", ".lrv", ".webm", ".mpg", ".wmv", ".360"}
AUDIO_EXT = {".wav", ".flac", ".aif", ".aiff", ".mp3", ".m4a", ".ogg", ".wv", ".caf", ".bwf", ".rf64", ".w64"}
STAGE_HINTS = {   # rough, shown before a step has run
    "S0_discover": "a minute or two",
    "S1_board_coverage": "a few minutes to an hour, depending on how much video there is",
    "S2_intrinsics": "about 10 to 60 minutes per camera setting",
    "S3_prepare": "about 5 to 20 minutes per clicker recording",
    "S4_prelabel": "about 5 to 30 minutes per recording when the AI is on",
    "S5_review": "about 5 seconds per picture, done by you",
    "S6_fit": "a few minutes to half an hour per camera setting",
    "S7_install": "a few minutes",
    "S8_smoke": "optional; about 5 to 15 minutes when a dolphin recording is chosen",
    "S9_report": "a minute",
}
VERDICT_TEXT = {"sufficient": ("good", "Enough data, continue"),
                "marginal": ("borderline", "Probably enough; the result may be provisional"),
                "insufficient": ("bad", "Record more first")}


class AppError(Exception):
    """A problem to show to the user: plain message, optional technical details, HTTP status."""

    def __init__(self, message, details="", status=400):
        super().__init__(message)
        self.message, self.details, self.status = message, details, status


def now() -> str:
    return _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds")


def read_json(path, default=None):
    try:
        return json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return default


def write_json(path, obj):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f"{path.name}.tmp.{os.getpid()}.{threading.get_ident()}")
    tmp.write_text(json.dumps(obj, indent=1, default=str) + "\n", encoding="utf-8")
    os.replace(tmp, path)


def campaign_id(work_dir) -> str:
    return hashlib.sha1(str(Path(work_dir).resolve()).encode("utf-8")).hexdigest()[:12]


def _is_inside(path: Path, base: Path) -> bool:
    try:
        path.resolve().relative_to(base.resolve())
        return True
    except (ValueError, OSError):
        return False


_ANSI = re.compile(r"\x1b\[[0-9;?]*[A-Za-z]")
_NOISE = re.compile(r"juliaup|`release` channel|terminal shell|latest version of Julia|^[\u2502\u2514]")


def plain_message(text) -> str:
    """The last log line of a job, made readable: no colour codes, log decorations or update notices."""
    line = _ANSI.sub("", str(text or "")).strip()
    if _NOISE.search(line):
        return ""
    return re.sub(r"^\u250c\s*|^\[\s*|^(Info|Warning):\s*", "", re.sub(r"^\u250c\s*", "", line))[:160]


def rig_without_mount(rig) -> dict:
    """The rig apart from its mounting facts, ignoring empty values (to see whether only 'mount' changed)."""
    def clean(v):
        if isinstance(v, dict):
            return {k: clean(x) for k, x in v.items() if x is not None and x != ""}
        return [clean(x) for x in v] if isinstance(v, list) else v
    return clean({k: v for k, v in (rig or {}).items() if k != "mount"})


def remount_of(rig) -> tuple:
    """(re-mounting declared?, its date) of a rig."""
    mount = (rig or {}).get("mount") or {}
    declared = bool(mount.get("remount_declared"))
    return declared, mount.get("mounted_on") if declared else None


def folder_label(paths) -> str:
    parts = [Path(p).name or str(p) for p in paths or []]
    return ", ".join(parts[:3]) + (f" and {len(parts) - 3} more" if len(parts) > 3 else "")


# ====================================================================== operating system helpers

def os_name() -> str:
    return "windows" if os.name == "nt" else "macos" if sys.platform == "darwin" else "linux"


def open_in_file_manager(path: Path) -> None:
    if os.name == "nt":
        os.startfile(str(path))  # type: ignore[attr-defined]
    else:
        exe = "open" if sys.platform == "darwin" else "xdg-open"
        if not shutil.which(exe):
            raise AppError(f"The folder could not be opened automatically. It is here: {path}")
        subprocess.Popen([exe, str(path)], stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                         stderr=subprocess.DEVNULL)


def browse_roots() -> list[dict]:
    """Starting points of the folder chooser: home folders and every connected drive."""
    roots, seen = [], set()

    def add(label, p):
        p = Path(p)
        try:
            if p.is_dir() and str(p) not in seen:
                seen.add(str(p))
                roots.append({"name": label, "path": str(p)})
        except OSError:
            pass

    home = Path.home()
    if os.environ.get("CALF_ROOT"):
        add("Lab recordings", Path(os.environ["CALF_ROOT"]) / "upload")
    add("Home", home)
    for name in ("Desktop", "Documents", "Videos", "Movies", "Downloads"):
        add(name, home / name)
    if os.name == "nt":
        drives = os.listdrives() if hasattr(os, "listdrives") else \
            [f"{d}:\\" for d in string.ascii_uppercase if os.path.exists(f"{d}:\\")]
        for d in drives:
            add(f"Drive {d}", d)
    else:
        bases = [Path("/Volumes")] if sys.platform == "darwin" else \
            [Path("/media") / home.name, Path("/run/media") / home.name, Path("/media"), Path("/mnt")]
        for base in bases:
            try:
                for child in sorted(base.iterdir()):
                    if child.is_dir() and any(True for _ in child.iterdir()):
                        add(f"Drive: {child.name}", child)
            except OSError:
                continue
        add("This computer", "/")
    return roots


def browse(path: str | None) -> dict:
    if not path:
        return {"path": "", "parent": None, "roots": browse_roots(), "dirs": [], "videos": 0, "sounds": 0,
                "others": 0, "files": []}
    p = Path(path).expanduser()
    if not p.is_dir():
        raise AppError(f"The folder {path} is not there. Is the drive connected?")
    dirs, files, videos, sounds, others = [], [], 0, 0, 0
    try:
        entries = sorted(os.scandir(p), key=lambda e: e.name.lower())
    except PermissionError:
        raise AppError(f"This computer does not allow looking inside {p.name or p}.")
    for e in entries:
        if e.name.startswith(".") or e.name in ("$RECYCLE.BIN", "System Volume Information"):
            continue
        try:
            if e.is_dir():
                dirs.append({"name": e.name, "path": e.path})
                continue
        except OSError:
            continue
        ext = os.path.splitext(e.name)[1].lower()
        kind = "video" if ext in VIDEO_EXT else "sound" if ext in AUDIO_EXT else "other"
        videos, sounds, others = videos + (kind == "video"), sounds + (kind == "sound"), others + (kind == "other")
        if len(files) < 200:
            files.append({"name": e.name, "kind": kind})
    parent = "" if p.parent == p else str(p.parent)
    return {"path": str(p), "parent": parent, "roots": browse_roots(), "dirs": dirs, "videos": videos,
            "sounds": sounds, "others": others, "files": files}


# ====================================================================== the help page (the guide, a small Markdown subset)

def _md_inline(text: str) -> str:
    """**bold** and [label](target) on escaped text. Pictures of the guide are served by the app when this
    computer has them; any other target must be a web address, else only the label is shown."""
    out = html.escape(text, quote=True)

    def link(m):
        label, target = m.group(1), m.group(2)
        name = target.rsplit("/", 1)[-1]
        if re.fullmatch(r"demo_\d\d_[a-z0-9_]+\.png", name):
            if not (GUIDE_SCREENS / name).is_file():
                return label
            target = "/guide-screens/" + name
        elif not target.startswith(("https://", "http://")):
            return label
        return f'<a href="{target}" target="_blank" rel="noopener noreferrer">{label}</a>'

    out = re.sub(r"\[([^\]]+)\]\(([^)\s]+)\)", link, out)
    return re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", out)


def render_markdown(text: str) -> str:
    """Headings, paragraphs, bullet lists and tables; everything else is plain text. HTML is escaped."""
    html_parts, bullets, rows = [], [], []

    def flush():
        if bullets:
            html_parts.append("<ul>" + "".join(f"<li>{_md_inline(b)}</li>" for b in bullets) + "</ul>")
            bullets.clear()
        if rows:
            cells = [[c.strip() for c in r.strip().strip("|").split("|")] for r in rows
                     if not re.fullmatch(r"[\s|:-]+", r)]
            head = "".join(f"<th>{_md_inline(c)}</th>" for c in cells[0]) if cells else ""
            body = "".join("<tr>" + "".join(f"<td>{_md_inline(c)}</td>" for c in r) + "</tr>" for r in cells[1:])
            html_parts.append(f"<table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table>")
            rows.clear()

    for line in text.splitlines():
        heading = re.match(r"(#{1,3})\s+(.*)", line)
        if line.startswith("- "):
            if rows:
                flush()
            bullets.append(line[2:])
        elif line.startswith("|"):
            if bullets:
                flush()
            rows.append(line)
        else:
            flush()
            if heading:
                n = len(heading.group(1))
                html_parts.append(f"<h{n}>{_md_inline(heading.group(2))}</h{n}>")
            elif line.strip():
                html_parts.append(f"<p>{_md_inline(line)}</p>")
    flush()
    return "\n".join(html_parts)


# ====================================================================== setup check

def _version_of(exe, args=("--version",), timeout=90, contains=""):
    r = pr.run_command([exe, *args], timeout_s=timeout)
    if r["rc"] != 0:
        return None
    lines = r["out"].strip().splitlines() or [""]
    return next((x for x in lines if contains in x), lines[0])[:100]       # skip e.g. juliaup update notices


FIXES = {
    "uv": {"linux": "curl -LsSf https://astral.sh/uv/install.sh | sh",
           "macos": "curl -LsSf https://astral.sh/uv/install.sh | sh",
           "windows": 'powershell -ExecutionPolicy ByPass -c "irm https://astral.sh/uv/install.ps1 | iex"',
           "url": "https://docs.astral.sh/uv/getting-started/installation/"},
    "julia": {"linux": "curl -fsSL https://install.julialang.org | sh",
              "macos": "curl -fsSL https://install.julialang.org | sh",
              "windows": "winget install --name Julia --id 9NJNWW8PVKMN -e -s msstore",
              "url": "https://julialang.org/downloads/"},
    "ffmpeg": {"linux": "sudo apt install ffmpeg", "macos": "brew install ffmpeg",
               "windows": "winget install Gyan.FFmpeg", "url": "https://ffmpeg.org/download.html"},
}


def write_probe(folder: Path) -> None:
    """Raise OSError when `folder` cannot be written. The probe file has a unique name made by an exclusive create
    (T28/M01), so an existing file is never truncated or deleted."""
    fd, name = tempfile.mkstemp(prefix=".write_test_", dir=str(folder))
    try:
        os.write(fd, b"ok")
    finally:
        os.close(fd)
        os.unlink(name)


def setup_check(results_dir: Path, ai: dict | None, system: str | None = None) -> dict:
    """Everything the program needs, each with a plain state and how to fix it on this operating system."""
    system = system or os_name()
    checks = []

    def add(id_, name, ok, message, required=True, fix=None, command=None, url=None):
        level = "ok" if ok else "missing" if required else "optional"
        if fix and not ok:
            command, url = FIXES[fix][system], FIXES[fix]["url"]
        checks.append({"id": id_, "name": name, "ok": bool(ok), "required": required, "level": level,
                       "message": message, "command": None if ok else command, "url": None if ok else url})

    in_venv = Path(sys.prefix).resolve() == (REPO / ".venv").resolve()
    missing = []
    for mod in ("numpy", "scipy", "cv2", "PIL", "matplotlib", "psutil"):
        try:
            __import__(mod)
        except Exception:  # a broken install raises more than ImportError
            missing.append(mod)
    if missing:
        add("python", "Python parts", False, f"Some Python parts are missing ({', '.join(missing)}). Ask the person "
            "who installs software to run the command below in the program folder.", command="uv sync",
            url=FIXES["uv"]["url"])
    else:
        add("python", "Python parts", True, "Installed." + ("" if in_venv else " (Not running from the program's "
            "own .venv.)"))
    uv = pr.find_exe("uv")
    add("uv", "uv (installs the Python parts)", bool(uv), "Found." if uv else
        "Not found. Only needed to install or update the Python parts.", required=False, fix="uv")
    julia = pr.find_exe("julia")
    jv = _version_of(julia, contains="julia version") if julia else None
    add("julia", "Julia (does the calculations)", bool(jv), jv or "Not found. The person who installs software "
        "can install it with the command below, then restart this program.", fix="julia")
    manifest = (REPO / "Manifest.toml").is_file()
    add("julia_packages", "Julia packages", bool(jv) and manifest, "Installed." if jv and manifest else
        "Not set up yet. Run the command below once in the program folder (it takes a while).",
        command='julia --project=. -e "using Pkg; Pkg.instantiate()"')
    for tool in ("ffmpeg", "ffprobe"):
        exe = pr.find_exe(tool)
        v = _version_of(exe, ("-version",)) if exe else None
        add(tool, f"{tool} (reads video and sound)", bool(v), (v or "Not found. Install ffmpeg with the command below.")
            [:90], fix="ffmpeg")
    try:
        import calibrate_rig  # noqa: F401
        add("driver", "Calibration engine", True, "Loaded.")
        problem = calibrate_rig.fit_preregistration_problem(calibrate_rig.DEFAULT_FIT_PREREG)    # T28/I04
        add("fit_protocol", "Fit protocol file", problem is None, problem or "Found.")
    except Exception as e:
        add("driver", "Calibration engine", False, f"The calibration engine did not load ({type(e).__name__}: {e}). "
            "Send this text to the maintainer.")
    try:
        results_dir.mkdir(parents=True, exist_ok=True)
        write_probe(results_dir)
        free = shutil.disk_usage(results_dir).free / 1e9
        add("results", "Folder for results", free >= 20, f"{results_dir} ({free:.0f} GB free)." + (
            "" if free >= 20 else " This is little space: calibrations need many GB. Choose another folder below."),
            required=False)
    except OSError as e:
        add("results", "Folder for results", False, f"{results_dir} cannot be written ({e}). Choose another folder below.")
    for h in (ai or {}).get("harnesses", []):
        if h["id"] != "command":
            add(f"ai_{h['id']}", f"{h['label']} (optional AI pre-marking)", h["ready"], h["message"], required=False,
                url="https://developers.openai.com/codex/cli" if h["id"] == "codex" else
                "https://code.claude.com/docs/en/setup")
    if system != "linux":
        checks.append({"id": "os", "name": "Operating system", "ok": False, "required": False, "level": "optional",
                       "message": "This program has only been tested on Linux so far. If a step fails here, send the "
                                  "details to the maintainer.", "command": None, "url": None})
    return {"os": system, "checks": checks, "ok": all(c["ok"] for c in checks if c["required"]),
            "repo": str(REPO), "results_dir": str(results_dir)}


# ====================================================================== the application

class App:
    def __init__(self, home=None, demo=False, driver=None):
        self.home = Path(home) if home else pr.app_home()
        self.demo = bool(demo)
        self.token = secrets.token_urlsafe(24)
        # T28/I17: campaign files (reports, galleries) are served by a second loopback server, on another port =
        # another browser origin, with their own token; the app token never appears in a file URL
        self.file_token = secrets.token_urlsafe(24)
        self.files_base = ""
        self.main_port = DEFAULT_PORT
        # network: 127.0.0.1 by default; --host 0.0.0.0 (or a LAN address) lets another computer review. Requests are
        # checked against allowed_names; URLs handed to a page use the host name that page used (per request thread)
        self.bind_host = "127.0.0.1"
        self.allowed_names = {"127.0.0.1", "localhost"}
        self.files_port = None
        self._req = threading.local()
        self.lock = threading.RLock()
        self.reviews = {}          # session_dir -> (server, handler class)
        self.found_cache = {}      # work_dir -> last "what was found"
        self.last_request = time.monotonic()
        self._ai_cache = (0.0, None)
        self._driver = driver
        self.home.mkdir(parents=True, exist_ok=True)

    # ------------------------------------------------------------ basics
    @property
    def cr(self):
        if self._driver is None:
            try:
                import calibrate_rig
            except Exception as e:
                raise AppError("The calibration engine could not be loaded. Open 'Setup check' to see what is "
                               "missing.", f"{type(e).__name__}: {e}\n{traceback.format_exc()}", 500)
            self._driver = calibrate_rig
        return self._driver

    def config(self) -> dict:
        cfg = {"reviewer": "", "results_dir": None, "prelabel": "off", "recent": [], "parked": []}
        cfg.update(read_json(self.home / "config.json", {}))
        return cfg

    def save_config(self, **changes) -> dict:
        with self.lock:
            cfg = self.config()
            cfg.update(changes)
            write_json(self.home / "config.json", cfg)
            return cfg

    def results_dir(self) -> Path:
        if self.demo:
            return self.home / "demo_calibrations"
        chosen = self.config().get("results_dir")
        return Path(chosen).expanduser() if chosen else self.cr.default_work_root()

    def log_error(self, operation, error, **context):
        record = {"timestamp": now(), "worker": "calibration-assistant", "pid": os.getpid(), "operation": operation,
                  "exception_type": type(error).__name__, "exception": str(error),
                  "traceback": traceback.format_exc(), "context": context}
        target = Path(os.environ.get("CALIBRATION_ASSISTANT_ERROR_LOG") or REPO / "docs" / "error.log")
        try:
            target.parent.mkdir(parents=True, exist_ok=True)
            with open(target, "a", encoding="utf-8") as f:
                f.write(json.dumps(record, default=str) + "\n")
        except OSError as e:
            print(f"could not write the error log: {e}; {record}", file=sys.stderr)

    # ------------------------------------------------------------ campaigns
    def known_work_dirs(self) -> list[Path]:
        cfg = self.config()
        dirs = [Path(p) for p in cfg.get("recent", [])]
        try:
            root = self.results_dir()
            dirs += [p for p in root.iterdir() if (p / "state.json").is_file()]
        except OSError:
            pass
        out, seen = [], set()
        for d in dirs:
            key = str(d.resolve())
            if key not in seen and (d / "state.json").is_file():
                seen.add(key)
                out.append(d.resolve())
        return out

    def work_dir(self, cid: str) -> Path:
        for d in self.known_work_dirs():
            if campaign_id(d) == cid:
                return d
        raise AppError("This calibration was not found. Is the drive with the results connected?", status=404)

    def remember(self, wd: Path):
        with self.lock:
            cfg = self.config()
            recent = [str(wd)] + [p for p in cfg["recent"] if p != str(wd)]
            self.save_config(recent=recent[:30], parked=[p for p in cfg["parked"] if p != str(wd)])

    def run_state(self, wd: Path) -> dict:
        """{busy, run} from the latest background run and the campaign lock."""
        run = self.cr.latest_run(wd)
        st = run.poll() if run else None
        running = bool(st) and st.get("state") in ("starting", "running")
        info = None
        if st:
            elapsed = None
            try:
                end = _dt.datetime.fromisoformat(st["finished"]) if st.get("finished") else _dt.datetime.now(_dt.timezone.utc)
                elapsed = max(0, int((end - _dt.datetime.fromisoformat(st["started"])).total_seconds()))
            except (KeyError, TypeError, ValueError):
                pass
            info = {k: st.get(k) for k in ("run_id", "action", "state", "progress", "message", "detail", "started", "finished")}
            info["elapsed_s"] = elapsed
            if info.get("progress"):
                info["progress"] = {**info["progress"], "message": plain_message(info["progress"].get("message"))}
        return {"busy": running or self.cr.campaign_busy(wd), "run": info}

    def _view(self, wd: Path, busy: bool):
        """A Campaign object built from state.json for reading only (opening would rewrite the file)."""
        state = read_json(wd / "state.json")
        if not state:
            raise AppError("The saved state of this calibration cannot be read.", str(wd / "state.json"), 500)
        c = self.cr.Campaign(wd, state)
        c.is_busy = lambda: busy
        return c

    def status_word(self, wd: Path, state: dict, busy: bool) -> dict:
        stages = {k: v.get("status") for k, v in state.get("stages", {}).items()}
        demo = " (demo)" if state.get("options", {}).get("simulate") else ""

        def word(code, text):
            return {"code": code, "word": text + demo}

        if busy:
            return word("busy", "Working now")
        if "failed" in stages.values():
            return word("failed", "Stopped with a problem")
        if stages.get("S5_review") == "needs_person":
            return word("review", "Waiting for your review")
        if "needs_person" in stages.values():
            return word("answer", "Waiting for your answer")
        if stages and all(v in ("done", "skipped") for v in stages.values()):
            installs = ((state["stages"].get("S7_install") or {}).get("outputs") or {}).get("installs") or {}
            if not installs:
                return word("done", "Finished: nothing was installed")
            prov = any(i.get("status") == "provisional" for i in installs.values())
            return word("done", "Finished: profiles installed" + (" (provisional)" if prov else ""))
        pc = state.get("precheck") or {}
        if str(wd) in self.config().get("parked", []):
            return word("more", "Needs more recordings")
        if pc.get("status") == "failed":
            return word("failed", "The data check stopped")
        if pc.get("status") == "done" and stages.get("S2_intrinsics") == "pending":
            verdict = read_json(pc.get("verdict_path") or "", {})
            if verdict.get("overall") == "insufficient":
                return word("more", "Needs more recordings")
            return word("checked", "Data checked: ready to calibrate")
        return word("new", "Not finished yet")

    def home_data(self) -> dict:
        cfg = self.config()
        campaigns = []
        for wd in self.known_work_dirs():
            state = read_json(wd / "state.json")
            if not state or state.get("schema") != self.cr.STATE_SCHEMA:
                continue
            try:
                busy = self.cr.campaign_busy(wd)
                campaigns.append({"id": campaign_id(wd), "name": state.get("campaign") or wd.name, "work_dir": str(wd),
                                  "folders": folder_label(state.get("paths")), "updated": state.get("updated"),
                                  **self.status_word(wd, state, busy)})
            except OSError:
                continue
        campaigns.sort(key=lambda c: c.get("updated") or "", reverse=True)
        return {"campaigns": campaigns, "demo": self.demo, "reviewer": cfg["reviewer"],
                "results_dir": str(self.results_dir()), "os": os_name()}

    @staticmethod
    def _names(rigs, rid, sid):
        rig = rigs.get(rid) or {}
        camera = (rig.get("camera") or {}).get("name") or rid or "Unknown camera"
        setting = next((s.get("label") or s.get("id") for s in (rig.get("camera") or {}).get("settings", [])
                        if s.get("id") == sid), sid or "setting not chosen")
        return camera, setting

    def found(self, c) -> dict | None:
        """What discovery found, in the user's terms."""
        inv = c.inventory()
        if inv is None or c.stage("S0_discover")["status"] not in ("done", "needs_person", "failed"):
            return None
        out = {"counts": inv.get("counts", {}), "clickers": [], "boards": [],
               "skipped": [{"name": Path(s["path"]).name, "reason": s.get("reason")} for s in inv.get("skipped", [])],
               "videos": []}
        if c.stage("S0_discover")["status"] == "failed":
            return out
        plan = c.resolve()
        rigs = plan["rigs"]
        for cl in plan["clickers"]:
            camera, setting = self._names(rigs, cl["rig_id"], cl["setting_id"])
            out["clickers"].append({"session_id": cl["session_id"], "folder": "/".join(Path(cl["folder"]).parts[-2:]),
                                    "camera": camera, "setting": setting,
                                    "videos": [{"name": Path(p).name, "path": p} for p in cl["videos"]],
                                    "sounds": [Path(p).name for p in cl["audio"]]})
        for g in plan["boards"]:
            camera, setting = self._names(rigs, g["rig_id"], g["setting_id"])
            out["boards"].append({"camera": camera, "setting": setting, "videos": len(g["videos"])})
        for rec in inv.recordings:
            if rec["kind"] == "video":
                a = plan["videos"].get(rec["id"], {})
                camera, setting = self._names(rigs, a.get("rig_id"), a.get("setting_id"))
                out["videos"].append({"recording_id": rec["id"], "name": rec["names"][0], "camera": camera,
                                      "setting": setting, "camera_key": rec.get("camera_key"), "rig_id": a.get("rig_id")})
        return out

    def precheck_data(self, c, cid) -> dict | None:
        pc = c.state.get("precheck") or {}
        if not pc:
            return None
        out = {"status": pc.get("status"), "message": pc.get("message"), "started": pc.get("started"),
               "finished": pc.get("finished"), "cards": [], "overall": None, "report_url": None}
        report = Path(pc.get("report_path") or "")
        if pc.get("status") == "done":
            verdict = read_json(pc.get("verdict_path") or "", {})
            rigs = c.rigs()
            order = ("sufficient", "marginal", "insufficient")
            for key, e in (verdict.get("settings") or {}).items():
                rid, _, sid = key.partition("/")
                camera, setting = self._names(rigs, rid, sid)
                v = e.get("verdict") or "marginal"
                tone, words = VERDICT_TEXT.get(v, VERDICT_TEXT["marginal"])
                out["cards"].append({"key": key, "title": f"{e.get('camera_name') or camera}, {e.get('setting_label') or setting}",
                                     "verdict": v, "tone": tone, "words": words,
                                     "instructions": e.get("instructions") or [], "missing": e.get("missing") or [],
                                     "notes": e.get("notes") or []})
            values = [card["verdict"] for card in out["cards"] if card["verdict"] in order]
            out["overall"] = verdict.get("overall") or (max(values, key=order.index) if values else "insufficient")
            if report.is_file() and _is_inside(report, c.work_dir):
                out["report_url"] = self.file_url(cid, c.work_dir, report)
        return out

    # ------------------------------------------------------------ network access
    @property
    def remote(self) -> bool:
        """Reachable from other computers (--host other than the loopback address)."""
        return self.bind_host not in LOOPBACK_NAMES

    def host_ok(self, header, port) -> bool:
        """The request's Host header names this machine (allowed_names) and the server's port; remembers the name
        for the URLs handed back to that page (another computer uses the LAN address, not 127.0.0.1)."""
        name, sep, p = str(header or "").rpartition(":")
        if self.any_host:
            # --host without --allow-host: any name that reaches this computer (a LAN address, a router's DNS name, a
            # forwarded port of another number). The ?key= address and the app token remain the protection.
            if not sep or not p.isdigit():
                name = str(header or "")
            ok = re.fullmatch(r"[A-Za-z0-9.\-]{1,253}|\[[0-9A-Fa-f:.]{2,45}\]", name) is not None
            self._req.host = name.lower() if ok else None
            return ok
        ok = bool(sep) and p == str(port) and name.lower() in self.allowed_names
        self._req.host = name.lower() if ok else None
        return ok

    def url_host(self) -> str:
        return getattr(self._req, "host", None) or local_host(self.bind_host)

    def files_url_base(self) -> str:
        if self.files_port and getattr(self._req, "host", None):
            return f"http://{self._req.host}:{self.files_port}"
        return self.files_base

    def file_url(self, cid, wd: Path, path: Path) -> str:
        rel = Path(path).resolve().relative_to(wd.resolve()).as_posix()
        return f"{self.files_url_base()}/files/{self.file_token}/{cid}/{urllib.parse.quote(rel)}"

    def reviews_data(self, c) -> list[dict]:
        out = []
        # T30c: the measured pace (with AI suggestions / by hand), as on the review-scope card
        sec = getattr(self.cr, "REVIEW_SECONDS_2", {}).get("manual" if c.options.get("prelabel") == "off" else "ai",
                                                            SECONDS_PER_FRAME)
        for t in c.review_targets():
            n = t.get("n_frames")
            out.append({"session_dir": t["session_dir"], "label": t["label"], "n_frames": n, "done": t["ingested"],
                        "minutes": max(1, math.ceil(n * sec / 60)) if n else None,
                        "ai": read_json(Path(t["session_dir"]) / "calibrate_rig_prelabel.json", {}).get("message")})
        return out

    def results_data(self, c, cid) -> dict:
        wd = c.work_dir
        report = wd / "report" / "index.html"
        stages = c.state["stages"]
        fits = (stages["S6_fit"].get("outputs") or {}).get("fits") or {}
        installs = (stages["S7_install"].get("outputs") or {}).get("installs") or {}
        rigs = c.rigs()
        rows = []
        for key, f in fits.items():
            camera, setting = self._names(rigs, f.get("rig_id"), f.get("setting_id"))
            acc = read_json(f.get("acceptance_json") or "", {})
            inst = read_json((installs.get(key) or {}).get("install_json") or "", {})
            status = inst.get("status") or acc.get("status")
            reasons = [r if isinstance(r, str) else (r.get("reason") or r.get("message") or str(r))
                       for r in acc.get("reasons") or []]
            rows.append({"title": f"{camera}, {setting}", "status": status, "reasons": reasons,
                         "installed": bool(inst) and not inst.get("dry_run"),
                         "file": inst.get("file") or inst.get("profile_path")})
        ready = report.is_file() and stages["S9_report"].get("status") == "done"
        checks = []
        for rid, run in ((stages["S8_smoke"].get("outputs") or {}).get("runs") or {}).items():
            page = Path(run.get("spotcheck") or "") / "index.html"
            if run.get("spotcheck") and page.is_file():
                import calibrate_rig_spotcheck as sc
                camera = (rigs.get(rid) or {}).get("label") or rid
                checks.append({"title": camera, "folder": run.get("folder"), "url": self.file_url(cid, wd, page),
                               "text": sc.hit_rate(page.parent)["text"]})
        return {"spotchecks": checks, "report_url": self.file_url(cid, wd, report) if report.is_file() else None, "final": ready,
                "report_dir": str(report.parent) if report.is_file() else None, "profiles": rows}

    @staticmethod
    def next_action(state, status, precheck, busy) -> str:
        """The one thing to do now, in a sentence."""
        stages = {k: v.get("status") for k, v in state["stages"].items()}
        if busy:
            return ("The computer is working. You can leave this page or close it: the work goes on. "
                    "Come back later.")
        if stages.get("S0_discover") == "pending":
            return "Press 'Look at the recordings' to see what is in your folders."
        if stages.get("S0_discover") in ("needs_person", "failed"):
            return "Answer the questions in the checklist on the right (start at the top)."
        if status["code"] == "review":
            return "Your turn: open 'Review' and confirm where the clicker is."
        if status["code"] == "failed":
            return "A step stopped. Read the checklist on the right, then press the same button to try again."
        if status["code"] == "done":
            return "Finished. Open 'Results' to read the report and what to record next."
        if status["code"] == "answer":
            return "Answer the questions in the checklist on the right, then press Continue."
        if not precheck or precheck["status"] != "done":
            return "Press 'Check my data'. Nothing is calibrated or installed by this check."
        if precheck["overall"] == "insufficient" and stages.get("S2_intrinsics") == "pending":
            return ("Some data is missing. Record more (see the cards) and add the new folder, or tick "
                    "'Continue anyway' to calibrate with what you have.")
        if stages.get("S2_intrinsics") == "pending":
            return "The data looks usable. Press 'Continue to full calibration'."
        return "Press Continue to go on from where it stopped."

    def campaign_data(self, cid: str) -> dict:
        with self.lock:
            wd = self.work_dir(cid)
            rs = self.run_state(wd)
            busy = rs["busy"]
            c = self._view(wd, busy)
            status = c.status()
            word = self.status_word(wd, c.state, busy)
            if busy:
                checklist = read_json(wd / "checklist.json", {}).get("items", [])
                found = self.found_cache.get(str(wd))
            else:
                checklist = c.checklist()
                try:
                    found = self.found(c)
                except (OSError, ValueError, KeyError) as e:
                    self.log_error("found", e, work_dir=str(wd))
                    found = None
                self.found_cache[str(wd)] = found
            precheck = self.precheck_data(c, cid)
            stages = [{**s, "hint": STAGE_HINTS.get(s["id"], "")} for s in status["stages"]]
            return {"id": cid, "name": status["campaign"], "work_dir": str(wd), "paths": status["paths"],
                    "demo": bool(c.options.get("simulate")), "busy": busy, "run": rs["run"], "status": word,
                    "stages": stages, "checklist": checklist, "found": found, "precheck": precheck,
                    "reviews": self.reviews_data(c), "results": self.results_data(c, cid),
                    "prelabel": c.options.get("prelabel"), "rigs": c.rigs(),
                    "next": self.next_action(c.state, word, precheck, busy)}

    def run_data(self, cid: str) -> dict:
        wd = self.work_dir(cid)
        return self.run_state(wd)

    # ------------------------------------------------------------ actions
    def _busy_check(self, wd):
        if self.cr.campaign_busy(wd):
            raise AppError("The computer is still working on this calibration. Wait for it to finish, or press "
                           "'Stop' first.", status=409)

    def _open(self, wd):
        self._busy_check(wd)
        return self.cr.open_campaign(wd)

    def test_recording(self, cid, folder, force=False) -> dict:
        """Optional S8: spot check of the installed profile(s) on a dolphin recording folder, then rerun the report."""
        p = Path(str(folder or "")).expanduser()
        if not p.is_dir():
            raise AppError("Choose a folder that holds one dolphin recording (its video and sound files).")
        wd = self.work_dir(cid)
        self._open(wd).set_options(smoke=str(p.resolve()), smoke_mode="spotcheck", smoke_force=bool(force))
        return self._launch(wd, "advance")

    def spotcheck_answer(self, cid, folder, pick, answer) -> dict:
        """One tick of the spot check gallery ("on a dolphin?"), saved to its answers.json."""
        import calibrate_rig_spotcheck as sc
        wd = self.work_dir(cid).resolve()
        target = (wd / str(folder or "")).resolve()
        if not _is_inside(target, wd) or not (target / "spotcheck.json").is_file():
            raise AppError("This spot check was not found. Reload the page.", status=404)
        sc.save_answer(target, str(pick), answer)
        return {"ok": True, "text": sc.hit_rate(target)["text"]}

    def _launch(self, wd, action, until=None, force=False):
        run = self.cr.launch(wd, action=action, until=until, force=force)
        return {"run_id": run.run_id}

    def _paths(self, paths) -> list[str]:
        paths = [str(Path(p).expanduser()) for p in paths or [] if str(p).strip()]
        if not paths:
            raise AppError("Tick at least one folder with your recordings.")
        for p in paths:
            if not Path(p).exists():
                raise AppError(f"The folder {p} is not there. Is the drive connected?")
        return paths

    def new_campaign(self, paths) -> dict:
        paths = self._paths(paths)
        with self.lock:
            # T28/I13: an existing campaign is reopened only when it has exactly these folders (M01: plain message
            # when the results folder cannot be used)
            try:
                wd, existed = self.cr.find_campaign_dir(self.results_dir(), paths)
            except ValueError as e:
                raise AppError(str(e))
            try:
                if existed:
                    self._busy_check(wd)
                    c = self.cr.open_campaign(wd, paths=paths)
                else:
                    options = {"prelabel": self.config()["prelabel"]}
                    if self.demo:
                        options["simulate"] = True
                    c = self.cr.open_campaign(wd, paths=paths, options=options)
            except OSError as e:
                raise AppError(f"This program cannot save files in the results folder {self.results_dir()}. Is the "
                               "drive connected, and may you write to it? Choose another results folder in Setup.",
                               f"{type(e).__name__}: {e}")
            self.remember(c.work_dir)
            self._launch(c.work_dir, "advance", until="S0_discover")
        return {"id": campaign_id(c.work_dir), "existed": existed}

    def add_folders(self, cid, paths) -> dict:
        paths = self._paths(paths)
        with self.lock:
            wd = self.work_dir(cid)
            self._busy_check(wd)
            old = read_json(wd / "state.json")["paths"]
            self.cr.open_campaign(wd, paths=old + [p for p in paths if str(Path(p).resolve()) not in old])
            self.remember(wd)
            return self._launch(wd, "advance", until="S0_discover")

    def look(self, cid) -> dict:
        with self.lock:
            return self._launch(self.work_dir(cid), "advance", until="S0_discover")

    def check_data(self, cid, force=False) -> dict:
        with self.lock:
            wd = self.work_dir(cid)
            self.remember(wd)
            return self._launch(wd, "precheck", force=bool(force))

    def advance(self, cid) -> dict:
        with self.lock:
            wd = self.work_dir(cid)
            self.remember(wd)
            return self._launch(wd, "advance")

    def stop(self, cid) -> dict:
        wd = self.work_dir(cid)
        run = self.cr.latest_run(wd)
        if run is None or run.poll().get("state") not in ("starting", "running"):
            raise AppError("Nothing started from this app is running for this calibration.")
        run.cancel()
        return {"ok": True}

    def park(self, cid) -> dict:
        with self.lock:
            wd = self.work_dir(cid)
            cfg = self.config()
            self.save_config(parked=sorted(set(cfg["parked"]) | {str(wd)}))
        return {"ok": True, "message": "Saved. When you have recorded more, open this calibration again, press "
                                      "'Add folders', then 'Check my data'."}

    def _after_answer(self, c):
        """Re-read the recordings when discovery was waiting for the answer."""
        if c.stage("S0_discover")["status"] in ("needs_person", "failed", "done"):
            c.state["stages"]["S0_discover"].update(status="pending", input_hash=None)
            c.save()
            self._launch(c.work_dir, "advance", until="S0_discover")

    # ------------------------------------------------------------ rigs
    def saved_rigs(self) -> dict:
        out = {}
        for p in sorted((self.home / "rigs").glob("*.json")):
            rig = read_json(p)
            if rig and rig.get("rig_id"):
                out[rig["rig_id"]] = rig
        return out

    def presets(self) -> dict:
        out = {rid: {"rig": rig, "source": "preset"} for rid, rig in self.cr.list_rig_presets().items()}
        out.update({rid: {"rig": rig, "source": "yours"} for rid, rig in self.saved_rigs().items()})
        return {"presets": [{"rig_id": rid, "label": e["rig"].get("label") or (e["rig"].get("camera") or {}).get("name")
                             or rid, **e} for rid, e in sorted(out.items())]}

    def check_rig(self, rig, cid=None, camera_key=None) -> dict:
        """{problems: [must be fixed before saving], warnings: [worth reading, saving is allowed]}."""
        try:
            problems = self.cr.check_rig(rig)
        except (TypeError, AttributeError, KeyError, ValueError) as e:
            problems = [f"Some fields are filled in wrongly ({e})."]
        sync = rig.get("sync") or {}
        if sync.get("method") == "offset" and not isinstance(sync.get("offset_s"), (int, float)):
            problems.append("Type the time offset between the sound recorder and the camera (in seconds).")
        declared, date = remount_of(rig)
        if declared:
            try:
                if _dt.date.fromisoformat(str(date)) > _dt.date.today():
                    problems.append("The date of the move or re-mounting is in the future. Check it.")
            except ValueError:
                problems.append("Type the date when the camera or hydrophones were moved or re-mounted.")
        warnings = self.remount_warnings(cid, rig, camera_key) if cid and declared and not problems else []
        return {"problems": problems, "warnings": warnings}

    def remount_warnings(self, cid, rig, camera_key=None) -> list[str]:
        """What a declared re-mounting means for this calibration."""
        date = str(remount_of(rig)[1])
        out = []
        with self.lock:
            wd = self.work_dir(cid)
            c = self._view(wd, True)
            inv = c.inventory()
            videos = (self.found_cache.get(str(wd)) or {}).get("videos", [])
            mine = {v["recording_id"] for v in videos if (camera_key and v.get("camera_key") == camera_key)
                    or v.get("rig_id") == rig.get("rig_id")}
            old = set()
            for session in [] if inv is None else inv.sessions:
                for vid in session["videos"] if session["kind"] == "clicker" else []:
                    start = (inv.recording(vid) or {}).get("start")
                    if vid in mine and start and start[:10] < date:
                        old.add(f"{'/'.join(Path(session['folder']).parts[-2:])} ({start[:10]})")
            if old:
                out.append("These clicker recordings were made before that date, so they show the old mounting: "
                           f"{', '.join(sorted(old))}. Check the date, or record the clicker again after re-mounting.")
            changed = rig.get("rig_id") not in c.state["rigs"] or remount_of(c.rigs()[rig["rig_id"]]) != remount_of(rig)
            if changed and (c.state["stages"]["S7_install"].get("outputs") or {}).get("installs"):
                out.append("A calibration from these recordings is already installed, and a new result cannot yet be "
                           "installed over it: the install step will stop. You can save this, then ask the maintainer "
                           "to retire the old entry.")
        return out

    def save_rig(self, cid, rig, camera_key=None, preset_id=None) -> dict:
        with self.lock:
            if preset_id:
                entry = {p["rig_id"]: p for p in self.presets()["presets"]}.get(preset_id)
                if not entry:
                    raise AppError("That rig is not known any more.")
                rig = entry["rig"]
            problems = self.check_rig(rig or {})["problems"]
            if problems:
                return {"ok": False, "problems": problems}
            c = self._open(self.work_dir(cid))
            current = c.rigs()[rig["rig_id"]] if rig.get("rig_id") in c.state["rigs"] else None
            # set_mount keeps the stored rig as it is, so harmless differences of the form never redo the work
            mount_only = (current is not None and not preset_id
                          and rig_without_mount(current) == rig_without_mount(rig))
            if mount_only:
                mount = rig.get("mount") or {}
                res = c.set_mount(rig["rig_id"], mount.get("mounted_on"), bool(mount.get("remount_declared")))
            else:
                res = c.set_rig(rig, source="preset" if preset_id else "user")
            if res["problems"]:
                return {"ok": False, "problems": res["problems"]}
            if camera_key:
                c.assign_camera(camera_key, res["rig_id"])
            if not preset_id:
                # a re-mounting is a fact of this calibration, not of the rig saved for later ones
                reusable = {**rig, "mount": {**(rig.get("mount") or {}), "remount_declared": False}}
                write_json(self.home / "rigs" / f"{res['rig_id']}.json", reusable)
            if not mount_only:
                self._after_answer(c)
            return {"ok": True, "problems": [], "rig_id": res["rig_id"]}

    def new_rig_template(self, cid, camera_key=None) -> dict:
        """The rig wizard's prefilled start, from every video of the camera: one setting per recording mode,
        camera-sound sync if any of its videos has sound, and the channel count of its clicker recordings."""
        with self.lock:
            c = self._view(self.work_dir(cid), True)
            inv = c.inventory()
            videos = [] if inv is None else [r for r in inv.recordings if r["kind"] == "video"
                                             and camera_key in (None, "", r.get("camera_key"))]
            if not videos:
                return {"template": self.cr.new_rig_template(None), "camera_key": camera_key}
            camera_key = camera_key or videos[0].get("camera_key")
            videos.sort(key=lambda r: not r.get("has_audio"))
            template = self.cr.new_rig_template(videos[0].get("identity"))
            settings, seen = [], []
            for rec in videos:
                s = self.cr.new_rig_template(rec.get("identity"))["camera"]["settings"][0]
                if s["match"] not in seen:
                    seen.append(s["match"])
                    ids = {x["id"] for x in settings}
                    n = 2
                    base = s["id"]
                    while s["id"] in ids:
                        s["id"] = f"{base}_{n}"
                        n += 1
                    settings.append(s)
            template["camera"]["settings"] = settings
            template["sync"] = {"method": "camera_audio" if any(r.get("has_audio") for r in videos) else "marked_event"}
            ids = {r["id"] for r in videos}
            for session in inv.sessions:
                if session["kind"] == "clicker" and ids & set(session["videos"]) and session.get("audio"):
                    template["array"]["recorder"]["n_channels"] = inv.recording(session["audio"][0]).get("channels")
                    break
            return {"template": template, "camera_key": camera_key}

    def set_setting(self, cid, recording_id, setting_id) -> dict:
        with self.lock:
            c = self._open(self.work_dir(cid))
            if not setting_id:
                raise AppError("Pick a setting first.")
            c.set_setting(recording_id, setting_id)
            self._after_answer(c)
        return {"ok": True}

    def set_sync(self, cid, session_id, method, offset_s=None, events=None) -> dict:
        def number(v, what):
            try:
                x = float(str(v).replace(",", "."))
            except (TypeError, ValueError):
                raise AppError(f"Type {what} as a number of seconds, for example 12.5.")
            if not math.isfinite(x):
                raise AppError(f"Type {what} as a number of seconds, for example 12.5.")
            return x

        with self.lock:
            c = self._open(self.work_dir(cid))
            if method == "offset":
                c.set_sync(session_id, "offset", offset_s=number(offset_s, "the offset"))
            elif method == "marked_event":
                if not events:
                    raise AppError("Mark at least one clap or flash.")
                clean = []
                for e in events:
                    ev = {"t_video_s": number(e.get("t_video_s"), "the time in the video"),
                          "t_rec_s": number(e.get("t_rec_s"), "the time in the sound file")}
                    if e.get("video_file"):
                        ev["video_file"] = e["video_file"]
                    clean.append(ev)
                c.set_sync(session_id, "marked_event", events=clean)
            else:
                c.set_sync(session_id, method)
            self._after_answer(c)
        return {"ok": True}

    def exclude(self, cid, session_id, excluded=True) -> dict:
        with self.lock:
            c = self._open(self.work_dir(cid))
            c.exclude_session(session_id, bool(excluded))
            self._after_answer(c)
        return {"ok": True}

    # ------------------------------------------------------------ review scope (T30c)
    def review_scope_data(self, cid) -> dict:
        """Before the review: per session the pictures with each choice and the time with and without AI pre-marks."""
        return self.cr.open_campaign(self.work_dir(cid)).review_scope_overview()

    def set_review_scope(self, cid, default=None, sessions=None) -> dict:
        with self.lock:
            c = self._open(self.work_dir(cid))
            return c.set_review_scope(default=default or None, sessions={k: (v or None) for k, v in (sessions or {}).items()})

    # ------------------------------------------------------------ review
    def _target(self, c, session_dir) -> dict:
        wanted = str(Path(session_dir).resolve())
        for t in c.review_targets():
            if str(Path(t["session_dir"]).resolve()) == wanted:
                return t
        raise AppError("This folder is not one of the sessions to review in this calibration.")

    def open_review(self, cid, session_dir, reviewer) -> dict:
        reviewer = str(reviewer or "").strip()
        if not reviewer:
            raise AppError("Type your name first, so the review can be credited to you.")
        with self.lock:
            wd = self.work_dir(cid)
            c = self._view(wd, self.cr.campaign_busy(wd))
            d = Path(self._target(c, session_dir)["session_dir"]).resolve()
            self.save_config(reviewer=reviewer)
            frames = self.cr.read_csv_rows(d / "frames.csv")
            if not frames or "image_path" not in frames[0]:
                if c.options.get("simulate"):
                    return {"demo": True, "url": None,
                            "message": "Demo mode has no pictures. Press 'Finish review' to go on."}
                raise AppError("This session has no pictures to review. Run the preparation again.")
            serve = self._review_server_2 if self.one_port else self._review_server
            return {"url": serve(d, reviewer), "demo": False}

    def _review_server(self, d: Path, reviewer: str) -> str:
        import clicker_session_v2 as cs
        key = str(d)
        if key in self.reviews:
            server, handler = self.reviews[key]
            handler.reviewer = reviewer
            return f"http://{self.url_host()}:{server.server_address[1]}/"
        (d / "review_work").mkdir(exist_ok=True)
        state = cs._load_state(d)
        if state.get("frames_sha256") != cs.sha(d / "frames.csv"):
            raise AppError("The pictures of this session changed after an earlier review was saved. Send this to "
                           "the maintainer: the old marks are kept and must not be mixed with the new pictures.",
                           str(d / "review_work" / "review_state.json"))
        if not (d / "review_work" / "review_state.json").is_file():
            cs.atomic_json(d / "review_work" / "review_state.json", state)

        app = self

        class Guarded(cs.ReviewHandler):
            session = d
            lock = threading.Lock()

            def _allowed(self, post=False):
                port = self.server.server_address[1]
                ok = app.host_ok(self.headers.get("Host"), port)
                if post:
                    origin = self.headers.get("Origin")
                    ok = ok and (self.headers.get("Content-Type") or "").startswith("application/json") and \
                        (origin is None or app.host_ok(origin.split("//")[-1], port))
                if not ok:
                    self._send(403, b"not allowed", "text/plain")
                return ok

            def do_GET(self):
                if self._allowed():
                    super().do_GET()

            def do_POST(self):
                if self._allowed(post=True):
                    super().do_POST()

        Guarded.reviewer = reviewer
        server = ThreadingHTTPServer((self.bind_host, 0), Guarded)
        server.daemon_threads = True
        threading.Thread(target=server.serve_forever, daemon=True).start()
        self.reviews[key] = (server, Guarded)
        return f"http://{self.url_host()}:{server.server_address[1]}/"

    # T30d: one port. The review server listens on 127.0.0.1 only (never --host); the page reaches it through the
    # main port at /review/<review key>/ (OnePortHandler). The review key is random and handed out only through the
    # API (app token), so it is the review page's pass.
    one_port = False
    any_host = False           # make_server_2: remote without --allow-host accepts any host name
    files_port_2 = None        # the files server's internal port (make_server_2)

    def _review_server_2(self, d: Path, reviewer: str) -> str:
        """Like _review_server, but the server binds 127.0.0.1 and the URL is a path on the main port."""
        import clicker_session_v2 as cs
        keys = self.__dict__.setdefault("review_keys", {})          # review key -> session key (str(d))
        key = str(d)
        if key in self.reviews:
            server, handler = self.reviews[key]
            handler.reviewer = reviewer
            for rk, sk in keys.items():
                if sk == key:
                    return f"/review/{rk}/"
        else:
            (d / "review_work").mkdir(exist_ok=True)
            state = cs._load_state(d)
            if state.get("frames_sha256") != cs.sha(d / "frames.csv"):
                raise AppError("The pictures of this session changed after an earlier review was saved. Send this to "
                               "the maintainer: the old marks are kept and must not be mixed with the new pictures.",
                               str(d / "review_work" / "review_state.json"))
            if not (d / "review_work" / "review_state.json").is_file():
                cs.atomic_json(d / "review_work" / "review_state.json", state)

            class Guarded(cs.ReviewHandler):
                session = d
                lock = threading.Lock()

                def _allowed(self, post=False):
                    # only the main port's proxy talks to this server: it rewrites Host and Origin to this address
                    port = self.server.server_address[1]
                    hosts = {f"127.0.0.1:{port}", f"localhost:{port}"}
                    ok = self.headers.get("Host") in hosts
                    if post:
                        origin = self.headers.get("Origin")
                        ok = ok and (self.headers.get("Content-Type") or "").startswith("application/json") and \
                            (origin is None or origin.split("//")[-1] in hosts)
                    if not ok:
                        self._send(403, b"not allowed", "text/plain")
                    return ok

                def do_GET(self):
                    if self._allowed():
                        super().do_GET()

                def do_POST(self):
                    if self._allowed(post=True):
                        super().do_POST()

            Guarded.reviewer = reviewer
            server = ThreadingHTTPServer(("127.0.0.1", 0), Guarded)
            server.daemon_threads = True
            threading.Thread(target=server.serve_forever, daemon=True).start()
            self.reviews[key] = (server, Guarded)
        rk = secrets.token_urlsafe(18)
        keys[rk] = key
        return f"/review/{rk}/"

    def review_port_2(self, review_key: str) -> int | None:
        """The internal port behind /review/<review key>/, or None (unknown key, or the review was closed)."""
        for rk, sk in list(self.__dict__.get("review_keys", {}).items()):
            if hmac.compare_digest(rk.encode(), str(review_key).encode()):
                entry = self.reviews.get(sk)
                return entry[0].server_address[1] if entry else None
        return None

    def finish_review(self, cid, session_dir, reviewer) -> dict:
        with self.lock:
            c = self._open(self.work_dir(cid))
            res = c.finish_review(session_dir, reviewer)
            if res.get("ok"):
                self.save_config(reviewer=str(reviewer).strip())
        return {k: res.get(k) for k in ("ok", "message", "remaining")}

    def close_reviews(self):
        for server, _ in self.reviews.values():
            server.shutdown()
            server.server_close()
        self.reviews.clear()

    # ------------------------------------------------------------ AI settings
    def ai_detection(self, refresh=False) -> dict:
        t, value = self._ai_cache
        if value is None or refresh or time.monotonic() - t > 300:
            value = pr.detect_all()
            self._ai_cache = (time.monotonic(), value)
        return value

    def ai_data(self, refresh=False) -> dict:
        det = self.ai_detection(refresh)
        command = next((h.get("command_text") for h in det["harnesses"] if h["id"] == "command"), None)
        if command is None:
            command = (pr.entry_of(pr.load_registry(), "command") or {}).get("command_text") or ""
        keys = ("id", "label", "installed", "logged_in", "ready", "message", "models", "model_efforts",
                "default_model", "efforts", "default_effort")
        return {"choice": self.config()["prelabel"], "command": command, "default_message": det["default_message"],
                "harnesses": [{k: h.get(k) for k in keys} for h in det["harnesses"]]}

    @staticmethod
    def _clean_choice(choice):
        if choice in ("default", "off"):
            return choice
        if isinstance(choice, dict) and choice.get("harness"):
            return {k: (choice.get(k) or None) for k in ("harness", "model", "effort")}
        raise AppError("Choose Automatic, a tool, or Off.")

    def _save_command(self, command):
        if command is not None and str(command).strip():
            try:
                pr.save_custom_command(command)
            except ValueError as e:
                raise AppError(f"The command could not be read ({e}). Check the quotation marks.")
            self._ai_cache = (0.0, None)

    def set_ai(self, choice, command=None, cid=None) -> dict:
        choice = self._clean_choice(choice)
        with self.lock:
            self._save_command(command)
            self.save_config(prelabel=choice)
            message = "Saved. New calibrations use this."
            if cid:
                wd = self.work_dir(cid)
                if self.cr.campaign_busy(wd):
                    message = "Saved for new calibrations. The one that is running keeps its setting."
                else:
                    self.cr.open_campaign(wd).set_options(prelabel=choice)
                    message = "Saved, also for this calibration."
        return {"ok": True, "message": message}

    def test_ai(self, choice, command=None, send=False) -> dict:
        choice = self._clean_choice(choice)
        if choice == "off":
            return {"ok": True, "message": "AI pre-marking is off: you mark every picture yourself."}
        self._save_command(command)
        return pr.check_choice(choice, send_test=bool(send))

    # ------------------------------------------------------------ other
    def setup_data(self, refresh=False) -> dict:
        try:
            results = self.results_dir()
        except AppError:
            results = Path.home() / "CalibrationAssistant" / "calibrations"
        try:
            ai = self.ai_detection(refresh)
        except (OSError, ValueError):
            ai = None
        return setup_check(results, ai)

    def set_config(self, reviewer=None, results_dir=None) -> dict:
        changes = {}
        if reviewer is not None:
            changes["reviewer"] = str(reviewer).strip()
        if results_dir is not None:
            if str(results_dir).strip():
                p = Path(str(results_dir)).expanduser()
                if not p.is_dir():
                    raise AppError(f"{p} is not a folder on this computer.")
                try:
                    write_probe(p)
                except OSError:
                    raise AppError(f"This program cannot save files in {p}. Choose a folder you can write to.")
                changes["results_dir"] = str(p.resolve())
            else:
                changes["results_dir"] = None
        # calibrations already made stay listed
        if "results_dir" in changes:
            changes["recent"] = [str(d) for d in self.known_work_dirs()][:100]
        self.save_config(**changes)
        return {"ok": True}

    def open_folder(self, cid, which) -> dict:
        wd = self.work_dir(cid)
        path = wd / "report" if which == "report" else wd
        if not path.is_dir():
            raise AppError("That folder does not exist yet.")
        open_in_file_manager(path)
        return {"ok": True, "path": str(path)}

    def help_page(self) -> str:
        if GUIDE.is_file():
            body = render_markdown(GUIDE.read_text(encoding="utf-8"))
        else:
            body = (STATIC / "help.html").read_text(encoding="utf-8")
        return ("<!doctype html><meta charset='utf-8'><meta name='viewport' content='width=device-width, initial-scale=1'>"
                "<title>Calibration Assistant help</title><link rel='stylesheet' href='/static/app.css'>"
                "<main class='doc'>" + body + "</main>")


# ====================================================================== HTTP

GET_ROUTES = {
    "/api/ping": lambda app, q: {"ok": True, "app": "calibration-assistant", "demo": app.demo},
    "/api/home": lambda app, q: app.home_data(),
    "/api/setup": lambda app, q: app.setup_data(refresh=q.get("refresh") == "1"),
    "/api/browse": lambda app, q: browse(q.get("path")),
    "/api/campaign": lambda app, q: app.campaign_data(q.get("id", "")),
    "/api/run": lambda app, q: app.run_data(q.get("id", "")),
    "/api/presets": lambda app, q: app.presets(),
    "/api/ai": lambda app, q: app.ai_data(refresh=q.get("refresh") == "1"),
    "/api/rig/template": lambda app, q: app.new_rig_template(q.get("id", ""), q.get("camera_key")),
    "/api/review_scope": lambda app, q: app.review_scope_data(q.get("id", "")),
}

POST_ROUTES = {
    "/api/new": lambda app, b: app.new_campaign(b.get("paths")),
    "/api/add_folders": lambda app, b: app.add_folders(b["id"], b.get("paths")),
    "/api/look": lambda app, b: app.look(b["id"]),
    "/api/precheck": lambda app, b: app.check_data(b["id"], b.get("force", False)),
    "/api/continue": lambda app, b: app.advance(b["id"]),
    "/api/test_recording": lambda app, b: app.test_recording(b["id"], b.get("folder"), b.get("force", False)),
    "/api/spotcheck/answer": lambda app, b: app.spotcheck_answer(b["id"], b["folder"], b["pick"], b.get("answer")),
    "/api/stop": lambda app, b: app.stop(b["id"]),
    "/api/park": lambda app, b: app.park(b["id"]),
    "/api/rig/check": lambda app, b: app.check_rig(b.get("rig") or {}, b.get("id"), b.get("camera_key")),
    "/api/rig/save": lambda app, b: app.save_rig(b["id"], b.get("rig"), b.get("camera_key"), b.get("preset_id")),
    "/api/setting": lambda app, b: app.set_setting(b["id"], b["recording_id"], b.get("setting_id")),
    "/api/sync": lambda app, b: app.set_sync(b["id"], b["session_id"], b.get("method"), b.get("offset_s"), b.get("events")),
    "/api/exclude": lambda app, b: app.exclude(b["id"], b["session_id"], b.get("excluded", True)),
    "/api/review/open": lambda app, b: app.open_review(b["id"], b["session_dir"], b.get("reviewer")),
    "/api/review_scope": lambda app, b: app.set_review_scope(b["id"], b.get("default"), b.get("sessions")),
    "/api/review/finish": lambda app, b: app.finish_review(b["id"], b["session_dir"], b.get("reviewer")),
    "/api/ai": lambda app, b: app.set_ai(b.get("choice"), b.get("command"), b.get("id")),
    "/api/ai/test": lambda app, b: app.test_ai(b.get("choice"), b.get("command"), b.get("send", False)),
    "/api/config": lambda app, b: app.set_config(b.get("reviewer"), b.get("results_dir")),
    "/api/open_folder": lambda app, b: app.open_folder(b["id"], b.get("which")),
}

STATIC_TYPES = {".html": "text/html; charset=utf-8", ".css": "text/css; charset=utf-8",
                ".js": "text/javascript; charset=utf-8", ".json": "application/json", ".png": "image/png",
                ".jpg": "image/jpeg", ".svg": "image/svg+xml", ".md": "text/plain; charset=utf-8",
                ".txt": "text/plain; charset=utf-8", ".csv": "text/plain; charset=utf-8"}


class Handler(BaseHTTPRequestHandler):
    app: App = None
    server_version = "CalibrationAssistant/1"

    def log_message(self, fmt, *args):
        pass

    def send_bytes(self, code, body: bytes, ctype: str, cache=False):
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "max-age=300" if cache else "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Referrer-Policy", "no-referrer")
        self.end_headers()
        if self.command != "HEAD":
            self.wfile.write(body)

    def send_json(self, code, obj):
        self.send_bytes(code, json.dumps(obj, default=str).encode("utf-8"), "application/json")

    def _host_ok(self) -> bool:
        return self.app.host_ok(self.headers.get("Host"), self.server.server_address[1])

    def _from_this_computer(self) -> bool:
        return self.client_address[0] in ("127.0.0.1", "::1", "::ffff:127.0.0.1")

    def _token_ok(self, value) -> bool:
        return hmac.compare_digest(str(value or "").encode(), self.app.token.encode())

    def _guarded(self, fn):
        try:
            fn()
        except (BrokenPipeError, ConnectionResetError):
            pass
        except AppError as e:
            self.send_json(e.status, {"error": e.message, "details": e.details})
        except Exception as e:  # noqa: BLE001
            busy = type(e).__name__ == "CampaignBusy"
            if busy:
                self.send_json(409, {"error": str(e), "details": ""})
            elif isinstance(e, ValueError):
                self.send_json(400, {"error": str(e), "details": traceback.format_exc()})
            else:
                self.app.log_error(f"{self.command} {urllib.parse.urlsplit(self.path).path.split('/')[1]}", e)
                self.send_json(500, {"error": "Something went wrong inside the program. Press 'Copy details for "
                                             "support' and send them to the maintainer.",
                                     "details": traceback.format_exc()})

    def do_GET(self):
        self._guarded(self._get)

    def do_POST(self):
        self._guarded(self._post)

    def _get(self):
        if not self._host_ok():
            return self.send_bytes(403, b"not allowed", "text/plain")
        url = urllib.parse.urlsplit(self.path)
        path = url.path
        query = {k: v[0] for k, v in urllib.parse.parse_qs(url.query).items()}
        if path in ("/", "/index.html"):
            if self.app.remote and not self._from_this_computer() and \
                    not hmac.compare_digest(str(query.get("key") or "").encode(), self.app.token.encode()):
                return self.send_bytes(403, "Open the full address the Calibration Assistant printed when it started "
                                            "(it ends with ?key=...).".encode("utf-8"), "text/plain; charset=utf-8")
            self.app.last_request = time.monotonic()
            page = (STATIC / "index.html").read_text(encoding="utf-8").replace("__TOKEN__", self.app.token)
            return self.send_bytes(200, page.encode("utf-8"), STATIC_TYPES[".html"])
        if path.startswith("/static/"):
            return self._file(STATIC, path[len("/static/"):], cache=False)
        if path == "/help":
            return self.send_bytes(200, self.app.help_page().encode("utf-8"), STATIC_TYPES[".html"])
        if path.startswith("/guide-screens/"):
            name = path[len("/guide-screens/"):]
            if not re.fullmatch(r"demo_\d\d_[a-z0-9_]+\.png", name):
                return self.send_bytes(404, b"not found", "text/plain")
            return self._file(GUIDE_SCREENS, name)
        if path == "/favicon.ico":
            return self.send_bytes(204, b"", "image/x-icon")
        if path in GET_ROUTES:
            if not self._token_ok(self.headers.get("X-CA-Token")):
                return self.send_json(403, {"error": "This page is out of date. Reload it.", "details": ""})
            self.app.last_request = time.monotonic()
            return self.send_json(200, GET_ROUTES[path](self.app, query))
        self.send_bytes(404, b"not found", "text/plain")

    def _file(self, base: Path, rel: str, cache=False):
        target = (base / urllib.parse.unquote(rel)).resolve()
        if not _is_inside(target, base) or not target.is_file():
            return self.send_bytes(404, b"not found", "text/plain")
        ctype = STATIC_TYPES.get(target.suffix.lower()) or mimetypes.guess_type(target.name)[0] or "application/octet-stream"
        self.send_bytes(200, target.read_bytes(), ctype, cache=cache)

    def _post(self):
        if not self._host_ok() or not self._token_ok(self.headers.get("X-CA-Token")):
            return self.send_json(403, {"error": "This page is out of date. Reload it.", "details": ""})
        if not (self.headers.get("Content-Type") or "").startswith("application/json"):
            return self.send_json(400, {"error": "Bad request.", "details": ""})
        length = int(self.headers.get("Content-Length") or 0)
        if length > 2_000_000:
            return self.send_json(413, {"error": "Too much data.", "details": ""})
        body = json.loads(self.rfile.read(length) or b"{}")
        path = urllib.parse.urlsplit(self.path).path
        self.app.last_request = time.monotonic()
        if path == "/api/quit":
            self.send_json(200, {"ok": True})
            threading.Thread(target=self.server.shutdown, daemon=True).start()
            return
        route = POST_ROUTES.get(path)
        if route is None:
            return self.send_json(404, {"error": "Unknown request.", "details": ""})
        if path in ("/api/ai", "/api/ai/test") and body.get("command") and self.app.remote and not self._from_this_computer():
            return self.send_json(403, {"error": "The custom AI command can only be changed on the computer that runs "
                                                 "the Calibration Assistant.", "details": ""})
        try:
            result = route(self.app, body)
        except KeyError as e:
            raise AppError("The page sent an incomplete request. Reload the page and try again.", f"missing {e}")
        self.send_json(200, result)


class FilesHandler(Handler):
    """T28/I17: the campaign files (reports, data-check pages, spot-check galleries) on their own origin. Read-only
    files of a campaign's work folder, behind the file token, plus ONE narrow write: a spot-check tick."""

    def _main_origins(self):
        port = self.app.main_port
        extra = f" http://{self.app.url_host()}:{port}" if self.app.remote else ""
        return f"http://127.0.0.1:{port} http://localhost:{port}{extra}"

    def send_bytes(self, code, body: bytes, ctype: str, cache=False):
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Referrer-Policy", "no-referrer")
        self.send_header("Content-Security-Policy", f"frame-ancestors 'self' {self._main_origins()}")
        self.end_headers()
        if self.command != "HEAD":
            self.wfile.write(body)

    def _get(self):
        if not self._host_ok():
            return self.send_bytes(403, b"not allowed", "text/plain")
        path = urllib.parse.urlsplit(self.path).path
        if path.startswith("/files/"):
            parts = path[len("/files/"):].split("/", 2)
            if len(parts) != 3 or not hmac.compare_digest(parts[0].encode(), self.app.file_token.encode()):
                return self.send_bytes(403, b"not allowed", "text/plain")
            return self._file(self.app.work_dir(parts[1]), parts[2])
        self.send_bytes(404, b"not found", "text/plain")

    def _post(self):
        # the spot-check page saves a tick with the file token it was opened with (its own origin)
        ok = self._host_ok() and hmac.compare_digest(str(self.headers.get("X-CA-Token") or "").encode(), self.app.file_token.encode())
        path = urllib.parse.urlsplit(self.path).path
        if not ok or path != "/api/spotcheck/answer" or \
                not (self.headers.get("Content-Type") or "").startswith("application/json"):
            return self.send_json(403, {"error": "not allowed", "details": ""})
        length = int(self.headers.get("Content-Length") or 0)
        if length > 10_000:
            return self.send_json(413, {"error": "Too much data.", "details": ""})
        b = json.loads(self.rfile.read(length) or b"{}")
        self.app.last_request = time.monotonic()
        self.send_json(200, self.app.spotcheck_answer(b["id"], b["folder"], b["pick"], b.get("answer")))


class Server(ThreadingHTTPServer):
    daemon_threads = True
    allow_reuse_address = os.name != "nt"     # on Windows this would let two apps share the port
    files_server = None

    def shutdown(self):
        if self.files_server is not None:
            self.files_server.shutdown()
        super().shutdown()

    def server_close(self):
        if self.files_server is not None:
            self.files_server.server_close()
        super().server_close()


LOOPBACK_NAMES = ("127.0.0.1", "localhost", "::1")


def local_host(bind_host: str) -> str:
    """The address this computer's own browser uses."""
    return "127.0.0.1" if bind_host in LOOPBACK_NAMES + ("0.0.0.0", "", "::") else bind_host


def lan_addresses() -> list[str]:
    """This computer's IPv4 addresses that another computer can use (best effort, no network traffic)."""
    out = set()
    try:
        out |= {a[4][0] for a in socket.getaddrinfo(socket.gethostname(), None, socket.AF_INET)}
    except OSError:
        pass
    try:
        with socket.socket(socket.AF_INET, socket.SOCK_DGRAM) as s:
            s.connect(("10.255.255.255", 1))        # UDP connect sends nothing; it only picks the outgoing interface
            out.add(s.getsockname()[0])
    except OSError:
        pass
    return sorted(a for a in out if not a.startswith("127."))


def make_server(app: App, port=DEFAULT_PORT, host="127.0.0.1", allow_hosts=()) -> Server:
    """The app server, plus the files server (another port, started here) whose address goes into app.files_base.
    host = 127.0.0.1 (default) or 0.0.0.0 / a LAN address so another computer can review (needs the ?key= address)."""
    app.bind_host = host
    if app.remote:
        app.allowed_names |= {n.lower() for n in (socket.gethostname(), socket.getfqdn(), *lan_addresses(), *allow_hosts)}
        if host not in ("0.0.0.0", "", "::"):
            app.allowed_names.add(host.lower())
    handler = type("BoundHandler", (Handler,), {"app": app})
    try:
        server = Server((host, port), handler)
    except OSError:
        server = Server((host, 0), handler)
    app.main_port = server.server_address[1]
    files = ThreadingHTTPServer((host, 0), type("BoundFilesHandler", (FilesHandler,), {"app": app}))
    files.daemon_threads = True
    app.files_port = files.server_address[1]
    app.files_base = f"http://{local_host(host)}:{files.server_address[1]}"
    threading.Thread(target=files.serve_forever, daemon=True).start()
    server.files_server = files
    return server


# ====================================================================== one port (T30d)
# Only the main port is reachable from other computers. The files server and the review servers keep their own random
# ports but bind 127.0.0.1; the main server forwards to them:
#   /review/<review key>/...      -> that session's review server (trusted app page, same origin, needs its fetches)
#   /files/<file token>/<cid>/... -> the files server; served with a sandbox CSP (no allow-same-origin), so campaign
#                                    HTML runs in an opaque origin and cannot read the app page, its token or the API
#   POST /api/spotcheck/answer with the FILE token (from a sandboxed gallery, Origin "null") -> the files server's tick

HOP_BY_HOP = {"connection", "keep-alive", "proxy-authenticate", "proxy-authorization", "proxy-connection", "te",
              "trailer", "trailers", "transfer-encoding", "upgrade"}
FILES_SANDBOX = "sandbox allow-scripts allow-popups allow-forms allow-downloads"
PROXY_TIMEOUT_S = 120
PROXY_MAX_BODY = 20_000_000
PROXY_GONE = {"review": "This review page is no longer open. Go back to the Calibration Assistant and press the button "
                        "that opens the review again.",
              "files": "The Calibration Assistant cannot show this file right now. Close this tab, reload the "
                       "assistant's page and try again."}


class OnePortHandler(Handler):
    """The main server of make_server_2: the app, plus the forwarding to the internal servers."""

    def do_GET(self):
        url = urllib.parse.urlsplit(self.path)
        if url.path in ("/", "/index.html") and not self._host_ok():
            return self._unknown_name_2()
        if url.path in ("/", "/index.html") and self.app.any_host and not self._loopback_name_2() and \
                not hmac.compare_digest(str(urllib.parse.parse_qs(url.query).get("key", [""])[0]).encode(), self.app.token.encode()):
            # any host name is accepted, so the page (it holds the token) needs the key under every name except
            # 127.0.0.1/localhost, even from this computer: a web page that points its own DNS name at this computer
            # (DNS rebinding) must not get the token
            return self.send_bytes(403, "Open the full address the Calibration Assistant printed when it started "
                                        "(it ends with ?key=...).".encode("utf-8"), "text/plain; charset=utf-8")
        if not self._proxy_2():
            super().do_GET()

    def _loopback_name_2(self) -> bool:
        name = str(self.headers.get("Host") or "").rpartition(":")[0] or str(self.headers.get("Host") or "")
        return name.lower() in ("127.0.0.1", "localhost", "[::1]")

    def _unknown_name_2(self):
        """The page was opened under a name this computer does not know (e.g. a router's DNS name): say how to fix it."""
        name = str(self.headers.get("Host") or "").rpartition(":")[0] or str(self.headers.get("Host") or "")
        ok_name = re.fullmatch(r"[A-Za-z0-9.\-\[\]:]{1,253}", name or "") is not None
        shown = name if ok_name else "that name"
        if self.app.remote:
            msg = (f"Not allowed: this Calibration Assistant was started with --allow-host, which allows only the names "
                   f"given there, and '{shown}' is not one of them. Start it again with --allow-host {shown} added (or "
                   f"without any --allow-host to allow every name), then open the address with ?key=... again. With "
                   f"--allow-host the port in the address must be the assistant's own port ({self.server.server_address[1]}).")
        else:
            msg = (f"Not allowed: this Calibration Assistant only answers this computer (127.0.0.1). To review from "
                   f"another computer, start it with --host 0.0.0.0 and open the address it prints (with ?key=...).")
        self._plain_2(403, msg)

    def do_HEAD(self):
        if not self._proxy_2():
            self._guarded(self._get)

    def do_POST(self):
        if not self._proxy_2():
            super().do_POST()

    def do_OPTIONS(self):
        # CORS preflight of the spot-check tick from a sandboxed gallery (Origin "null"); nothing else is answered
        if self._host_ok() and urllib.parse.urlsplit(self.path).path == "/api/spotcheck/answer" and \
                self.headers.get("Origin") == "null":
            self.send_response(204)
            self.send_header("Access-Control-Allow-Origin", "null")
            self.send_header("Access-Control-Allow-Methods", "POST")
            self.send_header("Access-Control-Allow-Headers", "Content-Type, X-CA-Token")
            self.send_header("Access-Control-Max-Age", "600")
            self.send_header("Content-Length", "0")
            self.end_headers()
            return
        self.send_bytes(403, b"not allowed", "text/plain")

    def _plain_2(self, code, text):
        self.send_bytes(code, text.encode("utf-8"), "text/plain; charset=utf-8")

    def _proxy_2(self) -> bool:
        """Forward the request if it is for an internal server; True when it was answered here."""
        url = urllib.parse.urlsplit(self.path)
        path = url.path
        if path.startswith("/review/"):
            kind = "review"
        elif path.startswith("/files/"):
            kind = "files"
        elif path == "/api/spotcheck/answer" and self.command == "POST" and \
                hmac.compare_digest(str(self.headers.get("X-CA-Token") or "").encode(), self.app.file_token.encode()):
            kind = "tick"
        else:
            return False
        try:
            if not self._host_ok():
                self._plain_2(403, "not allowed")
                return True
            if kind == "review":
                rk, sep, rest = path[len("/review/"):].partition("/")
                port = self.app.review_port_2(rk)
                if port is None:
                    self._plain_2(404, "This review address is no longer valid. Go back to the Calibration Assistant "
                                       "and open the review again.")
                    return True
                if not sep:                                   # the page's relative links need the trailing slash
                    self.send_response(301)
                    self.send_header("Location", f"/review/{rk}/")
                    self.send_header("Content-Length", "0")
                    self.end_headers()
                    return True
                if self.command == "POST":
                    origin = self.headers.get("Origin")
                    same = origin is not None and origin.split("//")[-1].lower() == str(self.headers.get("Host") or "").lower()
                    if origin is not None and not (same if self.app.any_host else
                                                   self.app.host_ok(origin.split("//")[-1], self.server.server_address[1])):
                        self._plain_2(403, "not allowed")
                        return True
                self._forward_2(port, "/" + rest + (f"?{url.query}" if url.query else ""), kind)
            else:
                port = self.app.files_port_2
                if port is None:
                    self._plain_2(502, PROXY_GONE["files"])
                    return True
                self._forward_2(port, self.path, kind)
        except (BrokenPipeError, ConnectionResetError):
            pass
        return True

    def _forward_2(self, port: int, target: str, kind: str):
        import http.client
        body = None
        if self.command == "POST":
            if self.headers.get("Transfer-Encoding"):
                return self._plain_2(411, "Bad request.")
            length = int(self.headers.get("Content-Length") or 0)
            if length > PROXY_MAX_BODY:
                return self._plain_2(413, "Too much data.")
            body = self.rfile.read(length)
        drop = HOP_BY_HOP | {h.strip().lower() for h in (self.headers.get("Connection") or "").split(",")} | \
            {"host", "origin", "content-length"}
        headers = {k: v for k, v in self.headers.items() if k.lower() not in drop}
        headers["Host"] = f"127.0.0.1:{port}"
        if kind == "review" and self.headers.get("Origin") is not None:
            headers["Origin"] = f"http://127.0.0.1:{port}"          # checked against the main port above
        if body is not None:
            headers["Content-Length"] = str(len(body))
        conn = http.client.HTTPConnection("127.0.0.1", port, timeout=PROXY_TIMEOUT_S)
        try:
            try:
                # HEAD is sent as GET (the internal servers answer GET only) and the body is not passed on
                conn.request("GET" if self.command == "HEAD" else self.command, target, body=body, headers=headers)
                resp = conn.getresponse()
            except OSError:
                return self._plain_2(502, PROXY_GONE["review" if kind == "review" else "files"])
            self.send_response(resp.status)
            skip = HOP_BY_HOP | {"server", "date"}
            if kind != "review":
                skip |= {"content-security-policy", "cache-control", "x-content-type-options", "access-control-allow-origin"}
            has_length = False
            for k, v in resp.getheaders():
                if k.lower() in skip:
                    continue
                has_length |= k.lower() == "content-length"
                self.send_header(k, v)
            if kind == "review":
                self.send_header("X-Content-Type-Options", "nosniff")
            else:
                self.send_header("Content-Security-Policy",
                                 f"{FILES_SANDBOX}; frame-ancestors 'self' http://{self.headers.get('Host')}")
                self.send_header("X-Content-Type-Options", "nosniff")
                self.send_header("Cache-Control", "no-store")
                if self.headers.get("Origin") == "null":       # the sandboxed page's own fetches (answers.json, tick)
                    self.send_header("Access-Control-Allow-Origin", "null")
            if not has_length:
                self.close_connection = True
            self.end_headers()
            if self.command == "HEAD":
                return
            while True:
                chunk = resp.read(65536)
                if not chunk:
                    break
                self.wfile.write(chunk)
        finally:
            conn.close()


def make_server_2(app: App, port=DEFAULT_PORT, host="127.0.0.1", allow_hosts=()) -> Server:
    """T30d: the app server on `port` (bound to `host`), and the files server on a random port bound to 127.0.0.1;
    every URL handed to a page is a path on the main port (one port to open or forward). Review servers also bind
    127.0.0.1 (App._review_server_2)."""
    app.bind_host = host
    app.one_port = True
    if app.remote:
        if allow_hosts:     # locked: only the names given (and this computer's own loopback names)
            app.allowed_names = {"127.0.0.1", "localhost"} | {n.lower() for n in allow_hosts}
        else:               # default: any name that reaches this computer works
            app.any_host = True
            app.allowed_names |= {n.lower() for n in (socket.gethostname(), socket.getfqdn(), *lan_addresses())}
            if host not in ("0.0.0.0", "", "::"):
                app.allowed_names.add(host.lower())
    handler = type("BoundOnePortHandler", (OnePortHandler,), {"app": app})
    try:
        server = Server((host, port), handler)
    except OSError:
        server = Server((host, 0), handler)
    app.main_port = server.server_address[1]
    files = ThreadingHTTPServer(("127.0.0.1", 0), type("BoundFilesHandler", (FilesHandler,), {"app": app}))
    files.daemon_threads = True
    app.files_port_2 = files.server_address[1]
    app.files_port = None             # file URLs are paths on the main port (files_url_base() -> files_base = "")
    app.files_base = ""
    threading.Thread(target=files.serve_forever, daemon=True).start()
    server.files_server = files
    return server


# ====================================================================== start

def apply_environment(home: Path) -> None:
    """Make the tools findable when started from a desktop icon, and point the calculation steps at this
    Python (they read these variables)."""
    os.environ["PATH"] = pr.augmented_path()
    os.environ["CALIBRATION_ASSISTANT_HOME"] = str(home)
    for var in ("CLICKER_PYTHON", "CLICKER_PLOT_PYTHON", "CLICKER_V2_PYTHON"):
        os.environ.setdefault(var, sys.executable)


def running_instance(home: Path) -> str | None:
    """The address of an app that is already running (same settings folder), else None."""
    info = read_json(home / "server.json")
    if not info:
        return None
    url = f"http://127.0.0.1:{info.get('port')}/"
    try:
        req = urllib.request.Request(url + "api/ping", headers={"X-CA-Token": info.get("token", "")})
        opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
        with opener.open(req, timeout=3) as r:
            return url if json.load(r).get("app") == "calibration-assistant" else None
    except (OSError, ValueError, urllib.error.URLError):
        return None


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--port", type=int, default=DEFAULT_PORT)
    ap.add_argument("--host", default="127.0.0.1",
                    help="network address to listen on; 0.0.0.0 lets another computer on the network open it (with the "
                         "printed ?key= address)")
    ap.add_argument("--allow-host", action="append", default=[], metavar="NAME",
                    help="with --host: allow ONLY these host names (repeatable; this computer's own 127.0.0.1/localhost "
                         "always work). Without it, any name or address that reaches this computer works (the ?key= "
                         "address is still needed)")
    ap.add_argument("--no-browser", action="store_true")
    ap.add_argument("--demo", action="store_true", help="simulated mode: nothing is measured or installed")
    ap.add_argument("--home", help="settings folder (default ~/.calibration_assistant)")
    args = ap.parse_args(argv)
    home = Path(args.home).expanduser().resolve() if args.home else pr.app_home()
    if args.demo and not args.home:
        home = home / "demo"
    home.mkdir(parents=True, exist_ok=True)
    if sys.stdout is None or sys.stderr is None:     # started without a console (Windows pythonw)
        log = open(home / "app_console.log", "a", encoding="utf-8")
        sys.stdout = sys.stderr = log
    apply_environment(home)
    already = running_instance(home)
    if already:
        print(f"The Calibration Assistant is already running at {already}")
        if not args.no_browser:
            webbrowser.open(already)
        return 0
    app = App(home=home, demo=args.demo)
    server = make_server_2(app, args.port, host=args.host, allow_hosts=args.allow_host)    # T30d: one port
    port = server.server_address[1]
    url = f"http://{local_host(args.host)}:{port}/" + (f"?key={app.token}" if app.remote else "")
    write_json(home / "server.json", {"port": server.server_address[1], "token": app.token, "pid": os.getpid()})
    try:
        os.chmod(home / "server.json", 0o600)
    except OSError:
        pass

    def idle_watch():
        while True:
            time.sleep(60)
            if time.monotonic() - app.last_request > IDLE_EXIT_S:
                server.shutdown()
                return

    threading.Thread(target=idle_watch, daemon=True).start()
    print(f"Calibration Assistant: {url}  (close this window or press 'Quit' in the page to stop)", flush=True)
    if app.remote:
        if app.any_host:
            for ip in lan_addresses() or ["<this computer's address>"]:
                print(f"  From another computer: http://{ip}:{port}/?key={app.token}", flush=True)
            print("  Any other name or address that reaches this computer works too (e.g. a router's name with a "
                  "forwarded port), with the same ?key= part.", flush=True)
        else:
            for name in args.allow_host:
                print(f"  From another computer: http://{name}:{port}/?key={app.token}", flush=True)
            print("  Only these names are allowed (--allow-host).", flush=True)
        print("  Anyone with this address can use the assistant: share it only with the reviewer.", flush=True)
    if not args.no_browser:
        threading.Timer(0.3, webbrowser.open, args=(url,)).start()
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        app.close_reviews()
        server.server_close()
        if (read_json(home / "server.json") or {}).get("token") == app.token:     # not a newer instance's file
            (home / "server.json").unlink(missing_ok=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
