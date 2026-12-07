#!/usr/bin/env python3
"""calibrate_rig: turnkey calibration driver for any camera + acoustic-array rig (T15).

Turns one or more folders of recordings into an installed calibration, resumably, and says in plain
language what passed and what is missing. A non-technical user drives it through the web app
(tools/calibrate_rig_app.py, T16); everything the app needs is in this Python API. The CLI is thin.

API (plan "Interfaces fixed by the lead"; reference: docs/calibrate_rig_driver.md):
    discover(paths) -> Inventory
    open_campaign(work_dir=None, paths=None, rig=None, options=None) -> Campaign
    Campaign.status() / precheck(on_progress) / advance(until, on_progress) / checklist()
    Campaign.review_targets() / finish_review(session_dir, reviewer)
    plus the app helpers: set_rig, assign_camera, set_setting, set_sync, exclude_session, set_options.

Stages S0_discover ... S9_report (state.json, schema calibrate_rig/1). Every stage is idempotent: it
stores a hash of its inputs and a rerun skips it unless the inputs changed. Long stages run through
tools/run_calibrate_job.py (portable; receipts; errors appended to docs/error.log), and every part that
forks (T22's pre-check and report, Julia, the lens measurement) runs in a child process, so the API is safe
to call from a worker thread of a threaded web server. launch() runs a whole precheck/advance in a separate
process (BackgroundRun). Outputs go to the work dir, never into the source folders: default
$CALIBRATE_RIG_WORK_ROOT, else $CALF_ROOT/upload/results/calibrate_rig/<campaign>/, else
~/CalibrationAssistant/calibrations/<campaign>/. Works on Linux, macOS and Windows.

Stage implementations belong to other tasks. Each is called through `Hooks`; when the implementing
file does not exist yet, the hook raises HookUnavailable (the stage fails with a plain message) or, for
the final report, falls back to a minimal page. `options={"simulate": True}` swaps in SimulatedHooks,
which write small fake outputs so the whole flow (and the app) can be exercised without real work.

CLI:
    calibrate_rig.py discover PATH...                      (print the inventory; writes nothing)
    calibrate_rig.py precheck PATH... [--work-dir D] [--rig rig.json] [--pattern 9x6]
    calibrate_rig.py run PATH...      [--work-dir D] [--until S5_review] [--prelabel-harness H ...]
    calibrate_rig.py status|checklist --work-dir D
    calibrate_rig.py finish-review --work-dir D SESSION_DIR --reviewer NAME
"""
from __future__ import annotations

import argparse
import concurrent.futures
import contextlib
import copy
import csv
import datetime as _dt
import hashlib
import html
import json
import math
import os
import re
import shutil
import subprocess
import sys
import threading
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
TOOLS = REPO / "tools"
if str(TOOLS) not in sys.path:
    sys.path.insert(0, str(TOOLS))

import run_calibrate_job as rcj  # noqa: E402  (portable job runner, FileLock, venv_python)
import calibrate_rig_cards as cards  # noqa: E402  (the checklist: one card per camera setting)

STATE_SCHEMA = "calibrate_rig/1"
INVENTORY_SCHEMA = "calibrate_rig/inventory/1"
CHECKLIST_SCHEMA = "calibrate_rig/checklist/2"   # 2: one card per camera setting
RIG_SCHEMA = "calibrate_rig/rig/1"
FIT_CONFIG_SCHEMA = "calibrate_rig/fit_install_config/1"
# the tracked fit protocol (T28/I04): the same default as tools/run_clicker_fit_install_v2.jl
DEFAULT_FIT_PREREG = REPO / "calibration_records" / "preregistration" / "preregistration_v6.json"
# T29: every rig that is not a GoPro + D3 preset is fitted under the generic protocol (rig sound speed, its own estimators,
# gate and focal bounds); the presets keep protocol 6
GENERIC_FIT_PREREG = REPO / "calibration_records" / "preregistration" / "preregistration_generic_v4.json"   # T29 v4 (amends _v3)
GENERIC_V2_PROTOCOL = "clicker-constrained-v2-protocol/generic-2.0"
GENERIC_V3_PROTOCOL = "clicker-constrained-v2-protocol/generic-3.0"
GENERIC_V4_PROTOCOL = "clicker-constrained-v2-protocol/generic-4.0"
LENS_RULE_2_PROTOCOLS = (GENERIC_V2_PROTOCOL, GENERIC_V3_PROTOCOL, GENERIC_V4_PROTOCOL)   # protocols whose lens-family rule is generic-2
D3_PRESET_RIGS = ("gopro_d3_A", "gopro_d3_B")
DRIVER_VERSION = "1"
PREPARE_LAYOUT = 2          # 2: sessions recorded together share one parent dir (cross-rig matches)

STAGES = ["S0_discover", "S1_board_coverage", "S2_intrinsics", "S3_prepare", "S4_prelabel",
          "S5_review", "S6_fit", "S7_install", "S8_smoke", "S9_report"]
STAGE_TITLES = {
    "S0_discover": "Find and identify the recordings",
    "S1_board_coverage": "Check the checkerboard and clicker coverage",
    "S2_intrinsics": "Measure the camera lens (checkerboard)",
    "S3_prepare": "Prepare the clicker recordings",
    "S4_prelabel": "AI pre-marking of the clicker",
    "S5_review": "Your review of the clicker positions",
    "S6_fit": "Calculate the calibration",
    "S7_install": "Check and install the calibration",
    "S8_smoke": "Test run on one recording",
    "S9_report": "Final report",
}
STATUSES = ("pending", "running", "needs_person", "done", "failed", "skipped")
LEVELS = ("PASS", "WARN", "MISSING", "FAIL")
LEVEL_ORDER = {"FAIL": 0, "MISSING": 1, "WARN": 2, "PASS": 3}

DEFAULT_OPTIONS = {
    "campaign": None,          # campaign name (default: derived from the folder names)
    "pattern": None,           # checkerboard inner corners, e.g. "9x6" (None: detected)
    "thresholds": None,        # pre-check thresholds passed to T22 (None: T22 defaults)
    "prelabel": "off",         # "off" (default since 2026-12-07: AI only when chosen) | "default" (codex terra -> claude haiku -> manual) | {"harness", "model", "effort"}
    "smoke": False,            # S8 test on a recording, OPTIONAL. A folder or {rig_id: folder} = a dolphin recording to
                               # test; True = the first clicker folder of each rig; False = skip.
    "smoke_mode": "spotcheck", # "spotcheck": audio detection + about smoke_n video frames with their dots, ticked by a
                               # person; "full": the whole generic runtime run (run_contiguous_folders_calibrated_2_1)
    "smoke_method": "Impulse6_srpPhat",   # spot check: the localization method whose dots are judged
    "smoke_n": 30,             # spot check: number of pictures
    "smoke_force": False,      # spot check: use the new profile on a recording whose date or setting it was not made for
    "workers": None,           # parallel workers for board detection, lens fits and the data check (None: every core)
    "registry": None,          # install target (file/dir); None: CLICKER_REGISTRY_V2, else the installed registry
    "fit_preregistration": None,
    "simulate": False,         # True: SimulatedHooks (fake outputs, for tests and app development)
    "sound_speed_m_s": None,
    "borrow_lens": True,       # no checkerboard for a (rig, setting): use the lens of another rig recorded in the
                               # same setting (same mode, field of view, resolution); the result is provisional
    "board_max_views": 100,    # rigs other than the GoPro + D3 presets: at most this many checkerboard views per setting
                               # go into the lens fit (S2 time grows with the views; None = 40 per clip only)
    "review_scope": None,      # T29 phase 2: which frames the AI pre-marks and the person reviews. "gated" = only the
                               # frames of clicks that pass the fit's label-free gate with one frame (sync mapped);
                               # "all" = every frame (before T29). None = "gated" for rigs other than the GoPro + D3
                               # presets, "all" for the presets
    "board_scan": "dense",     # T30: "dense" (default) = scan every board_scan_step-th frame of the checkerboard videos at
                               # low resolution and pick the views by coverage and pose over the whole setting (data check
                               # and lens); "sampled" = the earlier 3 frames per second with 40 views per clip
    "board_scan_step": 3,      # T30: with board_scan "dense": scan every k-th frame (1 = every frame)
    "merge_sessions": "auto",  # T30c: fit every reviewed session of one (rig, setting) together (one mounting): "auto" = yes
                               # for the GoPro + D3 presets when there is more than one; True / False = always / never
    "extra_sessions": [],      # T30c: sealed session folders of EARLIER campaigns (same rigs) fitted together with this
                               # campaign's reviewed sessions of the same rig and setting (no automatic search yet)
    "isolated_board_detection": True,   # True (default): one fresh process per checkerboard frame, so board
                               # detection is bit-identical on every run (~3% slower); False: shared workers
}

GOPRO_RE = re.compile(r"^G([HXLP])(\d{2})(\d{4})$", re.IGNORECASE)
GOPRO_OLD_RE = re.compile(r"^(?:GOPR(\d{4})|GP(\d{2})(\d{4}))$", re.IGNORECASE)
NUMBERED_RE = re.compile(r"^(.*?)[_-](\d{3,4})$")
STILL_FORMATS = ("image2", "png_pipe", "jpeg_pipe", "bmp_pipe", "webp_pipe", "tiff_pipe", "gif", "svg_pipe")


# ====================================================================== small helpers

def now() -> str:
    return _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds")


def slug(s, n=60) -> str:
    out = re.sub(r"[^A-Za-z0-9.-]+", "_", str(s)).strip("_.") or "x"
    return out[:n]


def canonical(obj) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), default=str)


def fit_preregistration_problem(path) -> str | None:
    """None when the fit protocol (preregistration JSON) is readable, else a plain message (T28/I04)."""
    try:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
        if not isinstance(data, dict):
            raise ValueError("not a JSON object")
        return None
    except (OSError, ValueError) as e:
        return (f"The fit protocol {path} cannot be read ({type(e).__name__}). The calculation step needs it; "
                "it comes with the program in calibration_records/preregistration/.")


def source_fingerprint(paths) -> list:
    """T28/I01: ordered [path, size, mtime_ns] of the source files, so a file replaced in place (same name) is a
    new input for every later step, not only for discovery."""
    out = []
    for p in paths or []:
        try:
            st = os.stat(p)
            out.append([str(p), st.st_size, st.st_mtime_ns])
        except OSError:
            out.append([str(p), None, None])
    return out


def _reuse_legacy_dir(new_dir, legacy_dir, ok) -> Path:
    """The folder to use: `new_dir` (keyed by contents) unless only the pre-T28 `legacy_dir` exists and ok(legacy_dir)."""
    new_dir, legacy_dir = Path(new_dir), Path(legacy_dir)
    if not new_dir.exists() and legacy_dir.exists() and ok(legacy_dir):
        return legacy_dir
    return new_dir


def _fit_dir_inputs_match(d, prereg_sha, lens_sha) -> bool:
    """A fit folder made before T28 may be reused when its recorded protocol and lens contents are the same
    (fit/selection.json `inputs`); a folder without a finished fit may be reused (the Julia step checks again)."""
    sel = read_json(Path(d) / "fit" / "selection.json", None)
    if not isinstance(sel, dict):
        return True
    inp = sel.get("inputs") or {}
    got = lambda k: (inp.get(k) or {}).get("sha256")  # noqa: E731
    return (got("preregistration") in (None, prereg_sha)) and (got("lens_prior") in (None, lens_sha))


def hash_obj(obj) -> str:
    return hashlib.sha256(canonical(obj).encode()).hexdigest()


def sha_file(path) -> str | None:
    p = Path(path)
    if not p.is_file():
        return None
    h = hashlib.sha256()
    with p.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def atomic_write(path, text: str) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + f".tmp.{os.getpid()}")
    with tmp.open("w", encoding="utf-8") as f:
        f.write(text)
        f.flush()
        os.fsync(f.fileno())
    for i in range(20):              # Windows: the rename fails while a reader has the file open
        try:
            os.replace(tmp, path)
            return
        except PermissionError:
            if i == 19:
                raise
            time.sleep(0.05)


def write_json(path, obj) -> None:
    atomic_write(path, json.dumps(obj, indent=1, default=str) + "\n")


def read_json(path, default=None):
    p = Path(path)
    if not p.is_file():
        return default
    return json.loads(p.read_text(encoding="utf-8"))


def read_csv_rows(path) -> list[dict]:
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def calf_root() -> Path | None:
    """The lab data root ($CALF_ROOT) or None. Nothing machine-specific is assumed."""
    env = os.environ.get("CALF_ROOT")
    return Path(env).expanduser() if env else None


def user_home_root() -> Path:
    """Per-user folder of the calibration assistant (any OS)."""
    return Path.home() / "CalibrationAssistant"


def default_work_root() -> Path:
    """$CALIBRATE_RIG_WORK_ROOT, else $CALF_ROOT/upload/results/calibrate_rig, else ~/CalibrationAssistant/calibrations."""
    env = os.environ.get("CALIBRATE_RIG_WORK_ROOT")
    if env:
        return Path(env).expanduser()
    root = calf_root()
    if root is not None:
        return root / "upload" / "results" / "calibrate_rig"
    return user_home_root() / "calibrations"


def legacy_campaign_name_for(paths) -> str:
    """The campaign name before T28 (folder names only; a hash only for long names). Used to find older work dirs."""
    names = sorted({slug(Path(p).resolve().name or "root", 40) for p in paths})
    name = "__".join(names)
    if len(name) > 90:
        name = name[:80] + "_" + hash_obj(sorted(str(Path(p).resolve()) for p in paths))[:8]
    return name or "campaign"


def campaign_name_for(paths) -> str:
    """Deterministic campaign name: the input folder names plus a short hash of their full paths (T28/I13), so
    /survey_a/Clicker and /survey_b/Clicker are two campaigns and a rerun of the same folders finds the same one."""
    names = sorted({slug(Path(p).resolve().name or "root", 40) for p in paths})
    return ("__".join(names)[:80] or "campaign") + "_" + hash_obj(sorted(str(Path(p).resolve()) for p in paths))[:8]


def _same_paths(state, paths) -> bool:
    return sorted(state.get("paths") or []) == sorted(str(Path(p).expanduser().resolve()) for p in paths)


def find_campaign_dir(root, paths) -> tuple[Path, bool]:
    """(work dir, exists) of the campaign for exactly these recording folders under `root` (T28/I13). A work dir is
    reused only when its state lists the same folders: the current name first, then the pre-T28 name (existing
    campaigns keep their folder and campaign id). Otherwise a new work dir with the current name."""
    root = Path(root).expanduser()
    new = (root / slug(campaign_name_for(paths), 100)).resolve()
    for wd in (new, (root / slug(legacy_campaign_name_for(paths), 100)).resolve()):
        st = read_json(wd / "state.json")
        if isinstance(st, dict) and _same_paths(st, paths):
            return wd, True
    if (new / "state.json").is_file():
        raise ValueError(f"The work folder {new} belongs to other recordings. Choose another results folder.")
    return new, False


def default_workers() -> int:
    """Every CPU thread this process may use (on Linux: its CPU affinity), at least 1."""
    try:
        return max(1, len(os.sched_getaffinity(0)))
    except (AttributeError, OSError):
        return max(1, os.cpu_count() or 1)


def python_exe(os_name: str | None = None) -> str:
    """The repo venv's python (.venv/bin/python, or .venv/Scripts/python.exe on Windows), else this python."""
    venv = rcj.venv_python(REPO / ".venv", os_name)
    return str(venv) if venv.is_file() else sys.executable


def py_cmd(*args) -> list[str]:
    """A child Python: the repo venv, UTF-8 mode (Windows would otherwise use cp1252), isolated."""
    return [python_exe(), "-X", "utf8", "-I", *map(str, args)]


def julia_cmd(script, *args) -> list[str]:
    """Julia command line; paths go in as ARGS (never pasted into code), with forward slashes."""
    return ["julia", "--project=.", "--startup-file=no", "--threads=auto", _fwd(script), *map(_fwd, args)]


def _fwd(p, os_name: str | None = None) -> str:
    """A path with forward slashes on Windows (valid for Julia and Python there); unchanged on POSIX."""
    return str(p).replace("\\", "/") if (os_name or os.name) == "nt" else str(p)


def _is_within(child: Path, parent: Path) -> bool:
    try:
        child.resolve().relative_to(parent.resolve())
        return True
    except ValueError:
        return False


def _parse_time(text):
    """Naive clock time (camera and recorder clocks are local; a 'Z' suffix on GoPro files is not UTC)."""
    if not text:
        return None
    t = str(text).split(";")[0].strip().replace("Z", "")
    t = re.sub(r"[+-]\d{2}:?\d{2}$", "", t) if "T" in t else t
    for fmt in ("%Y-%m-%dT%H:%M:%S.%f", "%Y-%m-%dT%H:%M:%S", "%Y-%m-%d %H:%M:%S", "%Y:%m:%d %H:%M:%S"):
        try:
            return _dt.datetime.strptime(t, fmt)
        except ValueError:
            continue
    return None


def _emit(on_progress, stage, message, fraction=None):
    if on_progress is None:
        return
    try:
        on_progress({"stage": stage, "message": message, "fraction": fraction})
    except Exception:  # a broken progress callback must never stop a calibration
        pass


def item(id, stage, level, title, detail, action, **extra) -> dict:
    """One checklist item. `level` in PASS|WARN|MISSING|FAIL; `action` is always 'what to do next'."""
    assert level in LEVELS, level
    out = {"id": id, "stage": stage, "level": level, "title": title, "detail": detail, "action": action}
    out.update(extra)
    return out


class HookUnavailable(RuntimeError):
    """A stage implementation (another task's file) is not installed yet."""


class StageFailed(RuntimeError):
    """A stage failed; `message` is plain language, `detail` technical."""

    def __init__(self, message, detail=""):
        super().__init__(message)
        self.message, self.detail = message, detail


class CampaignBusy(RuntimeError):
    pass


BUSY_MESSAGE = ("This calibration is already running (in another window or terminal). "
                "Wait for it to finish, or close the other window.")


def campaign_lock(work_dir) -> "rcj.FileLock":
    """The campaign's exclusive lock (<work_dir>/.lock), portable (fcntl on POSIX, msvcrt on Windows)."""
    Path(work_dir).mkdir(parents=True, exist_ok=True)
    return rcj.FileLock(Path(work_dir) / ".lock")


def campaign_busy(work_dir) -> bool:
    p = Path(work_dir) / ".lock"
    return p.exists() and rcj.FileLock(p).held_elsewhere()


def _read_progress_lines(path, pos):
    """New JSON lines of a progress file from byte `pos`: (new_pos, [dict])."""
    try:
        with open(path, "rb") as f:
            f.seek(pos)
            data = f.read()
    except OSError:
        return pos, []
    end = data.rfind(b"\n")
    if end < 0:
        return pos, []
    out = []
    for line in data[:end].splitlines():
        try:
            out.append(json.loads(line))
        except ValueError:
            continue
    return pos + end + 1, out


def _progress_writer(path):
    """on_progress callback appending JSON lines to `path` (used inside child processes)."""
    lock = threading.Lock()

    def cb(p):
        with lock, open(path, "a", encoding="utf-8") as f:
            f.write(json.dumps({k: p.get(k) for k in ("stage", "message", "fraction")}, default=str) + "\n")
            f.flush()
    return cb


# ====================================================================== rigs

RIG_DIR = REPO / "src" / "clicker_calibration" / "rigs"

_D3_SENSORS = [
    {"id": "h3", "position_m": [0.09, -0.0519615242270663, 0.0], "recorder_channel": 3},
    {"id": "h4", "position_m": [0.0, 0.103923048454133, 0.0], "recorder_channel": 4},
    {"id": "h5", "position_m": [-0.09, -0.0519615242270663, 0.0], "recorder_channel": 5},
]
_GOPRO_SETTINGS = [
    {"id": "hs_boost", "label": "HyperSmooth Boost", "match": {"eis_mode": "HS Boost", "zfov_deg": 122.113}},
    {"id": "hs_eis", "label": "HyperSmooth On", "match": {"eis_mode": "HS EIS", "zfov_deg": 138.034}},
    {"id": "off", "label": "Stabilisation off", "match": {"eis_mode": "Off", "zfov_deg": 148.277}},
]


def _d3_preset(letter, casn, mounted_on):
    # FALLBACK COPY of docs/calibrate_rig_contract.md section 4, used only while T20's preset files
    # src/clicker_calibration/rigs/gopro_d3_{A,B}.json do not exist. The files win when present.
    return {"schema_version": RIG_SCHEMA, "rig_id": f"gopro_d3_{letter}",
            "label": f"GoPro {letter} on D3 (0.18 m triangle)",
            "camera": {"name": f"GoPro {letter}", "match": {"casn": casn}, "settings": copy.deepcopy(_GOPRO_SETTINGS)},
            "array": {"array_id": "d3_triangle_0p18", "sensors": copy.deepcopy(_D3_SENSORS), "reference": "h5",
                      "recorder": {"name": "Zoom F6", "n_channels": 5, "sample_rate_hz": 192000}},
            "source": {"kind": "clicker", "band_hz": None, "threshold": None, "min_spacing_s": None},
            "sync": {"method": "camera_audio"}, "sound_speed_m_s": None,
            "mount": {"mounted_on": mounted_on, "remount_declared": False},
            "frames": {"array": "x_right_y_up_z_forward", "camera": "x_right_y_up_z_forward"}}


_FALLBACK_PRESETS = {"gopro_d3_A": _d3_preset("A", "C3441325988007", "2025-09-01"),
                     "gopro_d3_B": _d3_preset("B", "C3441327549773", "2026-02-01")}


def list_rig_presets() -> dict:
    """{rig_id: rig dict} of the known presets (T20's files, else the built-in fallback copies)."""
    out = copy.deepcopy(_FALLBACK_PRESETS)
    if RIG_DIR.is_dir():
        for p in sorted(RIG_DIR.glob("*.json")):
            try:
                rig = json.loads(p.read_text(encoding="utf-8"))
                if rig.get("schema_version") == RIG_SCHEMA and rig.get("rig_id"):
                    out[rig["rig_id"]] = rig
            except (OSError, ValueError):
                continue
    return out


def load_rig(rig) -> dict:
    if isinstance(rig, dict):
        return copy.deepcopy(rig)
    p = Path(rig)
    if not p.is_file():
        presets = list_rig_presets()
        if str(rig) in presets:
            return presets[str(rig)]
        raise ValueError(f"The rig file {rig} does not exist. Pick a rig preset or create the rig in the rig settings.")
    return json.loads(p.read_text(encoding="utf-8"))


def check_rig(rig: dict) -> list[str]:
    """Plain-language problems with a rig file (contract 1.3); [] when it is usable.
    A light Python mirror of T20's validate_rig, so the app can show problems before anything runs."""
    probs = []
    if rig.get("schema_version") != RIG_SCHEMA:
        probs.append(f"This rig file is not a calibrate_rig rig file (schema_version should be {RIG_SCHEMA}).")
    rid = str(rig.get("rig_id") or "")
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", rid):
        probs.append("The rig needs a short name made of letters, digits, '_', '.' or '-' (rig_id).")
    cam = rig.get("camera") or {}
    if not cam.get("name"):
        probs.append("Give the camera a name.")
    sets = cam.get("settings") or []
    if not sets:
        probs.append("Add at least one camera setting (recording mode).")
    ids = [s.get("id") for s in sets]
    if len(set(ids)) != len(ids) or not all(re.fullmatch(r"[a-z0-9_]+", str(i or "")) for i in ids):
        probs.append("Each camera setting needs its own short name (lower-case letters, digits and '_').")
    arr = rig.get("array") or {}
    sensors = arr.get("sensors") or []
    if len(sensors) < 3:
        probs.append(f"The array has only {len(sensors)} sensor(s). At least 3 are needed to find a direction. "
                     "Add the missing sensors in the rig settings.")
    sids = [s.get("id") for s in sensors]
    chans = [s.get("recorder_channel") for s in sensors]
    if len(set(sids)) != len(sids):
        probs.append("Two sensors have the same name. Give each sensor its own name.")
    if len(set(chans)) != len(chans):
        probs.append("Two sensors use the same recorder channel. Check the channel of each sensor.")
    if arr.get("reference") not in sids:
        probs.append("Choose which sensor is the reference sensor (it must be one of the sensors).")
    nch = (arr.get("recorder") or {}).get("n_channels")
    for s in sensors:
        c = s.get("recorder_channel")
        if not isinstance(c, int) or c < 1 or (isinstance(nch, int) and c > nch):
            probs.append(f"Sensor {s.get('id')}: its recorder channel ({c}) does not exist on a {nch}-channel recorder.")
    pos = []
    for s in sensors:
        p = s.get("position_m")
        if not (isinstance(p, list) and len(p) == 3 and all(isinstance(x, (int, float)) and math.isfinite(x) for x in p)):
            probs.append(f"Sensor {s.get('id')}: enter its position as three numbers in metres (x, y, z).")
        else:
            pos.append((s.get("id"), [float(x) for x in p]))
    for i in range(len(pos)):
        for j in range(i + 1, len(pos)):
            if math.dist(pos[i][1], pos[j][1]) < 0.01:
                probs.append(f"Sensors {pos[i][0]} and {pos[j][0]} are at the same place. Check their positions.")
    if len(pos) >= 3 and len(pos) == len(sensors):
        try:
            import numpy as np
            P = np.array([p for _, p in pos])
            sv = np.linalg.svd(P - P.mean(axis=0), compute_uv=False)
            if sv[0] > 0 and sv[1] / sv[0] < 1e-3:
                probs.append("All sensors lie on one line, so a direction cannot be found. Check the sensor "
                             "positions, or use an array whose sensors are not in a line.")
        except ImportError:
            pass
    fr = rig.get("frames") or {}
    if fr and (fr.get("array") != "x_right_y_up_z_forward" or fr.get("camera") != "x_right_y_up_z_forward"):
        probs.append("This rig file uses an unsupported axis convention.")
    sync = rig.get("sync") or {}
    if sync.get("method") not in (None, "camera_audio", "marked_event", "offset", "sync_tone"):
        probs.append("The sync method must be camera sound, a marked clap/flash, a typed offset, or a sync tone.")
    if sync.get("method") == "sync_tone":    # T29 item 11
        ch = sync.get("recorder_channel")
        if not isinstance(ch, int) or isinstance(ch, bool) or ch < 1:
            probs.append("Give the recorder channel that carries the sync tone (1, 2, ...).")
        elif any(s.get("recorder_channel") == ch for s in (rig.get("array") or {}).get("sensors") or []):
            probs.append(f"The sync tone channel {ch} is also a sensor's channel. Give the tone its own channel.")
    if sync.get("mode") not in (None, "continuous", "per_recording"):
        probs.append("The sync mode must be continuous or per recording.")
    return probs


def new_rig_template(identity: dict | None = None, rig_id: str | None = None, n_channels: int | None = None) -> dict:
    """A rig.json skeleton for the app's rig wizard, prefilled from one video's identity record.
    The sensors are left empty: the person enters them."""
    ident = identity or {}
    si = ident.get("setting_identity") or {}
    co = ((ident.get("camera_identity") or {}).get("container")) or {}
    gp = ((ident.get("camera_identity") or {}).get("gpmf")) or {}
    match = {"casn": gp["CASN"]} if gp.get("CASN") else {k: co[k] for k in ("make", "model", "serial") if co.get(k)}
    smatch = {k: si[k] for k in ("width", "height", "fps") if si.get(k)}
    if si.get("eis_mode") and si.get("eis_mode") != "Off":
        smatch["eis_mode"] = si["eis_mode"]
    sid = slug(f"{si.get('width')}x{si.get('height')}_{round(si.get('fps') or 0)}fps").lower()
    return {"schema_version": RIG_SCHEMA, "rig_id": rig_id or "my_rig", "label": "",
            "camera": {"name": "", "match": match, "settings": [{"id": re.sub(r"[^a-z0-9_]", "_", sid),
                                                                 "label": "", "match": smatch}]},
            "array": {"array_id": "", "sensors": [], "reference": None,
                      "recorder": {"name": "", "n_channels": n_channels, "sample_rate_hz": None}},
            "source": {"kind": "clicker", "band_hz": None, "threshold": None, "min_spacing_s": None},
            "sync": {"method": "camera_audio" if co.get("has_audio") else "marked_event"},
            "sound_speed_m_s": None, "mount": {"mounted_on": None, "remount_declared": False},
            "frames": {"array": "x_right_y_up_z_forward", "camera": "x_right_y_up_z_forward"}}


def _media_identity():
    import media_identity  # T21 (tools/media_identity.py)
    return media_identity


def _setting_matches(match, ident):
    return _media_identity().setting_matches(match, ident)


def _camera_matches(match, rec):
    return _media_identity().camera_matches(match, rec)


# ====================================================================== discovery

class Inventory(dict):
    """JSON-able inventory: files (used and skipped), recordings, sessions, cameras, problems."""

    @property
    def files(self):
        return self["files"]

    @property
    def skipped_files(self):
        return [f for f in self["files"] if f["kind"] == "skipped"]

    @property
    def recordings(self):
        return self["recordings"]

    @property
    def sessions(self):
        return self["sessions"]

    def recording(self, rid):
        return next(r for r in self["recordings"] if r["id"] == rid)

    def file(self, path):
        return next(f for f in self["files"] if f["path"] == path)


def walk_inputs(paths, exclude=()) -> tuple[list[tuple[str, str]], list[str]]:
    """[(file path, input root)], [missing inputs]. Every file under the paths, any extension."""
    out, missing, seen = [], [], set()
    excl = [Path(e).resolve() for e in exclude]
    for p in paths:
        root = Path(p).expanduser().resolve()
        if root.is_file():
            cands = [root]
        elif root.is_dir():
            cands = []
            for d, dirs, files in os.walk(root):
                dirs[:] = sorted(x for x in dirs if not any(_is_within(Path(d) / x, e) for e in excl))
                cands.extend(Path(d) / f for f in sorted(files))
        else:
            missing.append(str(root))
            continue
        for c in cands:
            s = str(c)
            if s not in seen and c.is_file():
                seen.add(s)
                out.append((s, str(root if root.is_dir() else root.parent)))
    return out, missing


def listing_fingerprint(paths, exclude=()) -> list:
    files, missing = walk_inputs(paths, exclude)
    rows = []
    for f, _ in files:
        st = os.stat(f)
        rows.append([f, st.st_size, st.st_mtime_ns])
    return [rows, missing]


def _probe_tags(path):
    try:
        res = subprocess.run(["ffprobe", "-v", "error", "-print_format", "json", "-show_format", path],
                             capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=60)
        return (json.loads(res.stdout or "{}").get("format") or {}).get("tags") or {}
    except (OSError, ValueError, subprocess.TimeoutExpired):
        return {}


def classify_file(path, identify=None) -> dict:
    """One file record. kind: video | audio | skipped (with a plain `reason`)."""
    st = os.stat(path)
    rec = {"path": path, "name": os.path.basename(path), "folder": os.path.dirname(path),
           "size": st.st_size, "mtime_ns": st.st_mtime_ns, "kind": "skipped", "reason": None, "detail": None}
    if st.st_size == 0:
        rec["reason"] = "empty file"
        return rec
    ident = (identify or _media_identity().identify)(path)
    rec["identity"] = ident
    kind = ident.get("kind")
    fmt = str(ident.get("format_name") or "")
    if kind == "video":
        nb = ((ident.get("camera_identity") or {}).get("container") or {}).get("nb_frames")
        if any(x in fmt.split(",") for x in STILL_FORMATS) or (nb is not None and nb <= 1) \
                or (ident.get("duration_s") is not None and ident["duration_s"] < 0.2):
            rec["reason"] = "a still image, not a video"
            rec["detail"] = f"format {fmt}"
            return rec
        rec["kind"] = "video"
    elif kind == "audio":
        rec["kind"] = "audio"
    else:
        rec["reason"] = "not a video or sound file (the program could not read it as one)"
        rec["detail"] = ident.get("reason")
        return rec
    rec["duration_s"] = ident.get("duration_s")
    rec["creation_time"] = ident.get("creation_time")
    if rec["kind"] == "audio":
        a = (ident.get("audio_streams") or [{}])[0]
        rec["channels"] = a.get("channels")
        rec["sample_rate_hz"] = a.get("sample_rate_hz")
        tags = {k.lower(): v for k, v in _probe_tags(path).items()}
        rec["encoder"] = tags.get("encoded_by") or tags.get("encoder")
        tref = tags.get("time_reference")
        if tref and str(tref).isdigit() and rec["sample_rate_hz"]:
            rec["timecode_s"] = int(tref) / rec["sample_rate_hz"]
        start = None
        if tags.get("date") and tags.get("creation_time") and "T" not in str(tags["creation_time"]):
            start = _parse_time(f"{tags['date']} {tags['creation_time']}")
        rec["start"] = (start or _parse_time(rec["creation_time"]))
    else:
        key = ident.get("camera_key")
        si = ident.get("setting_identity") or {}
        if not key or not str(key).strip("|"):
            key = f"unnamed:{si.get('width')}x{si.get('height')}@{si.get('fps')}:{si.get('codec')}"
        rec["camera_key"] = key
        rec["setting_identity"] = si
        rec["has_audio"] = bool(((ident.get("camera_identity") or {}).get("container") or {}).get("has_audio"))
        rec["start"] = _parse_time(rec["creation_time"])
    if rec.get("start") is None:
        # T29 phase 2: a file without a time tag (the old device's .mkv/.flac) gets the date-time in its name, if any
        rec["start"] = _time_from_name_2(Path(path).name)
        if rec["start"] is not None:
            rec["start_source"] = "file name"
    if rec.get("start") is not None:
        rec["start"] = rec["start"].isoformat()
    return rec


NAME_TIME_RE_2 = re.compile(r"(?<!\d)((?:19|20)\d{2})[-_]?(\d{2})[-_]?(\d{2})[_ T-](\d{2})[.:_-]?(\d{2})[.:_-]?(\d{2})(?!\d)")


def _time_from_name_2(name):
    """The recording start written in a file name (e.g. 20231006_11.37.13_log.flac, 2025-10-06_14-27-56.wav), or None.
    Used only when the file has no time tag (T29 phase 2)."""
    m = NAME_TIME_RE_2.search(str(name))
    if not m:
        return None
    try:
        return _dt.datetime(*(int(x) for x in m.groups()))
    except ValueError:
        return None


def _chain_key_video(f):
    stem = Path(f["name"]).stem
    m = GOPRO_RE.match(stem)
    if m:
        return ("gopro", m.group(1).upper() + m.group(3)), int(m.group(2))
    m = GOPRO_OLD_RE.match(stem)
    if m:
        return ("gopro", "P" + (m.group(1) or m.group(3))), 0 if m.group(1) else int(m.group(2))
    return None, None


def _contiguous(prev, nxt, tol_s=2.0):
    a, b = _parse_time(prev.get("start")), _parse_time(nxt.get("start"))
    if a is None or b is None or prev.get("duration_s") is None:
        return False
    gap = (b - a).total_seconds() - prev["duration_s"]
    return abs(gap) <= tol_s


def _same_format(a, b):
    if a["kind"] == "audio":
        return a.get("channels") == b.get("channels") and a.get("sample_rate_hz") == b.get("sample_rate_hz")
    return a.get("camera_key") == b.get("camera_key") and a.get("setting_identity") == b.get("setting_identity")


def chain_recordings(files) -> list[list[dict]]:
    """Group the media files of ONE folder and ONE kind into multi-file recordings, in time order.
    Video: GoPro chapters (GHccNNNN, GXccNNNN, GOPRNNNN/GPccNNNN), else contiguous timestamps.
    Audio: BWF timecode contiguity (exact), else numbered parts (take_0001, take_0002), else timestamps."""
    groups, rest = {}, []
    for f in files:
        key, part = (_chain_key_video(f) if f["kind"] == "video" else (None, None))
        if key:
            groups.setdefault(key, []).append((part, f))
        else:
            rest.append(f)
    chains = [[f for _, f in sorted(v, key=lambda t: t[0])] for _, v in sorted(groups.items())]
    for c in chains:
        for f in c:
            f["_chained_by"] = "camera chapters" if len(c) > 1 else None

    def order(f):
        return (f.get("timecode_s") if f.get("timecode_s") is not None else float("inf"),
                f.get("start") or "", f["name"])

    rest.sort(key=order)
    cur = []
    for f in rest:
        if cur:
            p = cur[-1]
            how = None
            if _same_format(p, f):
                if p.get("timecode_s") is not None and f.get("timecode_s") is not None and p.get("duration_s"):
                    if abs(f["timecode_s"] - (p["timecode_s"] + p["duration_s"])) <= 0.01:
                        how = "recorder timecode"
                else:
                    mp, mf = NUMBERED_RE.match(Path(p["name"]).stem), NUMBERED_RE.match(Path(f["name"]).stem)
                    if mp and mf and mp.group(1) == mf.group(1) and int(mf.group(2)) == int(mp.group(2)) + 1 \
                            and (p.get("start") is None or f.get("start") is None or _contiguous(p, f, 5.0)):
                        how = "numbered parts"
                    elif _contiguous(p, f):
                        how = "contiguous times"
            if how:
                f["_chained_by"] = p["_chained_by"] = how
                cur.append(f)
                continue
            chains.append(cur)
        cur = [f]
    if cur:
        chains.append(cur)
    return chains


def _recording(rid, chain):
    f0 = chain[0]
    dur = sum((f.get("duration_s") or 0.0) for f in chain)
    start = _parse_time(f0.get("start"))
    rec = {"id": rid, "kind": f0["kind"], "folder": f0["folder"], "files": [f["path"] for f in chain],
           "names": [f["name"] for f in chain], "duration_s": round(dur, 3), "start": f0.get("start"),
           "end": (start + _dt.timedelta(seconds=dur)).isoformat() if start else None,
           "chained_by": f0.get("_chained_by")}
    if f0["kind"] == "audio":
        rec.update(channels=f0.get("channels"), sample_rate_hz=f0.get("sample_rate_hz"), encoder=f0.get("encoder"))
    else:
        rec.update(camera_key=f0.get("camera_key"), setting_identity=f0.get("setting_identity"),
                   has_audio=f0.get("has_audio"), identity=f0.get("identity"),
                   consistent=all(f.get("setting_identity") == f0.get("setting_identity") for f in chain))
    return rec


def _overlap_s(a, b):
    sa, ea, sb, eb = (_parse_time(a.get("start")), _parse_time(a.get("end")),
                      _parse_time(b.get("start")), _parse_time(b.get("end")))
    if None in (sa, ea, sb, eb):
        return None
    return (min(ea, eb) - max(sa, sb)).total_seconds()


def _per_recording_pairs(vids, auds):
    """T29 item 10: [(video, audio)] when every video recording has exactly one sound recording (same count, in time
    order, each pair overlapping when times are known), else None."""
    if len(vids) < 2 or len(vids) != len(auds):
        return None
    key = lambda r: (r.get("start") or "", r["names"][0])   # noqa: E731
    pairs = list(zip(sorted(vids, key=key), sorted(auds, key=key)))
    for v, a in pairs:
        o = _overlap_s(v, a)
        if o is not None and o <= 0:
            return None
    return pairs


def group_sessions(recordings, per_recording=(), auto_per_recording=()) -> tuple[list[dict], list[dict]]:
    """Per folder: video + audio = clicker session(s); video only = checkerboard; audio only = audio_only.
    In a clicker folder each video recording is paired with the sound recording(s) that overlap it in time.
    T29 item 10: in a folder of `per_recording` (the rig's sync.mode, files not chained) or of `auto_per_recording`
    (a generic rig whose files have gaps), video k + sound k form ONE clicker session synced pair by pair
    (`sync_mode: per_recording`). Returns (sessions, notes) where notes are plain-language remarks for the checklist."""
    by_folder, sessions, notes = {}, [], []
    for r in recordings:
        by_folder.setdefault(r["folder"], []).append(r)
    for folder, recs in sorted(by_folder.items()):
        vids = [r for r in recs if r["kind"] == "video"]
        auds = [r for r in recs if r["kind"] == "audio"]
        base = {"folder": folder, "excluded": False}
        pairs = _per_recording_pairs(vids, auds) if folder in per_recording or folder in auto_per_recording else None
        if pairs:
            sessions.append({**base, "kind": "clicker", "videos": [v["id"] for v, _ in pairs], "audio": [a["id"] for _, a in pairs],
                             "pairing": "per recording: each video file with the recorder file made at the same time",
                             "sync_mode": "per_recording"})
            continue
        if folder in per_recording and vids and auds:
            notes.append({"kind": "pairing_guess", "folder": folder, "video": vids[0]["id"], "audio": [a["id"] for a in auds],
                          "how": "per-recording sync needs one recorder file per video file; the files were paired by time"})
        if vids and not auds:
            sessions.append({**base, "kind": "checkerboard", "videos": [v["id"] for v in vids], "audio": []})
        elif auds and not vids:
            sessions.append({**base, "kind": "audio_only", "videos": [], "audio": [a["id"] for a in auds]})
            notes.append({"kind": "audio_only", "folder": folder, "audio": [a["id"] for a in auds]})
        else:
            used = set()
            for v in vids:
                ov = [(a, _overlap_s(v, a)) for a in auds]
                # a real overlap, not a few seconds at an edge (recorder clocks drift by minutes)
                hit = [a for a, o in sorted(ov, key=lambda t: -(t[1] or -1e18))
                       if o is not None and o > min(30.0, 0.25 * min(v["duration_s"] or 0, a["duration_s"] or 0)) and o > 0]
                how = "times overlap"
                if not hit:
                    if len(auds) == 1:
                        hit, how = auds, "only sound file in the folder"
                    elif all(o is None for _, o in ov):
                        hit, how = auds[:1], "no times available; first sound file"
                    else:
                        best = min(ov, key=lambda t: abs(t[1]) if t[1] is not None else float("inf"))[0]
                        hit, how = [best], "closest in time (clocks may disagree)"
                    notes.append({"kind": "pairing_guess", "folder": folder, "video": v["id"],
                                  "audio": [a["id"] for a in hit], "how": how})
                for a in hit:
                    used.add(a["id"])
                    sessions.append({**base, "kind": "clicker", "videos": [v["id"]], "audio": [a["id"]],
                                     "pairing": how})
            for a in auds:
                if a["id"] not in used:
                    notes.append({"kind": "unused_audio", "folder": folder, "audio": [a["id"]]})
    # stable ids
    counts = {}
    for s in sessions:
        stem = slug(Path(s["folder"]).name, 40) or "folder"
        parent = slug(Path(s["folder"]).parent.name, 30)
        sid = f"{parent}__{stem}" if parent else stem
        n = counts.get(sid, 0)
        counts[sid] = n + 1
        s["id"] = sid if n == 0 else f"{sid}_{n + 1}"
    return sessions, notes


def _unique_recording_ids(recordings):
    """T28/I14: recording ids are unique. A name shared by several recordings (take.mov + take.wav in one folder,
    or the same folder names under two input roots) gets the media type, then a short hash of its ordered files;
    the shared name is kept as `legacy_id`, so an answer saved under it is never applied to the wrong recording.
    Ids that were unique stay as they were (existing campaigns keep their answers)."""
    groups = {}
    for r in recordings:
        groups.setdefault(r["id"], []).append(r)
    for base, rs in groups.items():
        if len(rs) == 1:
            continue
        kinds = [r["kind"] for r in rs]
        for r in rs:
            r["legacy_id"] = base
            r["id"] = f"{base}__{r['kind']}" if kinds.count(r["kind"]) == 1 else \
                f"{base}__{r['kind']}_{hash_obj(r['files'])[:8]}"


def discover(paths, exclude=(), identify=None, workers=8, on_progress=None, per_recording=None) -> Inventory:
    """Find every file under `paths` (any extension), classify it with ffprobe, link multi-file
    recordings and group folders into sessions. Read-only: writes nothing.
    `per_recording(file_record)` (T29 item 10) -> True (the camera's rig declares sync.mode per_recording: the folder's
    files are not chained, each video with its own recorder file), "auto" (a generic rig without a mode: a folder whose
    files stay separate recordings is synced pair by pair), or False."""
    paths = [str(Path(p).expanduser().resolve()) for p in paths]
    listing, missing = walk_inputs(paths, exclude)
    _emit(on_progress, "S0_discover", f"Reading {len(listing)} files", 0.0)
    recs = [None] * len(listing)
    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, workers)) as ex:
        futs = {ex.submit(classify_file, p, identify): i for i, (p, _) in enumerate(listing)}
        for n, fut in enumerate(concurrent.futures.as_completed(futs)):
            i = futs[fut]
            try:
                recs[i] = fut.result()
            except Exception as e:  # one strange file never stops discovery
                p = listing[i][0]
                recs[i] = {"path": p, "name": os.path.basename(p), "folder": os.path.dirname(p), "kind": "skipped",
                           "reason": "could not be read", "detail": f"{type(e).__name__}: {e}"}
            _emit(on_progress, "S0_discover", f"Read {n + 1} of {len(listing)} files", (n + 1) / max(1, len(listing)))
    for r, (_, root) in zip(recs, listing):
        r["input_root"] = root
    media = [r for r in recs if r["kind"] in ("video", "audio")]
    folders = {}
    for r in media:
        folders.setdefault((r["folder"], r["kind"]), []).append(r)
    flags = {r["folder"]: per_recording(r) for r in media if r["kind"] == "video"} if per_recording else {}
    declared = {f for f, v in flags.items() if v is True}
    auto = {f for f, v in flags.items() if v == "auto"}
    recordings = []
    for (folder, kind), fs in sorted(folders.items()):
        chains = [[f] for f in sorted(fs, key=lambda f: (f.get("start") or "", f["name"]))] if folder in declared else chain_recordings(fs)
        for chain in chains:
            stem = Path(chain[0]["name"]).stem
            rid = f"{slug(Path(folder).parent.name, 20)}__{slug(Path(folder).name, 30)}__{slug(stem, 30)}"
            recordings.append(_recording(rid, chain))
    _unique_recording_ids(recordings)
    sessions, notes = group_sessions(recordings, per_recording=declared, auto_per_recording=auto)
    for r in recs:
        r.pop("_chained_by", None)
    inv = Inventory(schema=INVENTORY_SCHEMA, created=now(), inputs=paths, missing_inputs=missing,
                    files=recs, recordings=recordings, sessions=sessions, notes=notes)
    cams = {}
    for r in recordings:
        if r["kind"] == "video":
            cams.setdefault(r["camera_key"], []).append(r["id"])
    inv["cameras"] = cams
    inv["used"] = [r["path"] for r in media]                       # T22 report contract
    inv["skipped"] = [{"path": r["path"], "reason": r["reason"]} for r in recs if r["kind"] == "skipped"]
    inv["counts"] = {"files": len(recs), "video_files": sum(r["kind"] == "video" for r in recs),
                     "audio_files": sum(r["kind"] == "audio" for r in recs),
                     "skipped_files": sum(r["kind"] == "skipped" for r in recs),
                     "recordings": len(recordings), "sessions": len(sessions)}
    return inv


# ====================================================================== hooks (other tasks' code)

def _load_module(name, file):
    if not (TOOLS / file).is_file():
        raise HookUnavailable(f"tools/{file}")
    return __import__(name)


class Hooks:
    """Calls into the other tasks' code. Signatures are fixed here; see docs/calibrate_rig_driver.md.
    Each method raises HookUnavailable while its implementing file does not exist (marked STUB)."""

    def __init__(self, campaign):
        self.c = campaign

    # --- T21: identity + generic prepare
    def identify(self, path):
        return _media_identity().identify(path)

    def prepare(self, plan_path, sessions, mode, on_progress=None, stage=None):
        """T21 tools/run_calibrate_prepare_generic.jl PLAN.json (mode light|full), one job for all sessions.
        Returns {session_dir: prepare_generic_manifest.json dict}."""
        script = TOOLS / "run_calibrate_prepare_generic.jl"
        if not script.is_file():  # STUB until T21's runner lands
            raise HookUnavailable("tools/run_calibrate_prepare_generic.jl")
        timeout = 1800 + 900 * len(sessions) if mode == "light" else 3600 + 1800 * len(sessions)
        self.c.run_job(f"prepare_{mode}", julia_cmd(script, plan_path), timeout_s=timeout, on_progress=on_progress,
                       stage=stage or ("S3_prepare" if mode == "full" else "precheck"))
        return {s["session_dir"]: read_json(Path(s["session_dir"]) / "prepare_generic_manifest.json",
                                            {"status": "failed", "message": "The preparation wrote no result."})
                for s in sessions}

    # --- T22: pre-check, coverage gate, final report
    def run_precheck(self, out_dir, checkerboard, sessions, pattern, thresholds, workers, on_progress, expected=None,
                     scan_step=None):
        """T22 run_precheck, in its OWN process (its board engine forks; forking from a threaded server can deadlock).
        scan_step (T30): the dense board scan (Campaign.board_scan_step()); None = the 3 frames/s sampling."""
        _load_module("calibrate_rig_reports", "calibrate_rig_reports.py")  # HookUnavailable until T22 lands
        return self.c.call_in_process("calibrate_rig_reports", "run_precheck",
                                      dict(out_dir=str(out_dir), checkerboard=checkerboard, sessions=sessions,
                                           pattern=pattern, thresholds=thresholds, workers=workers, expected=expected,
                                           **({"scan_step": scan_step} if scan_step else {})),
                                      name="precheck_report", stage="precheck", on_progress=on_progress,
                                      progress_kw="on_progress", timeout_s=4 * 3600)

    def clicker_coverage_verdict(self, rows, width, height, thresholds):
        mod = _load_module("calibrate_rig_reports", "calibrate_rig_reports.py")
        return mod.clicker_coverage_verdict(rows, width, height, thresholds)

    def final_report(self, out_dir, spec):
        """T22 build_final_report, in its own process (matplotlib, any forking stays out of the caller)."""
        _load_module("calibrate_rig_reports", "calibrate_rig_reports.py")
        return self.c.call_in_process("calibrate_rig_reports", "build_final_report",
                                      dict(out_dir=str(out_dir), spec=spec), name="final_report", stage="S9_report",
                                      timeout_s=3600, lightweight=True)

    # --- S2: checkerboard intrinsics + image circle (existing tools)
    def intrinsics(self, group, out_root, pattern, on_progress=None):
        """Runs tools/checkerboard_intrinsics.py run on the group's clips, then the image-circle detection.
        Returns {run_dir, intrinsics_json, image_circle (summary or None)}."""
        out_root = Path(out_root)
        out_root.mkdir(parents=True, exist_ok=True)
        clips = out_root / "clips.csv"
        ident = group["identity"]
        gp = ((ident.get("camera_identity") or {}).get("gpmf")) or {}
        eis = group["eis_mode"]
        with clips.open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=["path", "device", "session", "duration_s", "ZFOV", "CASN", "LINF", "EISA"])
            w.writeheader()
            for v in group["files"]:
                w.writerow({"path": v["path"], "device": group["rig_id"], "session": slug(Path(v["path"]).parent.name),
                            "duration_s": v.get("duration_s") or "", "ZFOV": gp.get("ZFOV") or "",
                            "CASN": gp.get("CASN") or "", "LINF": gp.get("LINF") or "", "EISA": eis})
        cmd = py_cmd(TOOLS / "checkerboard_intrinsics.py") + ["run", "--device", group["rig_id"],
               "--eis-mode", eis, "--clips", str(clips), "--out", str(out_root),
               "--workers", str(self.c.workers())]
        if pattern:
            cmd += ["--pattern", pattern]
        if self.c.board_scan_step():             # T30: dense scan + coverage picker
            cmd += ["--scan", "--scan-step", str(self.c.board_scan_step())]
        cmd += self.c.board_options(group["rig_id"])     # T29 phase 2: lens-family rule and view cap (non-presets only)
        if group["rig_id"] not in D3_PRESET_RIGS and ident.get("camera_identity"):
            # T29/I06: the board result carries the clips' real identity with the rig's camera name (canonical camera key);
            # the GoPro + D3 presets keep the earlier block, so their lens files stay byte-identical
            cid = dict(ident["camera_identity"])
            cid["name"] = group.get("camera_name") or cid.get("name")
            atomic_write(out_root / "camera_identity.json", json.dumps(cid, indent=1, default=str))
            cmd += ["--camera-identity", str(out_root / "camera_identity.json")]
        self.c.run_job(f"intrinsics_{group['rig_id']}_{group['setting_id']}", cmd, timeout_s=4 * 3600,
                       on_progress=on_progress, stage="S2_intrinsics",
                       # T30: one BLAS thread per fit worker (the job launcher sets the core count: oversubscribed)
                       env={"CHECKERBOARD_WORKER_THREADS": "1"} if self.c.board_scan_step() else None)
        run_dir = out_root / group["rig_id"] / _intrinsics_slug(eis)
        if not (run_dir / "intrinsics.json").is_file():
            raise StageFailed("The lens measurement finished but wrote no result.", str(run_dir))
        circ_out = out_root / "image_circle.json"
        self.c.run_job(f"image_circle_{group['rig_id']}_{group['setting_id']}",
                       py_cmd(Path(__file__).resolve(), "_image-circle", run_dir, "--out", circ_out), timeout_s=1800, on_progress=on_progress, stage="S2_intrinsics",
                       lightweight=True)
        return {"run_dir": str(run_dir), "intrinsics_json": str(run_dir / "intrinsics.json"),
                "image_circle": read_json(circ_out)}

    # --- T16: AI pre-labels
    def prelabel(self, session_dir, choice, on_progress=None):
        """T16 tools/prelabel_runner.py run_prelabel(session_dir, choice, on_progress) ->
        {status: done|manual|skipped, harness, model, message}. STUB until T16 lands."""
        mod = _load_module("prelabel_runner", "prelabel_runner.py")
        return mod.run_prelabel(session_dir, choice, on_progress=on_progress)

    # --- T21 review UI (existing): ingest + seal
    def ingest(self, session_dir, reviewer):
        import clicker_session_v2
        return clicker_session_v2.ingest(session_dir, reviewer, python=python_exe())  # it adds -I; env sets UTF-8 below

    # --- T21: delay tables after sealing
    def delay_tables(self, session_dirs, on_progress=None):
        """pg_write_estimator_review(dir) for each sealed session (one Julia job; paths as ARGS)."""
        script = self.c.work_dir / "jobs" / "delay_tables.jl"
        atomic_write(script, DELAY_TABLES_SCRIPT)
        self.c.run_job("delay_tables", julia_cmd(script, REPO, *session_dirs), timeout_s=3600, on_progress=on_progress,
                       stage="S6_fit")
        missing = [d for d in session_dirs if not (Path(d) / "estimator_review.csv").is_file()]
        if missing:
            raise StageFailed("The delay tables of some reviewed sessions were not written.", ", ".join(missing))

    # --- T17: fit, acceptance, install
    def fit_install(self, config_path, name, stage, on_progress=None):
        script = TOOLS / "run_clicker_fit_install_v2.jl"
        if not script.is_file():  # STUB until T17's runner lands
            raise HookUnavailable("tools/run_clicker_fit_install_v2.jl")
        cfg = read_json(config_path)
        try:
            self.c.run_job(name, julia_cmd(script, config_path), timeout_s=4 * 3600, on_progress=on_progress,
                           stage=stage, env={"CLICKER_REGISTRY_V2": cfg["registry"]} if cfg.get("registry") else None)
        finally:
            log = read_json(Path(cfg["out_dir"]) / "fit_install_log.json")
        return log or {}

    def fit_install_many(self, config_paths, name, stage, on_progress=None):
        """Several CONFIGs in ONE Julia process (T17's runner takes several; Julia starts and compiles once).
        Returns {config_path: (log, problem)}: problem is None when that CONFIG's stages ran, else a StageFailed."""
        script = TOOLS / "run_clicker_fit_install_v2.jl"
        if not script.is_file():
            raise HookUnavailable("tools/run_clicker_fit_install_v2.jl")
        cfgs = {str(p): read_json(p) for p in config_paths}
        for c in cfgs.values():                  # a log left by an earlier run must not be read as this run's
            Path(c["out_dir"], "fit_install_log.json").unlink(missing_ok=True)
        reg = next((c["registry"] for c in cfgs.values() if c.get("registry")), None)
        err = None
        try:
            self.c.run_job(name, julia_cmd(script, *cfgs), timeout_s=4 * 3600 * max(1, len(cfgs)), on_progress=on_progress,
                           stage=stage, env={"CLICKER_REGISTRY_V2": reg} if reg else None)
        except StageFailed as e:                 # exit 1 when any CONFIG failed: each log says which
            err = e
        out = {}
        for p, c in cfgs.items():
            log = read_json(Path(c["out_dir"]) / "fit_install_log.json") or {}
            out[p] = (log, None if log.get("status") == "done" else
                      (err or StageFailed("A calculation step wrote no result.", str(c["out_dir"]))))
        return out

    # --- T23 / existing runner: smoke run
    def smoke(self, rig_path, rig, folder, res_dir, profile_path, on_progress=None):
        """S8 for one rig (see smoke_many)."""
        problem = self.smoke_many([(rig_path, rig, folder, res_dir, profile_path)], on_progress)[str(Path(res_dir))]
        if problem:
            raise problem
        return {"res_dir": str(res_dir)}

    def smoke_many(self, runs, on_progress=None):
        """S8 test runs [(rig_path, rig, folder, res_dir, profile_path)] in ONE Julia process. The generated script
        holds no paths: each run's smoke_config.json is an argument. Returns {res_dir: None | StageFailed}."""
        paths = []
        for rig_path, rig, folder, res_dir, profile_path in runs:
            res_dir = Path(res_dir)
            res_dir.mkdir(parents=True, exist_ok=True)
            c = rig.get("sound_speed_m_s") or self.c.options.get("sound_speed_m_s") or 1530.0
            dev = rig.get("device") or (rig["rig_id"][-1] if rig["rig_id"].startswith("gopro_d3_") else None)
            cfg = {"repo": _fwd(REPO), "folder": _fwd(folder), "rig_path": _fwd(rig_path), "res_dir": _fwd(res_dir),
                   "c_m_s": float(c), "device": dev, "profile_path": _fwd(profile_path) if profile_path else None,
                   "registry": _fwd(self.c.options["registry"]) if self.c.options.get("registry") else None}
            write_json(res_dir / "smoke_config.json", cfg)
            Path(res_dir, "smoke_status.json").unlink(missing_ok=True)
            atomic_write(res_dir / "smoke_run.jl", SMOKE_SCRIPT)
            paths.append(res_dir)
        err = None
        try:
            self.c.run_job("smoke_" + "_".join(r[1]["rig_id"] for r in runs)[:60],
                           julia_cmd(paths[0] / "smoke_run.jl", *[d / "smoke_config.json" for d in paths]),
                           timeout_s=3 * 3600 * len(paths), on_progress=on_progress, stage="S8_smoke")
        except StageFailed as e:
            err = e
        out = {}
        for d in paths:
            st = read_json(d / "smoke_status.json") or {}
            out[str(d)] = None if st.get("status") == "done" else \
                StageFailed(st.get("message") or (err.message if err else "The test run wrote no result."),
                            err.detail if err else str(d))
        return out


    # --- T26: multitdoa runner + dolphin spot check
    def spotcheck_many(self, runs, on_progress=None):
        """S8 spot check [(rig_path, rig, folder, res_dir, profile_path)]: the calibrated multitdoa runner in ONE Julia
        process (audio detection in blocks, no video work), then the pictures. Returns {res_dir: None | StageFailed}."""
        o = {k: self.c.options.get(k, DEFAULT_OPTIONS[k]) for k in ("smoke_method", "smoke_n", "smoke_force")}
        paths = []
        for rig_path, rig, folder, res_dir, profile_path in runs:
            res_dir = Path(res_dir)
            res_dir.mkdir(parents=True, exist_ok=True)
            c = rig.get("sound_speed_m_s") or self.c.options.get("sound_speed_m_s") or 1530.0
            cfg = {"repo": _fwd(REPO), "folder": _fwd(folder), "rig_path": _fwd(rig_path), "res_dir": _fwd(res_dir),
                   "c_m_s": float(c), "profile_path": _fwd(profile_path) if profile_path else None,
                   "method": o["smoke_method"], "force": bool(o["smoke_force"]),
                   "registry": _fwd(self.c.options["registry"]) if self.c.options.get("registry") else None}
            write_json(res_dir / "spotcheck_config.json", cfg)
            Path(res_dir, "spotcheck_status.json").unlink(missing_ok=True)
            atomic_write(res_dir / "spotcheck_run.jl", SPOTCHECK_SCRIPT)
            paths.append(res_dir)
        err = None
        try:
            self.c.run_job("spotcheck_" + "_".join(r[1]["rig_id"] for r in runs)[:60],
                           julia_cmd(paths[0] / "spotcheck_run.jl", *[d / "spotcheck_config.json" for d in paths]),
                           timeout_s=3 * 3600 * len(paths), on_progress=on_progress, stage="S8_smoke")
        except StageFailed as e:
            err = e
        out = {}
        for d in paths:
            st = read_json(d / "spotcheck_status.json") or {}
            if st.get("status") != "done":
                out[str(d)] = StageFailed(st.get("message") or (err.message if err else "The test run wrote no result."),
                                          err.detail if err else str(d))
                continue
            try:
                self.c.call_in_process("calibrate_rig_spotcheck", "spotcheck",
                                       {"res_dir": st["results_dir"], "method": o["smoke_method"], "n": int(o["smoke_n"]),
                                        "out": str(d / "spotcheck")},
                                       name="spotcheck_pictures", stage="S8_smoke", on_progress=on_progress,
                                       progress_kw="on_progress", lightweight=True)
                out[str(d)] = None
            except StageFailed as e:
                out[str(d)] = e
        return out


DELAY_TABLES_SCRIPT = """# generated by tools/calibrate_rig.py (S6): delay tables of sealed sessions.
# ARGS[1] = the repository, ARGS[2:end] = session dirs (no paths in this code)
include(joinpath(ARGS[1], "src", "clicker_calibration", "ClickerCalibration.jl"))
for d in ARGS[2:end]
    ClickerCalibration.pg_write_estimator_review(d)
    println("delay tables written: ", d)
end
"""

SMOKE_SCRIPT = """# generated by tools/calibrate_rig.py (S8 smoke runs); all paths come from the JSON files in ARGS
# (one per run, run one after the other in this process); each run writes <res_dir>/smoke_status.json
import JSON
const REPO = JSON.parsefile(ARGS[1])["repo"]
cd(joinpath(REPO, "src")) do
    include(joinpath(pwd(), "run_example.jl"))
end
include(joinpath(REPO, "src", "run_example_2.jl"))
function smoke_one(CFG)
    prof = CFG["profile_path"] === nothing ? :auto : CFG["profile_path"]
    if isdefined(Main, :run_contiguous_folders_calibrated_2_1)
        # no overlay video: the final report draws the sounds on frames of the joined source video itself, and
        # encoding the overlay took about as long as the recording
        Base.invokelatest(run_contiguous_folders_calibrated_2_1, CFG["folder"], CFG["rig_path"]; res_dir=CFG["res_dir"],
                          c_m_s=CFG["c_m_s"], calibration_path=prof, registry_location=get(CFG, "registry", nothing),
                          flag_overlayvideo=false)
    elseif CFG["device"] !== nothing
        Base.invokelatest(run_contiguous_folders_calibrated, CFG["folder"], Symbol(CFG["device"]); res_dir=CFG["res_dir"],
                          c_m_s=CFG["c_m_s"], calibration_path=prof)
    else
        error("The test run for this kind of rig is not installed yet (run_contiguous_folders_calibrated_2_1).")
    end
end
failed = false
for path in ARGS
    CFG = JSON.parsefile(path)
    status = try
        smoke_one(CFG)
        Dict("status" => "done")
    catch err
        global failed = true
        Base.showerror(stderr, err, catch_backtrace()); println(stderr)
        Dict("status" => "failed", "message" => "The test run stopped with an error: " * first(sprint(showerror, err), 300))
    end
    open(joinpath(CFG["res_dir"], "smoke_status.json"), "w") do io; JSON.print(io, status); end
end
exit(failed ? 1 : 0)
"""


SPOTCHECK_SCRIPT = """# generated by tools/calibrate_rig.py (S8 spot check); all paths come from the JSON files in ARGS
# (one per run); each run writes <res_dir>/spotcheck_status.json
import JSON
const REPO = JSON.parsefile(ARGS[1])["repo"]
cd(joinpath(REPO, "src"))
include(joinpath(REPO, "src", "run_example.jl"))
cd(REPO)
include(joinpath(REPO, "src", "run_multitdoa_2.jl"))
function spotcheck_one(CFG)
    registry = get(CFG, "registry", nothing)
    set_rig_calibration!(CFG["rig_path"]; calibration_path=CFG["profile_path"] === nothing ? :auto : CFG["profile_path"],
        recording=CFG["folder"], c_m_s=CFG["c_m_s"], registry_location=registry, force=CFG["force"])
    try
        # blocks of 3 minutes: a few GB instead of the whole recording in memory
        r = run_contiguous_folders_multitdoa_2(CFG["folder"]; res_dir=CFG["res_dir"], methods=[CFG["method"]], chunk_s=180)
        # a run where some recorder files failed is partial (T28/I20): the gallery and S8 say so
        return Dict("results_dir" => r.res_dir2, "run_status" => r.calibration_used["status"],
            "failed_files" => collect(keys(get(r.calibration_used, "file_errors", Dict()))))
    finally
        clear_rig_calibration!()
    end
end
failed = false
for path in ARGS
    CFG = JSON.parsefile(path)
    status = try
        merge(Dict{String,Any}("status" => "done"), Base.invokelatest(spotcheck_one, CFG))
    catch err
        global failed = true
        Base.showerror(stderr, err, catch_backtrace()); println(stderr)
        message = err isa ErrorException ? err.msg : sprint(showerror, err)
        Dict("status" => "failed", "message" => "The test run stopped: " * first(message, 900))
    end
    open(joinpath(CFG["res_dir"], "spotcheck_status.json"), "w") do io; JSON.print(io, status); end
end
exit(failed ? 1 : 0)
"""


def _intrinsics_slug(eis):
    import checkerboard_intrinsics as ci  # noqa: E402 (heavy import only when S2 runs)
    return ci.slug(eis)


class SimulatedHooks(Hooks):
    """Fast fake implementations (options simulate=True): every stage writes small plausible files.
    For tests and for developing the app; never for a real calibration."""

    def prepare(self, plan_path, sessions, mode, on_progress=None, stage=None):
        out = {}
        for s in sessions:
            d = Path(s["session_dir"])
            d.mkdir(parents=True, exist_ok=True)
            old = read_json(d / "prepare_generic_manifest.json") or {}
            if old.get("status") == ("light_complete" if mode == "light" else "complete"):
                out[str(d)] = old            # T21's stage cache: nothing changes but the rough positions
                continue
            frames = [{"frame_id": f"f{i:03d}", "video": s["videos"][0], "frame": i * 30} for i in range(6)]
            with (d / "frames.csv").open("w", newline="", encoding="utf-8") as f:
                w = csv.DictWriter(f, fieldnames=list(frames[0]))
                w.writeheader()
                w.writerows(frames)
            ev = [{"event_id": i, "video": s["videos"][0], "frame": i * 30, "t_s": i * 0.5,
                   "rough_x": 100 + 400 * (i % 3), "rough_y": 80 + 300 * ((i // 3) % 3), "rough_status": "ok",
                   "gate_pass": "true", "screening": "likely_visible"} for i in range(60)]
            with (d / "precheck_events.csv").open("w", newline="", encoding="utf-8") as f:
                w = csv.DictWriter(f, fieldnames=list(ev[0]))
                w.writeheader()
                w.writerows(ev)
            (d / "events.csv").write_text("event_id\n" + "\n".join(str(i) for i in range(60)) + "\n", encoding="utf-8")
            write_json(d / "split.json", {"events_sha256": sha_file(d / "events.csv")})
            man = {"status": "light_complete" if mode == "light" else "complete", "message": "Simulated.",
                   "simulated": True, "width": 1280, "height": 720}
            write_json(d / "prepare_generic_manifest.json", man)
            out[str(d)] = man
        return out

    def run_precheck(self, out_dir, checkerboard, sessions, pattern, thresholds, workers, on_progress, expected=None,
                     scan_step=None):
        out_dir = Path(out_dir)
        settings = {}
        for g in checkerboard:
            settings[f"{g['rig_id']}/{g['setting_id']}"] = {"verdict": "sufficient", "missing": [], "instructions": [],
                                                           "board": {"verdict": "PASS"}}
        for sd in sessions:
            m = read_json(Path(sd) / "calibrate_rig_session.json", {})
            key = f"{m.get('rig_id')}/{m.get('setting_id')}"
            settings.setdefault(key, {"verdict": "marginal", "missing": ["no checkerboard for this setting"],
                                      "instructions": ["Record the checkerboard in this setting."]})
        verdict = {"schema": "calibrate_rig/precheck_verdict/1", "simulated": True, "settings": settings}
        write_json(out_dir / "verdict.json", verdict)
        atomic_write(out_dir / "report.html", "<!doctype html><title>Pre-check (simulated)</title><p>Simulated.</p>")
        return verdict

    def clicker_coverage_verdict(self, rows, width, height, thresholds):
        return {"status": "ok" if len(rows) >= 50 else "insufficient", "missing": [], "instructions": [],
                "n_events": len(rows)}

    def final_report(self, out_dir, spec):
        return write_minimal_report(out_dir, spec)

    def intrinsics(self, group, out_root, pattern, on_progress=None):
        run_dir = Path(out_root) / group["rig_id"] / slug(group["eis_mode"]).lower()
        write_json(run_dir / "intrinsics.json", {"simulated": True, "eis_mode": group["eis_mode"]})
        return {"run_dir": str(run_dir), "intrinsics_json": str(run_dir / "intrinsics.json"), "image_circle": None}

    def prelabel(self, session_dir, choice, on_progress=None):
        if choice == "off":
            return {"status": "skipped", "harness": None, "model": None, "message": "AI pre-marking is switched off."}
        return {"status": "manual", "harness": None, "model": None,
                "message": "Simulated: no AI was run; every frame is marked by hand."}

    def ingest(self, session_dir, reviewer):
        d = Path(session_dir)
        (d / "annotations.csv").write_text("frame_id,x,y\n", encoding="utf-8")
        receipt = {"schema": "clicker-human-confirmation-v1", "reviewer": reviewer, "created_utc": now(),
                   "annotations_sha256": sha_file(d / "annotations.csv"), "split_sha256": sha_file(d / "split.json"),
                   "simulated": True}
        write_json(d / "human_confirmation.json", receipt)
        return receipt

    def delay_tables(self, session_dirs, on_progress=None):
        for d in session_dirs:
            atomic_write(Path(d) / "estimator_review.csv", "event_id,frame_id,method,fs,split,d1,d2,d3\n")

    def fit_install(self, config_path, name, stage, on_progress=None):
        cfg = read_json(config_path)
        out = Path(cfg["out_dir"])
        stages = cfg.get("stages") or (["fit", "acceptance"] if cfg.get("install") is False else ["fit", "acceptance", "install"])
        if "fit" in stages:
            write_json(out / "fit" / "report.json", {"simulated": True})
        if "acceptance" in stages:
            write_json(out / "acceptance.json", {"status": "provisional", "simulated": True,
                                                 "reasons": ["Simulated run: nothing was measured."], "criteria": []})
        if "install" in stages:
            write_json(out / "install.json", {"status": "provisional", "simulated": True, "file": None,
                                              "dry_run": True, "message": "Simulated: nothing installed."})
        log = {"stages": {s: {"status": "done", "message": "Simulated."} for s in stages}}
        write_json(out / "fit_install_log.json", log)
        return log

    def smoke(self, rig_path, rig, folder, res_dir, profile_path, on_progress=None):
        Path(res_dir).mkdir(parents=True, exist_ok=True)
        write_json(Path(res_dir) / "smoke.json", {"simulated": True, "folder": folder})
        return {"res_dir": str(res_dir)}

    def smoke_many(self, runs, on_progress=None):
        out = {}
        for r in runs:
            try:
                self.smoke(*r, on_progress=on_progress)
                out[str(Path(r[3]))] = None
            except StageFailed as e:
                out[str(Path(r[3]))] = e
        return out

    def spotcheck_many(self, runs, on_progress=None):
        out = {}
        for r in runs:
            d = Path(r[3]) / "spotcheck"
            d.mkdir(parents=True, exist_ok=True)
            method = self.c.options.get("smoke_method", DEFAULT_OPTIONS["smoke_method"])
            picks = [{"id": f"{method}:{i}", "row": i, "in_picture": True, "image": None, "time_text": f"0:0{i}.0",
                      "reason": "simulated", "caption": "simulated"} for i in range(1, 4)]
            write_json(d / "spotcheck.json", {"schema": "calibrate_rig/spotcheck/1", "method": method, "picks": picks,
                                              "simulated": True, "warnings": [],
                                              "counts": {"good": 3, "good_in_picture": 3, "picks": 3, "picks_in_picture": 3}})
            atomic_write(d / "index.html", "<!doctype html><title>Simulated spot check</title><p>Simulated run.</p>")
            out[str(Path(r[3]))] = None
        return out

    def fit_install_many(self, config_paths, name, stage, on_progress=None):
        out = {}
        for p in config_paths:
            try:
                out[str(p)] = (self.fit_install(p, name, stage, on_progress), None)
            except StageFailed as e:
                out[str(p)] = (read_json(Path(read_json(p)["out_dir"]) / "fit_install_log.json", {}), e)
        return out


_STATUS_WORDS = {"pending": "Not started", "running": "Running", "needs_person": "Waiting for you", "done": "Done",
                 "failed": "Failed", "skipped": "Skipped"}


def write_minimal_report(out_dir, spec) -> dict:
    """Fallback final report (used until T22's build_final_report exists): inventory, stages, checklist."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    esc = html.escape
    rows = "".join(f"<tr><td>{esc(s['title'])}</td><td>{esc(s.get('status_text') or _STATUS_WORDS.get(s['status'], s['status']))}</td>"
                   f"<td>{esc(s.get('message') or '')}</td></tr>"
                   for s in spec.get("stages", []))
    items = "".join(f"<li class='{esc(i['level'])}'><b>{esc(i['level'])}</b> {esc(i['title'])}. "
                    f"{esc(i['detail'])} <i>Next: {esc(i['action'])}</i></li>" for i in spec.get("checklist", []))
    inv = spec.get("inventory_counts", {})
    page = f"""<!doctype html><html><head><meta charset="utf-8"><title>Calibration report</title>
<style>body{{font-family:sans-serif;max-width:60em;margin:2em auto;padding:0 1em}}td{{padding:.2em .6em;border-bottom:1px solid #ccc}}
.FAIL{{color:#a00}}.MISSING{{color:#a60}}.WARN{{color:#660}}.PASS{{color:#060}}</style></head><body>
<h1>Calibration report: {esc(spec.get('campaign', ''))}</h1>
<p>Made {esc(spec.get('created', ''))}. This is the short report; the full report with figures needs the report module.</p>
<h2>Recordings</h2><p>{inv.get('files', 0)} files: {inv.get('video_files', 0)} videos, {inv.get('audio_files', 0)} sound files,
{inv.get('skipped_files', 0)} skipped.</p>
<h2>Steps</h2><table>{rows}</table><h2>Checklist</h2><ul>{items}</ul></body></html>"""
    atomic_write(out_dir / "index.html", page)
    return {"index_html": str(out_dir / "index.html"), "minimal": True}


# ====================================================================== campaign

def _new_stage():
    return {"status": "pending", "started": None, "finished": None, "outputs": {}, "verdict": None,
            "message": "", "input_hash": None}


def _prelabel_choice(opt):
    if opt in (None, "", "default"):
        return "default"
    if opt == "off" or opt is False:
        return "off"
    if isinstance(opt, dict):
        return {k: opt.get(k) for k in ("harness", "model", "effort")}
    raise ValueError("prelabel must be 'default', 'off' or {harness, model, effort}")


class Campaign:
    """One calibration campaign in a work dir. Not thread-safe across processes except through the lock:
    precheck/advance/finish_review take an exclusive lock on <work_dir>/.lock."""

    def __init__(self, work_dir, state):
        self.work_dir = Path(work_dir)
        self.state = state
        self._inventory = None
        self.hooks = (SimulatedHooks if self.options.get("simulate") else Hooks)(self)

    # ---------------------------------------------------------------- basics
    @property
    def options(self):
        return self.state["options"]

    def workers(self) -> int:
        return int(self.options.get("workers") or default_workers())

    @property
    def paths(self):
        return self.state["paths"]

    def save(self):
        self.state["updated"] = now()
        write_json(self.work_dir / "state.json", self.state)

    def stage(self, sid):
        return self.state["stages"][sid]

    def inventory(self) -> Inventory | None:
        if self._inventory is None:
            data = read_json(self.work_dir / "inventory.json")
            self._inventory = Inventory(data) if data else None
        return self._inventory

    @contextlib.contextmanager
    def _locked(self):
        lock = campaign_lock(self.work_dir)
        if not lock.try_acquire():
            raise CampaignBusy(BUSY_MESSAGE)
        try:
            disk = read_json(self.work_dir / "state.json")
            if disk:
                self.state = disk
            yield
        finally:
            lock.release()

    def is_busy(self) -> bool:
        return campaign_busy(self.work_dir)

    def _recover_interrupted(self):
        """A stage left 'running' with no lock holder was interrupted (crash, reboot): mark it failed."""
        changed = False
        for sid in STAGES:
            st = self.stage(sid)
            if st["status"] == "running":
                st.update(status="failed", finished=now(), input_hash=None,
                          message="The program stopped while this step was running (the computer restarted or "
                                  "the window was closed). Press Continue to run it again.")
                changed = True
        pc = self.state.get("precheck") or {}
        if pc.get("status") == "running":
            pc.update(status="failed", message="The data check was interrupted. Run it again.")
            changed = True
        if changed:
            self.save()

    # ---------------------------------------------------------------- jobs
    def run_job(self, name, command, *, timeout_s, on_progress=None, stage=None, lightweight=False, env=None,
                progress_file=None, job_dir=None):
        """Run a long command through tools/run_calibrate_job.py (portable; receipt in
        <work>/jobs/<name>__<time>/result.json, failures appended to docs/error.log), from any thread.
        Progress: JSON lines {stage, message, fraction} in `progress_file` when given, else the log's last line.
        Raises StageFailed with a plain message on failure."""
        stamp = _dt.datetime.now().strftime("%Y%m%dT%H%M%S%f")
        job_dir = Path(job_dir) if job_dir else self.work_dir / "jobs" / f"{slug(name, 70)}__{stamp}"
        job_dir.parent.mkdir(parents=True, exist_ok=True)
        box = {}

        def target():
            try:
                box["receipt"] = rcj.run_job(command, job_dir, timeout_s=timeout_s, serialize=not lightweight,
                                             error_log=REPO / "docs" / "error.log",
                                             env={"CHECKERBOARD_FRAME_CACHE": str(self.work_dir / "cache" / "board_frames"),
                                                  **os.environ,
                                                  "CHECKERBOARD_ISOLATED_DETECTION":
                                                      "1" if self.options.get("isolated_board_detection", True) else "0",
                                                  **(env or {})})
            except BaseException as e:  # noqa: BLE001  (reported through the receipt below)
                box["error"] = e

        t = threading.Thread(target=target, name=f"job-{name}", daemon=True)
        t.start()
        last, pos = None, 0
        while t.is_alive():
            t.join(1.0)
            if progress_file is not None:
                pos, ev = _read_progress_lines(progress_file, pos)
                ev = [e for e in ev if not _is_noise(str(e.get("message", "")))]
                if ev:
                    p = ev[-1]
                    _emit(on_progress, p.get("stage") or stage or name, str(p.get("message", ""))[:200], p.get("fraction"))
                continue
            line = _last_line(job_dir / "process.log")
            if line and line != last:
                last = line
                _emit(on_progress, stage or name, line[:200], None)
        if "error" in box:
            raise StageFailed("A calculation step could not be started. The details were saved for the maintainer.",
                              f"job {job_dir}: {type(box['error']).__name__}: {box['error']}")
        receipt = box.get("receipt") or read_json(job_dir / "result.json", {})
        self.state.setdefault("jobs", []).append({"name": name, "job_dir": str(job_dir),
                                                  "status": receipt.get("status"), "finished": now()})
        if receipt.get("status") != "complete":
            raise StageFailed("A calculation step stopped with an error. The details were saved for the maintainer.",
                              f"job {job_dir}: {receipt.get('exception') or 'no receipt'}; log {job_dir / 'process.log'}")
        return receipt

    def call_in_process(self, module, func, kwargs, *, name, stage, on_progress=None, progress_kw=None,
                        timeout_s=3600, lightweight=False):
        """Call tools/<module>.<func>(**kwargs) in a CHILD process (through the job runner) and return its
        JSON result. Used for code that forks or is heavy, so nothing forks inside the caller's process."""
        stamp = _dt.datetime.now().strftime("%Y%m%dT%H%M%S%f")
        job_dir = self.work_dir / "jobs" / f"{slug(name, 70)}__{stamp}"
        io_dir = self.work_dir / "jobs" / "io" / f"{slug(name, 70)}__{stamp}"
        io_dir.mkdir(parents=True, exist_ok=True)
        write_json(io_dir / "kwargs.json", kwargs)
        cmd = py_cmd(Path(__file__).resolve(), "_call", module, func,
                     "--kwargs", io_dir / "kwargs.json", "--out", io_dir / "result.json")
        if progress_kw:
            cmd += ["--progress", str(io_dir / "progress.jsonl"), "--progress-kw", progress_kw]
        try:
            self.run_job(name, cmd, timeout_s=timeout_s, on_progress=on_progress, stage=stage, lightweight=lightweight,
                         progress_file=(io_dir / "progress.jsonl") if progress_kw else None, job_dir=job_dir)
        except StageFailed as e:
            err = (read_json(io_dir / "result.json") or {}).get("error")
            raise StageFailed(e.message, (err or "") + " " + e.detail)
        return (read_json(io_dir / "result.json") or {}).get("result")

    # ---------------------------------------------------------------- rigs and overrides (app API)
    def rigs(self) -> dict:
        """{rig_id: rig dict} of the rigs this campaign uses."""
        out = {}
        for rid, meta in self.state["rigs"].items():
            out[rid] = json.loads(Path(meta["path"]).read_text(encoding="utf-8"))
        return out

    def set_rig(self, rig, source="user") -> dict:
        """Add or replace a rig (path, dict or preset id). Returns {rig_id, problems}; problems = plain messages."""
        rig = load_rig(rig)
        probs = check_rig(rig)
        if probs:
            return {"rig_id": rig.get("rig_id"), "problems": probs}
        path = self.work_dir / "rigs" / f"{rig['rig_id']}.json"
        old = self.state["rigs"].get(rig["rig_id"])
        old_core = None
        if old:
            old_core = old.get("core_sha256")
            if old_core is None and Path(old["path"]).is_file():
                old_core = rig_core_sha(read_json(old["path"]))
        write_json(path, rig)
        core = rig_core_sha(rig)
        # 'sha256' is the rig identity used by the stages before the fit (S1-S5). A change that only touches the
        # mount date or the remount flag keeps it, so prepared sessions and the person's review stay valid;
        # 'file_sha256' (the whole file) drives the fit, acceptance and install.
        keep = old is not None and old_core == core
        self.state["rigs"][rig["rig_id"]] = {"path": str(path), "sha256": old["sha256"] if keep else sha_file(path),
                                             "core_sha256": core, "file_sha256": sha_file(path),
                                             "source": old.get("source", source) if keep else source}
        self.save()
        return {"rig_id": rig["rig_id"], "problems": []}

    def set_mount(self, rig_id, mounted_on=None, remount_declared=None) -> dict:
        """'The camera or hydrophones were moved or re-mounted on <date>': changes only rig.mount.
        Prepared sessions and reviews are kept; only the fit, acceptance and install (S6 on) are redone.
        `mounted_on`: ISO date 'YYYY-MM-DD' (None keeps it). Returns {rig_id, problems}."""
        if rig_id not in self.state["rigs"]:
            return {"rig_id": rig_id, "problems": [f"There is no rig named {rig_id} in this calibration."]}
        rig = read_json(self.state["rigs"][rig_id]["path"])
        mount = dict(rig.get("mount") or {})
        if mounted_on is not None:
            try:
                _dt.date.fromisoformat(str(mounted_on))
            except ValueError:
                return {"rig_id": rig_id, "problems": ["Enter the date as year-month-day, for example 2026-11-20."]}
            mount["mounted_on"] = str(mounted_on)
            plan = self._plan_or_none()
            first = self._campaign_date(plan, rig_id) if plan and plan["clickers"] else None
            if first and (remount_declared or (remount_declared is None and mount.get("remount_declared"))) \
                    and str(mounted_on) > first:
                return {"rig_id": rig_id, "problems": [
                    f"The re-mount date ({mounted_on}) is after the clicker recordings ({first}). Enter the date the "
                    "camera or hydrophones were moved, before these recordings."]}
        if remount_declared is not None:
            mount["remount_declared"] = bool(remount_declared)
        rig["mount"] = mount
        return self.set_rig(rig, source=self.state["rigs"][rig_id].get("source", "user"))

    def _file_sha(self, rid):
        meta = self.state["rigs"][rid]
        return meta.get("file_sha256") or meta["sha256"]

    def assign_camera(self, camera_key, rig_id):
        """Say that every video of `camera_key` comes from rig `rig_id` (answers 'unknown camera')."""
        if rig_id not in self.state["rigs"]:
            raise ValueError(f"Unknown rig {rig_id}; add it first.")
        self.state["overrides"]["cameras"][camera_key] = rig_id
        self.save()

    def set_setting(self, recording_id, setting_id):
        """Pick the camera setting of one video recording by hand (answers 'which setting is this?')."""
        self.state["overrides"]["settings"][recording_id] = setting_id
        self.save()

    def set_sync(self, session_id, method, offset_s=None, events=None):
        """Sync for one clicker session: camera_audio | marked_event (events=[{t_video_s, t_rec_s}]) | offset."""
        if method not in ("camera_audio", "marked_event", "offset"):
            raise ValueError("method must be camera_audio, marked_event or offset")
        sync = {"method": method}
        if method == "offset":
            sync["offset_s"] = float(offset_s)
        if method == "marked_event":
            sync["events"] = list(events or [])
        self.state["overrides"]["sync"][session_id] = sync
        self.save()

    def exclude_session(self, session_id, excluded=True):
        ex = set(self.state["overrides"]["excluded_sessions"])
        (ex.add if excluded else ex.discard)(session_id)
        self.state["overrides"]["excluded_sessions"] = sorted(ex)
        self.save()

    def set_options(self, **opts):
        for k, v in opts.items():
            if k not in DEFAULT_OPTIONS:
                raise ValueError(f"unknown option {k}")
            if k == "prelabel":
                v = _prelabel_choice(v)
            if k == "smoke_mode" and v not in ("spotcheck", "full"):
                raise ValueError('smoke_mode must be "spotcheck" or "full"')
            self.options[k] = v
        self.hooks = (SimulatedHooks if self.options.get("simulate") else Hooks)(self)
        self.save()

    # ---------------------------------------------------------------- resolution (inventory + rigs -> plan)
    def _per_recording_flag(self):
        """T29 item 10: discovery's per-recording test for one video file: True when the rig of its camera declares
        sync.mode per_recording, "auto" for a generic rig (not a GoPro + D3 preset) without a mode, else False."""
        rigs = self.rigs()
        over = self.state["overrides"]["cameras"]

        def flag(rec):
            rig = rigs.get(over.get(rec.get("camera_key")) or "")
            if rig is None:
                hits = [r for r in rigs.values() if (r.get("camera") or {}).get("match")
                        and _camera_matches(r["camera"]["match"], rec.get("identity") or {})]
                hits = hits or [r for r in rigs.values() if (r.get("camera") or {}).get("match") == {}]
                rig = hits[0] if len(hits) == 1 else None
            if rig is None:
                return False
            mode = (rig.get("sync") or {}).get("mode")
            if mode == "per_recording":
                return True
            return "auto" if mode is None and rig.get("rig_id") not in D3_PRESET_RIGS else False
        return flag

    def _video_assignment(self, rec, rigs):
        """(rig_id | None, setting_id | None, problem message | None) for one video recording."""
        mi = _media_identity()
        ident = rec.get("identity") or {}
        key = rec["camera_key"]
        rid = self.state["overrides"]["cameras"].get(key)
        if rid is None:
            hits = [r for r, rig in rigs.items() if (rig.get("camera") or {}).get("match")
                    and _camera_matches(rig["camera"]["match"], ident)]
            if len(hits) == 1:
                rid = hits[0]
            elif len(hits) > 1:
                return None, None, "several rigs claim this camera"
            else:
                blanket = [r for r, rig in rigs.items() if not (rig.get("camera") or {}).get("match")]
                if len(blanket) == 1:
                    rid = blanket[0]
        if rid is None or rid not in rigs:
            return None, None, None
        sid = self.state["overrides"]["settings"].get(rec["id"])
        if sid:
            return rid, sid, None
        m = mi.match_rig({**ident, "camera_identity": ident.get("camera_identity")}, rigs[rid])
        cands = m.get("candidates") or []
        if len(cands) == 1:
            return rid, cands[0], None
        if rec.get("legacy_id") in self.state["overrides"]["settings"]:     # T28/I14: saved under an ambiguous name
            return rid, None, ("a camera setting was chosen earlier for a name that several recordings share; "
                               "choose the setting of this recording again")
        return rid, None, m.get("message") or "the recording mode matches no single setting"

    def resolve(self):
        """Combine the inventory with the rigs and the person's answers. Returns a plan dict:
        {videos: {rec_id: {rig_id, setting_id, problem}}, boards: [...], clickers: [...], items: [...]}"""
        inv = self.inventory()
        rigs = self.rigs()
        # auto-add matching presets
        presets = list_rig_presets()
        added = False
        for r in inv.recordings:
            if r["kind"] != "video" or r["camera_key"] in self.state["overrides"]["cameras"]:
                continue
            if any((rig.get("camera") or {}).get("match") and _camera_matches(rig["camera"]["match"], r.get("identity") or {})
                   for rig in rigs.values()):
                continue
            for pid, prig in presets.items():
                if pid not in rigs and _camera_matches(prig["camera"]["match"], r.get("identity") or {}):
                    self.set_rig(prig, source="preset")
                    rigs = self.rigs()
                    added = True
                    break
        if added:
            self.save()
        vids = {}
        for r in inv.recordings:
            if r["kind"] == "video":
                rid, sid, prob = self._video_assignment(r, rigs)
                vids[r["id"]] = {"rig_id": rid, "setting_id": sid, "problem": prob}
        excluded = set(self.state["overrides"]["excluded_sessions"])
        boards, clickers = {}, []
        for s in inv.sessions:
            if s["id"] in excluded or s["kind"] == "audio_only":
                continue
            if s["kind"] == "checkerboard":
                for vid in s["videos"]:
                    a = vids[vid]
                    if a["rig_id"] and a["setting_id"]:
                        rec = inv.recording(vid)
                        g = boards.setdefault((a["rig_id"], a["setting_id"]), {
                            "rig_id": a["rig_id"], "setting_id": a["setting_id"],
                            "setting_label": _setting_label(rigs[a["rig_id"]], a["setting_id"]),
                            "eis_mode": (rec.get("setting_identity") or {}).get("eis_mode") or a["setting_id"],
                            "identity": rec.get("identity") or {}, "videos": [], "files": [], "recordings": [],
                            "camera_name": (rigs[a["rig_id"]].get("camera") or {}).get("name")})
                        g["recordings"].append(vid)
                        g["videos"].extend(rec["files"])
                        for p in rec["files"]:
                            f = inv.file(p)
                            g["files"].append({"path": p, "duration_s": f.get("duration_s")})
            else:
                vid = s["videos"][0]
                a = vids[vid]
                rec = inv.recording(vid)
                aud = [inv.recording(x) for x in s["audio"]]
                per_rec = s.get("sync_mode") == "per_recording"
                # T29 item 10: a per-recording session holds every video file of the folder, each with its recorder file
                files = [p for x in s["videos"] for p in inv.recording(x)["files"]] if per_rec else rec["files"]
                sync = self.state["overrides"]["sync"].get(s["id"])
                if per_rec:
                    sync = {**(sync or {}), "mode": "per_recording"}
                clickers.append({"session_id": s["id"], "folder": s["folder"], "rig_id": a["rig_id"],
                                 "setting_id": a["setting_id"], "video_recording": vid, "videos": files,
                                 "audio_recordings": s["audio"], "audio": [p for x in aud for p in x["files"]],
                                 "audio_channels": aud[0].get("channels") if aud else None,
                                 "video_has_audio": rec.get("has_audio"), "start": rec.get("start"),
                                 "end": rec.get("end"), "width": (rec.get("setting_identity") or {}).get("width"),
                                 "height": (rec.get("setting_identity") or {}).get("height"),
                                 "sync": sync, "sync_mode": "per_recording" if per_rec else "continuous"})
        _label_clicker_groups(clickers)
        return {"videos": vids, "boards": [boards[k] for k in sorted(boards)], "clickers": clickers, "rigs": rigs}

    # ---------------------------------------------------------------- hashing
    def _stage_inputs(self, sid, plan, legacy=False):
        """The inputs whose hash decides whether stage `sid` is up to date. legacy=True: the pre-T28 form (no source
        fingerprints), used once to accept stages finished before T28 without redoing them."""
        st = self.state["stages"]
        fp = lambda s: (st[s].get("outputs") or {}).get("fingerprint")  # noqa: E731
        rig_shas = {k: v["sha256"] for k, v in sorted(self.state["rigs"].items())}
        boards = [{k: g[k] for k in ("rig_id", "setting_id", "videos")} for g in plan["boards"]] if plan else None
        clickers = [{k: c[k] for k in ("session_id", "rig_id", "setting_id", "videos", "audio", "sync", "group")}
                    for c in plan["clickers"]] if plan else None
        o = self.options
        base = {"driver": DRIVER_VERSION, "stage": sid}
        if sid == "S0_discover":
            # the rigs and the person's answers change S0's checklist (unknown camera, borrowed lens, ...);
            # rerunning S0 is cheap and its fingerprint only changes when the recordings or assignments do
            return {**base, "listing": listing_fingerprint(self.paths, [self.work_dir]), "rigs": rig_shas,
                    "overrides": self.state["overrides"], "borrow_lens": o.get("borrow_lens", True)}
        src = {} if legacy or not plan else {"sources": {
            "boards": [source_fingerprint(g["videos"]) for g in plan["boards"]],
            "clickers": [source_fingerprint(c["videos"] + c["audio"]) for c in plan["clickers"]]}}
        if sid == "S1_board_coverage":
            return {**base, "precheck": self._precheck_inputs(plan, legacy=legacy)}
        if sid == "S2_intrinsics":
            bopts = [self.board_options(g["rig_id"]) for g in plan["boards"]] if plan else []
            return {**base, "boards": boards, "rigs": rig_shas, "pattern": o.get("pattern"),
                    "isolated_board_detection": bool(o.get("isolated_board_detection", True)),
                    **({"board_options": bopts} if any(bopts) else {}),
                    **({"board_scan_step": self.board_scan_step()} if self.board_scan_step() else {}),
                    **({"sources": src["sources"]["boards"]} if src else {})}
        if sid == "S3_prepare":
            gates = {c["rig_id"]: self.gate_closure_s(c["rig_id"]) for c in (plan["clickers"] if plan else [])}
            gates = {k: v for k, v in sorted(gates.items()) if v is not None}
            return {**base, "clickers": clickers, "rigs": rig_shas, "S2": fp("S2_intrinsics"),
                    "thresholds": o.get("thresholds"), "layout": PREPARE_LAYOUT, **({"gate_closure_s": gates} if gates else {}),
                    **({"sources": src["sources"]["clickers"]} if src else {})}
        if sid == "S4_prelabel":
            return {**base, "S3": fp("S3_prepare"), "prelabel": o.get("prelabel"),
                    **({"review_scope": o.get("review_scope")} if o.get("review_scope") is not None else {})}
        if sid == "S5_review":
            return {**base, "S3": fp("S3_prepare"), "S4": fp("S4_prelabel")}
        if sid == "S6_fit":
            extra = self._merge_inputs_2()       # T30c: only when the merge options are used (earlier keys unchanged)
            return {**base, "S5": fp("S5_review"), "S2": fp("S2_intrinsics"),
                    "rigs": {k: self._file_sha(k) for k in sorted(self.state["rigs"])},
                    "prereg": o.get("fit_preregistration"), "S1": fp("S1_board_coverage"),
                    "borrow_lens": o.get("borrow_lens", True), **({"merge": extra} if extra else {})}
        if sid == "S7_install":
            return {**base, "S6": fp("S6_fit"), "registry": o.get("registry")}
        if sid == "S8_smoke":
            return {**base, "S7": fp("S7_install"), "smoke": o.get("smoke"),
                    **{k: o.get(k, DEFAULT_OPTIONS[k]) for k in ("smoke_mode", "smoke_method", "smoke_n", "smoke_force")}}
        if sid == "S9_report":
            # a person's ticks on the spot check change the report (hit rate)
            answers = [sha_file(a) for r in ((self.stage("S8_smoke")["outputs"] or {}).get("runs") or {}).values()
                       if r.get("spotcheck") for a in [Path(r["spotcheck"]) / "answers.json"] if a.is_file()]
            return {**base, "all": [fp(s) for s in STAGES[:-1]], "precheck": (self.state.get("precheck") or {}).get("input_hash"),
                    **({"answers": answers} if answers else {})}
        raise KeyError(sid)

    def _precheck_inputs(self, plan, legacy=False):
        boards = [{k: g[k] for k in ("rig_id", "setting_id", "videos")} for g in plan["boards"]]
        clickers = [{k: c[k] for k in ("session_id", "rig_id", "setting_id", "videos", "audio", "sync", "group")}
                    for c in plan["clickers"] if c["rig_id"] and c["setting_id"]]
        if not legacy:      # T28/I01: files replaced in place
            for b, g in zip(boards, plan["boards"]):
                b["sources"] = source_fingerprint(g["videos"])
            for c in clickers:
                c["sources"] = source_fingerprint(c["videos"] + c["audio"])
        gates = {c["rig_id"]: self.gate_closure_s(c["rig_id"]) for c in clickers}
        gates = {k: v for k, v in sorted(gates.items()) if v is not None}
        return {"boards": boards, "clickers": clickers, "pattern": self.options.get("pattern"), "layout": PREPARE_LAYOUT,
                "thresholds": self.options.get("thresholds"), **({"gate_closure_s": gates} if gates else {}),
                "rigs": {k: v["sha256"] for k, v in sorted(self.state["rigs"].items())},
                "simulate": bool(self.options.get("simulate")),
                **({"board_scan_step": self.board_scan_step()} if self.board_scan_step() else {})}

    def board_scan_step(self):
        """T30: the frame step of the dense board scan, or None for the earlier 3 frames/s sampling."""
        if self.options.get("board_scan", DEFAULT_OPTIONS["board_scan"]) != "dense":
            return None
        return max(1, int(self.options.get("board_scan_step") or DEFAULT_OPTIONS["board_scan_step"]))

    # ---------------------------------------------------------------- public: status
    def status(self) -> dict:
        """Snapshot for the app: stages with plain titles, the next step, whether a person is needed."""
        stages = []
        for sid in STAGES:
            st = self.stage(sid)
            stages.append({"id": sid, "title": STAGE_TITLES[sid], "status": st["status"], "message": st["message"],
                           "started": st["started"], "finished": st["finished"],
                           "level": (st.get("verdict") or {}).get("level")})
        nxt = next((s for s in stages if s["status"] not in ("done", "skipped")), None)
        inv = self.inventory()
        return {"schema": STATE_SCHEMA, "campaign": self.state["campaign"], "work_dir": str(self.work_dir),
                "paths": self.paths, "stages": stages, "next": nxt["id"] if nxt else None,
                "needs_person": any(s["status"] == "needs_person" for s in stages),
                "failed": any(s["status"] == "failed" for s in stages), "finished": nxt is None,
                "busy": self.is_busy(), "precheck": self.state.get("precheck"),
                "counts": inv["counts"] if inv else None, "rigs": sorted(self.state["rigs"]),
                "options": self.options}

    # ---------------------------------------------------------------- public: precheck
    def precheck(self, on_progress=None, force=False) -> dict:
        """'Check my data': discovery, preparation of the clicker sessions (kept for S3), then T22's PC1-PC3.
        Nothing is fitted or installed. Writes precheck/report.html + precheck/verdict.json.
        Returns the verdict dict (plus 'items', the plain-language checklist lines of the data check)."""
        with self._locked():
            return self._precheck(on_progress, force)

    def _precheck(self, on_progress, force):
        self._run_stage("S0_discover", on_progress)
        if self.stage("S0_discover")["status"] != "done":
            return {"settings": {}, "items": self.stage("S0_discover")["verdict"]["items"], "status": "failed"}
        plan = self.resolve()
        bad = self._fit_protocol_items(plan, "precheck")     # T29 (T28 leftover): also before "Check my data"
        if bad:
            self.state["precheck"] = {"status": "failed", "finished": now(), "items": bad, "message": bad[0]["title"]}
            self.save()
            self._write_checklist()
            return {"settings": {}, "items": bad, "status": "failed"}
        h = hash_obj(self._precheck_inputs(plan))
        pc = self.state.get("precheck") or {}
        if not force and pc.get("status") == "done" and not pc.get("sources_keyed") and \
                pc.get("input_hash") == hash_obj(self._precheck_inputs(plan, legacy=True)):
            pc.update(input_hash=h, sources_keyed=True)       # finished before T28: accepted, keyed by sources from now on
            self.save()
        if not force and pc.get("status") == "done" and pc.get("input_hash") == h and Path(pc.get("verdict_path", "")).is_file():
            v = read_json(pc["verdict_path"])
            v["items"] = pc.get("items", [])
            return v
        out_dir = self.work_dir / "precheck"
        pc = {"status": "running", "started": now(), "input_hash": None, "items": []}
        self.state["precheck"] = pc
        self.save()
        items = []
        try:
            light_dirs = []     # (the name is kept: these are now the fully prepared sessions S3 uses)
            ready = [c for c in plan["clickers"] if c["rig_id"] and c["setting_id"]]
            if ready:
                # a light preparation costs as much as the full one (both extract the frames), so the data check
                # prepares fully, in the session dirs of S3, which then only adds the lens to the rough positions
                _emit(on_progress, "precheck", "Preparing the clicker recordings", 0.05)
                specs = self._prepare_specs(ready, plan, mode="full", root=self.work_dir / "sessions")
                mans = self._prepare_cached(specs, "full", on_progress, stage="precheck")
                for s in specs:
                    m = mans.get(s["session_dir"], {})
                    if m.get("status") == "complete":
                        light_dirs.append(s["session_dir"])
                    else:
                        items.append(_prepare_item("precheck", s, m))
            groups = [{k: g[k] for k in ("rig_id", "setting_id", "setting_label", "videos")} for g in plan["boards"]]
            expected = sorted({(c["rig_id"], c["setting_id"]) for c in ready} | {(g["rig_id"], g["setting_id"]) for g in groups})
            expected = [{"rig_id": r, "setting_id": s, "setting_label": _setting_label(plan["rigs"][r], s)} for r, s in expected]
            _emit(on_progress, "precheck", "Checking the checkerboard and clicker coverage", 0.5)
            verdict = self.hooks.run_precheck(str(out_dir), groups, light_dirs, self.options.get("pattern"),
                                              self.options.get("thresholds"), self.workers(),
                                              lambda p: _emit(on_progress, "precheck", p.get("message", ""),
                                                              None if p.get("fraction") is None else 0.5 + 0.5 * p["fraction"]),
                                              expected=expected, scan_step=self.board_scan_step())
        except HookUnavailable as e:
            items.append(_unavailable_item("precheck", str(e)))
            pc.update(status="failed", finished=now(), items=items, message=items[-1]["title"])
            self.save()
            self._write_checklist()
            return {"settings": {}, "items": items, "status": "failed"}
        except StageFailed as e:
            items.append(item("precheck.failed", "precheck", "FAIL", "The data check stopped with an error",
                              e.message + (f" ({e.detail})" if e.detail else ""), _RETRY_ACTION))
            pc.update(status="failed", finished=now(), items=items, message=e.message)
            self.save()
            self._write_checklist()
            return {"settings": {}, "items": items, "status": "failed"}
        vpath = out_dir / "verdict.json"
        if not vpath.is_file():
            write_json(vpath, verdict)
        items += _precheck_items(verdict, plan)
        pc.update(status="done", finished=now(), input_hash=h, sources_keyed=True, verdict_path=str(vpath), pattern=verdict.get("pattern"),
                  report_path=str(out_dir / "report.html"), light_sessions=light_dirs, items=items,
                  fingerprint=sha_file(vpath))
        self.save()
        self._write_checklist()
        out = dict(verdict)
        out["items"] = items
        return out

    # ---------------------------------------------------------------- public: advance
    def advance(self, until=None, on_progress=None) -> dict:
        """Run the stages in order until one needs a person, one fails, or `until` (a stage id) is done.
        Done stages whose inputs did not change are skipped. Returns status()."""
        if until is not None and until not in STAGES:
            raise ValueError(f"until must be one of {STAGES}")
        with self._locked():
            for sid in STAGES:
                self._run_stage(sid, on_progress)
                st = self.stage(sid)["status"]
                if st in ("needs_person", "failed", "running"):
                    break
                if sid == until:
                    break
            self._write_checklist()
        return self.status()

    def _run_stage(self, sid, on_progress):
        st = self.stage(sid)
        plan = None if sid == "S0_discover" else self._plan_or_none()
        if sid != "S0_discover" and plan is None:
            return
        h = hash_obj(self._stage_inputs(sid, plan))
        if st["status"] in ("done", "skipped") and st.get("input_hash") == h and sid != "S5_review":
            return
        if st["status"] in ("done", "skipped") and sid in ("S1_board_coverage", "S2_intrinsics", "S3_prepare") \
                and not st.get("sources_keyed") and st.get("input_hash") == hash_obj(self._stage_inputs(sid, plan, legacy=True)):
            # finished before T28 (no source fingerprints yet): accepted as it is, from now on keyed by them
            st.update(input_hash=h, sources_keyed=True)
            self.save()
            return
        st.update(status="running", started=now(), finished=None, message="", input_hash=None,
                  runs=st.get("runs", 0) + 1)
        self.save()
        _emit(on_progress, sid, STAGE_TITLES[sid], 0.0)
        try:
            status, outputs, verdict, message = getattr(self, "_" + sid)(plan, on_progress)
        except HookUnavailable as e:
            status, outputs, message = "failed", {}, f"This step is not installed yet ({e})."
            verdict = {"level": "FAIL", "items": [_unavailable_item(sid, str(e))]}
        except StageFailed as e:
            status, outputs, message = "failed", {"error_detail": e.detail}, e.message
            verdict = {"level": "FAIL", "items": [item(f"{sid}.failed", sid, "FAIL", f"{STAGE_TITLES[sid]}: stopped with an error",
                                                       e.message, _RETRY_ACTION, detail_technical=e.detail)]}
        except Exception as e:  # unexpected: keep the campaign usable, log for the maintainer
            _log_error(sid, e, self.work_dir)
            status, outputs, message = "failed", {"error_detail": f"{type(e).__name__}: {e}"}, \
                "An unexpected error stopped this step. The details were saved for the maintainer."
            verdict = {"level": "FAIL", "items": [item(f"{sid}.failed", sid, "FAIL", f"{STAGE_TITLES[sid]}: unexpected error",
                                                       message, _RETRY_ACTION, detail_technical=f"{type(e).__name__}: {e}")]}
        if status in ("done", "skipped"):
            outputs.setdefault("fingerprint", hash_obj(outputs))
        st.update(status=status, finished=now(), outputs=outputs, verdict=verdict, message=message,
                  input_hash=h if status in ("done", "skipped") else None, sources_keyed=True)
        if status in ("done", "skipped", "needs_person"):
            # stages after this one are re-checked by their own input hashes; nothing to reset here
            pass
        self.save()
        _emit(on_progress, sid, message or STAGE_TITLES[sid], 1.0)

    def _plan_or_none(self):
        if self.stage("S0_discover")["status"] != "done" or self.inventory() is None:
            return None
        return self.resolve()

    # ---------------------------------------------------------------- stages
    def _S0_discover(self, plan, on_progress):
        for p in self.paths:
            if _is_within(self.work_dir, Path(p)):
                raise StageFailed("The work folder is inside one of your recording folders. Choose a work folder "
                                  "somewhere else: the program never writes into the recording folders.")
        inv = discover(self.paths, exclude=[self.work_dir], workers=self.workers(),
                       on_progress=on_progress, identify=self.hooks.identify, per_recording=self._per_recording_flag())
        write_json(self.work_dir / "inventory.json", inv)
        self._inventory = inv
        plan = self.resolve()
        items = _discovery_items(inv, plan, self)
        level = _worst(items)
        blocking = [i for i in items if i["level"] == "FAIL" or i.get("blocking")]
        if not inv.files:
            return "failed", {}, {"level": "FAIL", "items": items}, "No files were found."
        status = "needs_person" if any(i.get("blocking") and i["level"] != "FAIL" for i in items) else "done"
        if any(i["level"] == "FAIL" for i in blocking):
            status = "failed"
        outputs = {"inventory": str(self.work_dir / "inventory.json"), "counts": inv["counts"],
                   "fingerprint": hash_obj([inv["recordings"], inv["sessions"], plan["videos"]])}
        msg = (f"{inv['counts']['video_files']} videos and {inv['counts']['audio_files']} sound files found; "
               f"{len(plan['boards'])} checkerboard setting(s), {len(plan['clickers'])} clicker session(s).")
        return status, outputs, {"level": level, "items": items}, msg

    def _S1_board_coverage(self, plan, on_progress):
        v = self._precheck(on_progress, force=False)
        pc = self.state.get("precheck") or {}
        if pc.get("status") != "done":
            proto = [i for i in v.get("items", []) if i["id"].endswith(".fit_protocol")]
            return "failed", {}, {"level": "FAIL", "items": v.get("items", [])}, \
                proto[0]["detail"] if proto else "The data check could not run."
        items = v.get("items", [])
        return "done", {"verdict": pc["verdict_path"], "report": pc["report_path"], "fingerprint": pc["fingerprint"]}, \
            {"level": _worst(items), "items": items}, "Data check finished: see the coverage report."

    def _S2_intrinsics(self, plan, on_progress):
        items, runs = [], {}
        if not plan["boards"]:
            items.append(item("S2.no_boards", "S2_intrinsics", "MISSING", "No checkerboard recordings",
                              "The lens cannot be measured without a checkerboard video. An earlier lens "
                              "measurement of the same camera is used if one exists, and the result is marked provisional.",
                              "Record the checkerboard with the same camera and housing in every setting you use "
                              "(still in each corner and edge, plus one slow sweep across the whole picture)."))
            return "skipped", {"runs": {}}, {"level": "MISSING", "items": items}, "No checkerboard videos."
        for n, g in enumerate(plan["boards"]):
            key = f"{g['rig_id']}/{g['setting_id']}"
            ident = [g["videos"], self.options.get("pattern"), g["eis_mode"]] + \
                ([] if self.options.get("isolated_board_detection", True) else ["shared"]) + self.board_options(g["rig_id"]) + \
                (["scan", self.board_scan_step()] if self.board_scan_step() else [])
            fp_ = source_fingerprint(g["videos"])            # T28/I01: a board clip replaced in place is a new lens
            base_dir = self.work_dir / "intrinsics" / f"{slug(g['rig_id'])}__{slug(g['setting_id'])}__"
            root = _reuse_legacy_dir(Path(f"{base_dir}{hash_obj(ident + [fp_])[:10]}"), Path(f"{base_dir}{hash_obj(ident)[:10]}"),
                                     lambda d: (read_json(d / "calibrate_rig_intrinsics.json") or {}).get("sources") in (None, fp_))
            _emit(on_progress, "S2_intrinsics", f"Measuring the lens: {g['setting_label']}", n / len(plan["boards"]))
            done_marker = root / "calibrate_rig_intrinsics.json"
            res = read_json(done_marker)
            if res is None:
                try:
                    res = self.hooks.intrinsics(g, root, self._pattern(), on_progress)
                except StageFailed as e:
                    items.append(item(f"S2.{key}.failed", "S2_intrinsics", "FAIL",
                                      f"Lens measurement failed for {g['setting_label']}", e.message, _RETRY_ACTION,
                                      detail_technical=e.detail))
                    continue
                write_json(done_marker, {**res, "sources": fp_})
            elif res.get("sources") is None:
                write_json(done_marker, {**res, "sources": fp_})   # a pre-T28 result: from now on keyed by its sources
            runs[key] = res
            circ = res.get("image_circle") or {}
            extra = " A dark border (image circle) was found and will be respected." if circ.get("found") else ""
            items.append(item(f"S2.{key}", "S2_intrinsics", "PASS", f"Lens measured: {g['setting_label']}",
                              f"The lens model for {g['setting_label']} was calculated.{extra}",
                              "Nothing to do. You can look at the pictures in the final report."))
        status = "failed" if any(i["level"] == "FAIL" for i in items) and not runs else "done"
        return status, {"runs": runs, "fingerprint": hash_obj({k: sha_file(v["intrinsics_json"]) for k, v in runs.items()})}, \
            {"level": _worst(items), "items": items}, f"{len(runs)} lens measurement(s) ready."

    def _pattern(self):
        """The checkerboard size: the user's, else the one the data check found (probed once per calibration)."""
        return self.options.get("pattern") or (self.state.get("precheck") or {}).get("pattern")

    def _prepare_parallelism(self, n_sessions):
        """(sessions at the same time, ffmpeg frame tasks per session). Frame extraction (ffmpeg decodes, ~3 threads
        each) fills the CPU: on 12 threads two sessions at once took as long as one after the other and needed
        8.7 GiB instead of 5.5, so a second session starts only from 24 threads (and 6 GiB free per session)."""
        cores = self.workers()
        try:
            import psutil
            avail = psutil.virtual_memory().available / 2 ** 30
        except Exception:  # noqa: BLE001
            avail = 6.0
        tasks = max(1, min(n_sessions, cores // 12, int(avail // 6)))
        return tasks, max(2, cores // 2 // tasks)

    def _prepare_specs(self, clickers, plan, mode, root):
        """T21 specs. Sessions recorded together (same group label: different rigs, overlapping times; T30c: any
        settings) share ONE parent dir, <root>/<group>__<hash of the whole group>/<rig>/, because T21 writes the
        cross-rig matches there and the fit's event gate reads <session>/../cross_device_matches.csv.
        The lens prior only feeds T21's rough pre-review positions, so it is passed when available but is NOT
        part of the session identity: a new checkerboard (or borrow_lens) never forces a new review."""
        intr = (self.stage("S2_intrinsics").get("outputs") or {}).get("runs") or {}

        def lens_of(c):
            key = f"{c['rig_id']}/{c['setting_id']}"
            lens = (intr.get(key) or {}).get("intrinsics_json")
            if lens is None and self.options.get("borrow_lens", True):     # rough positions: same-setting lens
                donor = self._borrowable_lens(plan, intr, c["rig_id"], c["setting_id"])
                lens = (intr.get(donor) or {}).get("intrinsics_json") if donor else None
            return lens

        member_key, sources = {}, {}
        for c in clickers:
            member_key[c["session_id"]] = [c["rig_id"], c["videos"], c["audio"], c["sync"],
                                           self.state["rigs"][c["rig_id"]]["sha256"]]
            sources[c["session_id"]] = source_fingerprint(c["videos"] + c["audio"])
        group_dir = {}
        for g in sorted({c["group"] for c in clickers}):
            mem = [c for c in clickers if c["group"] == g]
            legacy = sorted((member_key[c["session_id"]] for c in mem), key=canonical)
            # T28/I01: the session identity also holds the setting and the source contents (a file replaced in place
            # or a changed setting gets a new folder; the earlier one and its review are kept)
            current = sorted((member_key[c["session_id"]] + [c["setting_id"], sources[c["session_id"]]] for c in mem), key=canonical)

            def legacy_ok(d, mem=mem):
                for c in mem:
                    rec = read_json(d / slug(c["rig_id"]) / "calibrate_rig_session.json") or {}
                    if rec.get("setting_id") not in (None, c["setting_id"]) or rec.get("sources") not in (None, sources[c["session_id"]]):
                        return False
                return True
            group_dir[g] = _reuse_legacy_dir(Path(root) / f"{g}__{hash_obj([current, mode, PREPARE_LAYOUT])[:10]}",
                                             Path(root) / f"{g}__{hash_obj([legacy, mode, PREPARE_LAYOUT])[:10]}", legacy_ok)
        specs = []
        for c in clickers:
            rig_path = self.state["rigs"][c["rig_id"]]["path"]
            lens = lens_of(c)
            sdir = group_dir[c["group"]] / slug(c["rig_id"])
            spec = {"session_dir": str(sdir), "session": c["group"], "mode": mode, "rig_path": rig_path,
                    "setting_id": c["setting_id"], "videos": c["videos"], "audio": c["audio"],
                    "_session_id": c["session_id"], "_rig_id": c["rig_id"], "_sources": sources[c["session_id"]]}
            if c.get("sync"):
                spec["sync"] = c["sync"]
            gcs = self.gate_closure_s(c["rig_id"])
            if gcs is not None:      # T29 phase 2: the gate's closure threshold as a time (preregistration_generic_v3)
                spec["gate_closure_s"] = gcs
            prior = _lens_prior_from_intrinsics(lens) if lens else None
            if prior is not None:
                spec["lens_prior"] = prior
            specs.append(spec)
        return specs

    def _prepare_cached(self, specs, mode, on_progress, stage="S3_prepare"):
        """Run T21's prepare for the specs whose session dir has no finished manifest (one job)."""
        ok_status = ("light_complete", "complete") if mode == "light" else ("complete",)
        # needs_sync / refused are answers about unchanged inputs (an answer makes a new session dir): not retried
        final = ok_status + ("needs_sync", "refused")
        status = {s["session_dir"]: (read_json(Path(s["session_dir"]) / "prepare_generic_manifest.json") or {}).get("status")
                  for s in specs}
        record = {s["session_dir"]: read_json(Path(s["session_dir"]) / "calibrate_rig_session.json", {}) for s in specs}
        # a finished session is prepared again only for a new lens prior (rough positions); T21's stage cache
        # then reuses every step and only rewrites the pre-check table
        todo = [s for s in specs if status[s["session_dir"]] not in final or
                (status[s["session_dir"]] in ok_status and record[s["session_dir"]].get("lens_prior_used", "?") != s.get("lens_prior")) or
                (status[s["session_dir"]] in ok_status and record[s["session_dir"]].get("gate_closure_s_used") != s.get("gate_closure_s"))]
        for s in specs:
            write_json(Path(s["session_dir"]) / "calibrate_rig_session.json",
                       {"session_id": s["_session_id"], "rig_id": s["_rig_id"], "setting_id": s["setting_id"],
                        "videos": s["videos"], "audio": s["audio"], "mode": mode, "sources": s.get("_sources"),
                        "lens_prior_used": record[s["session_dir"]].get("lens_prior_used", "?"),
                        **({"gate_closure_s_used": record[s["session_dir"]].get("gate_closure_s_used")}
                           if record[s["session_dir"]].get("gate_closure_s_used") is not None else {})})
        if todo:
            tasks, frame_tasks = self._prepare_parallelism(len(todo))
            plan_path = self.work_dir / "plans" / f"prepare_{mode}_{hash_obj([s['session_dir'] for s in todo])[:10]}.json"
            write_json(plan_path, {"sessions": [{k: v for k, v in s.items() if not k.startswith("_")} for s in todo],
                                   "cross_check": True, "mode": mode, "session_tasks": tasks,
                                   "options": {"frame_tasks": frame_tasks}})
            self.hooks.prepare(str(plan_path), todo, mode, on_progress, stage=stage)
            for s in todo:
                m = read_json(Path(s["session_dir"]) / "prepare_generic_manifest.json") or {}
                if m.get("status") in ok_status:
                    rec = read_json(Path(s["session_dir"]) / "calibrate_rig_session.json", {})
                    write_json(Path(s["session_dir"]) / "calibrate_rig_session.json",
                               {**rec, "lens_prior_used": s.get("lens_prior"),
                                **({"gate_closure_s_used": s["gate_closure_s"]} if s.get("gate_closure_s") is not None else {})})
        return {s["session_dir"]: read_json(Path(s["session_dir"]) / "prepare_generic_manifest.json", {}) for s in specs}

    def _S3_prepare(self, plan, on_progress):
        items = self._fit_protocol_items(plan, "S3_prepare")
        if items:       # T28/I04: checked before the long preparation and review, not only at the fit
            return "failed", {}, {"level": "FAIL", "items": items}, items[0]["detail"]
        ready = [c for c in plan["clickers"] if c["rig_id"] and c["setting_id"]]
        if not ready:
            items.append(item("S3.no_sessions", "S3_prepare", "MISSING", "No clicker recordings to calibrate with",
                              "A clicker session is a folder with the camera video and the sound recorder's file(s).",
                              "Record the clicker held still at many places in the picture (top, bottom, corners) "
                              "and at 1 to 4 m, with the camera and the sound recorder both running."))
            return "needs_person", {}, {"level": "MISSING", "items": items}, "No clicker sessions."
        specs = self._prepare_specs(ready, plan, "full", self.work_dir / "sessions")
        mans = self._prepare_cached(specs, "full", on_progress)
        sessions, waiting = [], False
        for s in specs:
            m = mans.get(s["session_dir"], {})
            if m.get("status") != "complete":
                it = _prepare_item("S3_prepare", s, m)
                items.append(it)
                waiting = waiting or it.get("blocking", False)
                continue
            sessions.append({"session_id": s["_session_id"], "rig_id": s["_rig_id"], "setting_id": s["setting_id"],
                             "session_dir": s["session_dir"]})
        # pre-fit event-coverage gate per (rig, setting), T22's verdict
        by_key = {}
        for s in sessions:
            by_key.setdefault((s["rig_id"], s["setting_id"]), []).append(s)
        gates = {}
        for (rid, sid), ss in sorted(by_key.items()):
            rows, wh = [], (None, None)
            for s in ss:
                p = Path(s["session_dir"]) / "precheck_events.csv"
                if p.is_file():
                    rows += read_csv_rows(p)
                man = read_json(Path(s["session_dir"]) / "prepare_generic_manifest.json", {})
                wh = (man.get("width") or wh[0], man.get("height") or wh[1])
            c = next(c for c in ready if c["rig_id"] == rid and c["setting_id"] == sid)
            wh = (wh[0] or c["width"], wh[1] or c["height"])
            label = _setting_label(plan["rigs"][rid], sid)
            try:
                v = self.hooks.clicker_coverage_verdict(rows, wh[0], wh[1], self.options.get("thresholds"))
            except HookUnavailable as e:
                items.append(_unavailable_item("S3_prepare", str(e), blocking=False, level="WARN",
                                               what="the clicker coverage check"))
                continue
            gates[f"{rid}/{sid}"] = v
            items.append(_verdict_item("S3_prepare", f"S3.gate.{rid}/{sid}", f"{_rig_name(plan, rid)}, {label}",
                                       v, kind="clicker positions"))
        status = "needs_person" if waiting or not sessions else "done"
        outputs = {"sessions": sessions, "gates": gates,
                   "fingerprint": hash_obj([[s["session_dir"], sha_file(Path(s["session_dir"]) / "events.csv")]
                                            for s in sessions])}
        msg = f"{len(sessions)} of {len(specs)} clicker session(s) prepared."
        return status, outputs, {"level": _worst(items) if items else "PASS", "items": items}, msg

    def _apply_review_scope(self, s) -> dict | None:
        """T29 phase 2: write (or remove) <session>/review_scope.json for option review_scope. 'gated' = the frames of
        the clicks that pass the label-free gate of preparation (closure, a valid direction, the delay misfit where the
        array has redundancy, the partner rig's match; preparation uses the fit protocol's time threshold) and map to
        one frame (sync mapped): the only clicks the fit can use. Left as it is once the review is finished.
        Returns {scope, n_frames, n_frames_in_scope, n_clicks_in_scope} or None for 'all'."""
        d = Path(s["session_dir"])
        f = d / "review_scope.json"
        if (d / "human_confirmation.json").is_file():
            sc = read_json(f)
            return None if sc is None else {k: sc.get(k) for k in ("scope", "n_frames", "n_frames_in_scope", "n_clicks_in_scope")}
        gated = _gated_frames_2(d)       # T30c: per-session choice (option review_scope may name sessions)
        if self.review_scope_2(s.get("session_id"), s["rig_id"]) == "all" or gated is None:
            f.unlink(missing_ok=True)
            return None
        order, ids, ev = gated
        rec = {"schema": "calibrate_rig/review_scope/1", "scope": "gated", "frames_sha256": sha_file(d / "frames.csv"),
               "rule": "frames of the clicks with single_rig_ok (preparation's gate: GCC closure below the fit protocol's "
                       "threshold, the delay misfit where the array has redundancy), a valid direction, sync mapped to one "
                       "frame and, when another rig recorded too, heard by it (precheck_events.csv); every other frame is "
                       "sealed as excluded",
               "gate_closure_s": self.gate_closure_s(s["rig_id"]), "n_frames": len(order), "n_frames_in_scope": len(ids),
               "n_clicks_in_scope": len(ev), "frame_ids": ids}
        if read_json(f) != rec:
            write_json(f, rec)
        return {k: rec[k] for k in ("scope", "n_frames", "n_frames_in_scope", "n_clicks_in_scope")}

    def _S4_prelabel(self, plan, on_progress):
        sessions = (self.stage("S3_prepare")["outputs"] or {}).get("sessions") or []
        choice = _prelabel_choice(self.options.get("prelabel"))
        items, results = [], {}
        scopes = {s["session_id"]: self._apply_review_scope(s) for s in sessions}
        for k, sc in scopes.items():
            if sc:
                items.append(item(f"S4.scope.{k}", "S4_prelabel", "PASS", "Only the useful pictures are marked",
                                  f"{sc['n_frames_in_scope']} of {sc['n_frames']} pictures hold a click the calculation can use "
                                  f"({sc['n_clicks_in_scope']} clicks); only those are pre-marked and reviewed. The others are "
                                  "left out on purpose.", "Nothing to do. To review every picture, set the option review_scope to all."))
        carried = {}
        for n, s in enumerate(sessions):
            d = Path(s["session_dir"])
            marker = d / "calibrate_rig_prelabel.json"
            prev = read_json(marker)
            if prev and prev.get("choice") == choice:
                results[s["session_id"]] = prev
                continue
            pm = self._previous_marks_2(s)          # T29 v4: earlier marks of the same videos as pre-marks (no AI)
            if pm:
                carried[s["session_id"]] = pm
            _emit(on_progress, "S4_prelabel", f"AI pre-marking: session {n + 1} of {len(sessions)}", n / max(1, len(sessions)))
            if choice == "off":
                r = {"status": "skipped", "message": "AI pre-marking is switched off."}
            elif (d / "prelabels.csv").is_file():
                # existing pre-marks are reused as they are: the AI is never run again over them
                r = {"status": "done", "reused": True, "harness": None, "model": None,
                     "message": "Existing AI pre-marks were reused; no AI was run."}
            else:
                try:
                    r = self.hooks.prelabel(str(d), choice, on_progress)
                except HookUnavailable as e:
                    r = {"status": "manual", "message": f"AI pre-marking is not installed yet ({e})."}
                except Exception as e:  # any AI failure falls back to the human review
                    _log_error("S4_prelabel", e, self.work_dir)
                    r = {"status": "manual", "message": "The AI pre-marking failed, so every frame is marked by hand."}
            r = {**r, "choice": choice}
            if s["session_id"] in carried:
                r["previous_marks"] = carried[s["session_id"]]
            write_json(marker, r)
            results[s["session_id"]] = r
        for k, pm in carried.items():
            items.append(item(f"S4.previous.{k}", "S4_prelabel", "PASS", "Your earlier marks are shown again",
                              f"The pictures were chosen again (new sync or picture delay). {pm['same_picture']} of {pm['n_frames']} "
                              f"pictures are the same as before and show your earlier mark; {pm['between_pictures']} show a position "
                              f"between your marks of the pictures around them; {pm['same_click']} show your earlier mark of the same "
                              f"click (taken at another moment); {pm['none']} have no mark yet.",
                              "In the review, check each picture: press Enter to keep a mark, or click where the clicker is."))
        manual = [k for k, r in results.items() if r.get("status") == "manual"]
        if choice == "off":
            items.append(item("S4.off", "S4_prelabel", "PASS", "AI pre-marking switched off",
                              "You will mark the clicker in every frame yourself.", "Nothing to do; continue to the review."))
        elif manual:
            msgs = sorted({results[k].get("message", "") for k in manual})
            items.append(item("S4.manual", "S4_prelabel", "WARN", "No AI pre-marking for some sessions",
                              " ".join(msgs) + f" Sessions: {', '.join(manual)}.",
                              "Nothing to fix: in the review, mark the clicker yourself where it is visible. "
                              "To use another AI tool, change it in the AI settings and press Continue."))
        else:
            items.append(item("S4.done", "S4_prelabel", "PASS", "AI pre-marking done",
                              "The AI suggested a clicker position in each frame.", "Check its suggestions in the review."))
        status = "skipped" if choice == "off" else "done"
        return status, {"results": results, "fingerprint": hash_obj(results)}, \
            {"level": _worst(items), "items": items}, f"{len(results)} session(s) handled."

    def _previous_marks_2(self, s):
        """T29 v4: pre-marks for a session not yet reviewed, from the finished reviews of other sessions of the same rig
        in this campaign that hold the same videos (tools/clicker_session_v2.previous_marks_2). None when there are none
        or the session already has pre-marks or a finished review."""
        d = Path(s["session_dir"])
        if (d / "human_confirmation.json").is_file() or (d / "prelabels.csv").is_file() or not (d / "frames.csv").is_file():
            return None
        def videos_of(folder):              # frames.csv of real preparation (simulated sessions have no video_file)
            return {str(Path(r["video_file"]).resolve()) for r in read_csv_rows(folder / "frames.csv") if r.get("video_file")}
        videos = videos_of(d)
        if not videos:
            return None
        prev = []
        for hc in sorted((self.work_dir / "sessions").glob("*/*/human_confirmation.json")):
            p = hc.parent
            if p.resolve() == d.resolve() or p.name != d.name or not (p / "frames.csv").is_file():
                continue                     # <group>/<rig slug>/: the same rig has the same slug
            if videos & videos_of(p):
                prev.append(p)
        if not prev:
            return None
        cs = _load_module("clicker_session_v2", "clicker_session_v2.py")
        return cs.previous_marks_2(d, prev)

    def _S5_review(self, plan, on_progress):
        targets = self.review_targets()
        todo = [t for t in targets if not t["ingested"]]
        items = []
        for t in todo:
            items.append(item(f"S5.review.{t['session_id']}", "S5_review", "MISSING",
                              f"Review needed: {t['label']}",
                              "Mark the clicker where you can see it, and leave the other frames unmarked. "
                              f"{t['n_frames'] or 'Some'} frames.",
                              "Press 'Open review', mark the frames, then press 'Finish review'.",
                              session_dir=t["session_dir"], blocking=True))
        if not targets:
            items.append(item("S5.none", "S5_review", "MISSING", "Nothing to review",
                              "No clicker session was prepared, so there is nothing to review.",
                              "Go back to the clicker preparation step and fix what it reports."))
            return "needs_person", {}, {"level": "MISSING", "items": items}, "Nothing to review."
        if todo:
            return "needs_person", {"targets": targets}, {"level": "MISSING", "items": items}, \
                f"{len(todo)} of {len(targets)} session(s) still to review."
        items.append(item("S5.done", "S5_review", "PASS", "Review finished",
                          f"All {len(targets)} session(s) were reviewed.", "Nothing to do; the calculation continues."))
        fp = hash_obj([[t["session_dir"], t["receipt_sha256"]] for t in targets])
        return "done", {"targets": targets, "fingerprint": fp}, {"level": "PASS", "items": items}, "All sessions reviewed."

    def _fit_units(self, plan):
        """One fit per (rig, setting). T30c: with merge_sessions, ALL reviewed sessions of the (rig, setting) (this
        campaign's and the extra_sessions of earlier campaigns) are fitted together; otherwise the largest one."""
        targets = [t for t in ((self.stage("S5_review")["outputs"] or {}).get("targets") or []) if t["ingested"]]
        runs = (self.stage("S2_intrinsics").get("outputs") or {}).get("runs") or {}
        units, notes = {}, []
        for t in targets:
            units.setdefault((t["rig_id"], t["setting_id"]), []).append(t)
        extras, extra_items = self._extra_targets_2(plan)
        notes += extra_items
        for t in extras:
            if (t["rig_id"], t["setting_id"]) in units:     # an earlier session only joins a setting this campaign fits
                units[(t["rig_id"], t["setting_id"])].append(t)
            else:
                notes.append(item(f"S6.extra.{hash_obj(t['session_dir'])[:10]}.unused", "S6_fit", "WARN",
                                  f"Earlier session not used: {t['label']}",
                                  "This calibration has no reviewed session of the same camera setting, so it was not merged.",
                                  "Nothing to do, or add a clicker recording of that setting to this calibration."))
        out = []
        for (rid, sid), ts in sorted(units.items()):
            ts.sort(key=lambda t: (bool(t.get("extra")), -(t["n_frames"] or 0)))
            chosen = ts[0]
            merged = self.merge_sessions(rid) and len(ts) > 1
            if merged:
                notes.append(item(f"S6.{rid}/{sid}.merged", "S6_fit", "PASS",
                                  f"{len(ts)} sessions fitted together for {_rig_name(plan, rid)}, "
                                  f"{_setting_label(plan['rigs'][rid], sid)}",
                                  "All reviewed sessions of this camera setting are used together: "
                                  + "; ".join(t["label"] for t in ts) + ".",
                                  "Nothing to do. The report also shows the result for each session."))
            elif len(ts) > 1:
                notes.append(item(f"S6.{rid}/{sid}.one_session", "S6_fit", "WARN",
                                  f"Only one session used for {_rig_name(plan, rid)}, {_setting_label(plan['rigs'][rid], sid)}",
                                  f"Fitting several sessions together is switched off for this rig; the largest "
                                  f"({chosen['label']}) was used, {len(ts) - 1} other(s) were not.",
                                  "Nothing to do, or set the option merge_sessions to use them all."))
            lens, borrowed = runs.get(f"{rid}/{sid}"), None
            if lens is None and self.options.get("borrow_lens", True):
                borrowed = self._borrowable_lens(plan, runs, rid, sid)
                lens = runs.get(borrowed) if borrowed else None
            lens_path = (lens or {}).get("intrinsics_json")
            legacy_key = hash_obj([chosen["session_dir"], chosen["receipt_sha256"], self.state["rigs"][rid]["sha256"], lens_path])
            # T28/I02: the fit is keyed by the CONTENT of the lens and of the fit protocol, not only their paths
            lens_sha, prereg_sha = sha_file(lens_path) if lens_path else None, sha_file(self.fit_preregistration(rid))
            fit_key = hash_obj([chosen["session_dir"], chosen["receipt_sha256"], self.state["rigs"][rid]["sha256"], lens_path,
                                lens_sha, prereg_sha])
            sessions = sorted(ts, key=_session_order_2) if merged else [chosen]
            if merged:      # T30c: every session and its review receipt, and the merge rules, key the merged fit
                mp = self.merge_preregistration()
                fit_key = hash_obj(["merged", [[t["session_dir"], t["receipt_sha256"]] for t in sessions],
                                    self.state["rigs"][rid]["sha256"], lens_path, lens_sha, prereg_sha,
                                    sha_file(mp) if mp.is_file() else None])
                legacy_key = fit_key

            def fit_dir(k):
                uh = k[:10] if self._file_sha(rid) == self.state["rigs"][rid]["sha256"] else hash_obj([k, self._file_sha(rid)])[:10]
                return self.work_dir / "fits" / f"{slug(rid)}__{slug(sid)}__{uh}"
            d = fit_dir(fit_key)
            if not d.exists() and fit_dir(legacy_key).exists() and \
                    _fit_dir_inputs_match(fit_dir(legacy_key), prereg_sha, lens_sha):
                d, fit_key = fit_dir(legacy_key), legacy_key     # a fit made before T28 with the same contents
            out.append({"rig_id": rid, "setting_id": sid, "session": chosen, "sessions": sessions, "lens": lens,
                        "lens_borrowed_from": borrowed, "fit_key": fit_key, "out_dir": str(d)})
        return out, notes

    def merge_sessions(self, rig_id) -> bool:
        """T30c: fit all reviewed sessions of a (rig, setting) together? Option merge_sessions ("auto": the presets)."""
        o = self.options.get("merge_sessions", "auto")
        if o is True or o is False:
            return o
        return rig_id in D3_PRESET_RIGS

    def merge_preregistration(self) -> Path:
        """T30c: the pre-registered merge rules the fit needs for more than one session."""
        return REPO / "calibration_records" / "preregistration" / "preregistration_v8_merge.json"

    def _merge_inputs_2(self):
        """T30c: what of the merge options keys S6 (None while they are at their defaults: earlier keys unchanged)."""
        extra = [str(Path(p).expanduser().resolve()) for p in (self.options.get("extra_sessions") or [])]
        o = self.options.get("merge_sessions", "auto")
        if not extra and o == "auto":
            return None
        receipts = [sha_file(Path(p) / "human_confirmation.json") if (Path(p) / "human_confirmation.json").is_file() else None
                    for p in extra]
        mp = self.merge_preregistration()
        return {"extra_sessions": extra, "receipts": receipts, "merge_sessions": o, "rules": sha_file(mp) if mp.is_file() else None}

    def _extra_targets_2(self, plan):
        """T30c: the option extra_sessions as review targets (sealed sessions of earlier campaigns). A folder that is not
        a sealed session of one of this calibration's rigs, or has no delay table, is left out with a plain item."""
        out, items = [], []
        for p in self.options.get("extra_sessions") or []:
            d = Path(p).expanduser().resolve()
            name = f"{d.parent.name}/{d.name}"
            rec = read_json(d / "human_confirmation.json")
            sess = read_json(d / "calibrate_rig_session.json") or {}
            meta = read_json(d / "session.json") or {}
            rid = sess.get("rig_id") or meta.get("rig_id")
            sid = sess.get("setting_id") or meta.get("setting_id")
            why = None
            if not d.is_dir():
                why = "the folder does not exist"
            elif not rec or rec.get("annotations_sha256") != sha_file(d / "annotations.csv") \
                    or rec.get("split_sha256") not in (None, sha_file(d / "split.json")):
                why = "it holds no finished review (or the marks changed after the review was saved)"
            elif not (d / "estimator_review.csv").is_file():
                why = "its delay table (estimator_review.csv) is missing; run the calculation in its own calibration once"
            elif rid not in plan["rigs"] or not sid:
                why = f"its rig ({rid or 'unknown'}) is not one of this calibration's rigs"
            if why:
                items.append(item(f"S6.extra.{hash_obj(str(d))[:10]}.refused", "S6_fit", "WARN", f"Earlier session not used: {name}",
                                  f"It cannot be merged: {why}.", "Check the folder in the option extra_sessions, or remove it."))
                continue
            rig = plan["rigs"][rid]
            n = None
            if (d / "frames.csv").is_file():
                with (d / "frames.csv").open(encoding="utf-8", errors="replace") as f:
                    n = max(0, sum(1 for _ in f) - 1)
            cam = (rig.get("camera") or {}).get("name") or rid
            out.append({"session_id": f"extra:{name}", "rig_id": rid, "setting_id": sid, "session_dir": str(d),
                        "label": f"{cam}, {_setting_label(rig, sid)} ({name}, earlier calibration)",
                        "n_frames": n, "ingested": True, "receipt_sha256": sha_file(d / "human_confirmation.json"), "extra": True})
        return out, items

    def board_options(self, rig_id) -> list:
        """Extra checkerboard_intrinsics.py arguments for `rig_id` (T29 phase 2): none for the GoPro + D3 presets (their lens
        files stay byte-identical); otherwise the lens-family rule of the rig's fit protocol (generic-2: brown_conrady
        fx != fy is also a candidate for a camera that is not a GoPro) and the board_max_views cap."""
        if rig_id in D3_PRESET_RIGS:
            return []
        out = []
        try:
            version = (json.loads(self.fit_preregistration(rig_id).read_text(encoding="utf-8")).get("protocol") or {}).get("version")
        except (OSError, ValueError):
            version = None          # an unreadable protocol is reported by the protocol check before S1
        if version in LENS_RULE_2_PROTOCOLS:
            out += ["--lens-rule", "generic-2"]
        mv = self.options.get("board_max_views", DEFAULT_OPTIONS["board_max_views"])
        if mv:
            out += ["--max-views", str(int(mv))]
        return out

    def gate_closure_s(self, rig_id):
        """The closure threshold as a time (s) of `rig_id`'s fit protocol (preregistration_generic_v3), or None (the D3
        presets and protocols with a threshold in samples): preparation's gate and the review scope then use it."""
        if rig_id in D3_PRESET_RIGS:
            return None
        try:
            prot = json.loads(self.fit_preregistration(rig_id).read_text(encoding="utf-8")).get("protocol") or {}
        except (OSError, ValueError):
            return None
        return ((prot.get("generic") or {}).get("event_gate") or {}).get("closure_threshold_s")

    def review_scope_2(self, session_id, rig_id) -> str:
        """T30c: 'gated' or 'all' for one session. Option review_scope: "gated"/"all" for every session, or a dict
        {session_id: "gated"|"all", "*": campaign default}; else gated except for the GoPro + D3 presets."""
        o = self.options.get("review_scope")
        if isinstance(o, dict):
            v = o.get(session_id) if session_id is not None else None
            v = v if v in ("gated", "all") else o.get("*")
            if v in ("gated", "all"):
                return v
            return "all" if rig_id in D3_PRESET_RIGS else "gated"
        return self.review_scope(rig_id)

    def review_scope_overview(self) -> dict:
        """T30c, for the app before the review: per prepared session the pictures to check with each choice ("all" and
        "gated"), the review time with and without AI pre-marks, the current choice, and whether it is frozen (reviewed)."""
        sessions = (self.stage("S3_prepare").get("outputs") or {}).get("sessions") or []
        rigs = {}
        try:
            rigs = self.rigs()
        except OSError:
            pass
        o = self.options.get("review_scope")
        default = (o.get("*") if isinstance(o, dict) else o) if o is not None else None
        out = []
        for s in sessions:
            d = Path(s["session_dir"])
            frozen = (d / "human_confirmation.json").is_file()
            gated = _gated_frames_2(d)
            n_all = len(gated[0]) if gated else _count_rows(d / "frames.csv")
            n_gated = len(gated[1]) if gated else None
            choice = self.review_scope_2(s["session_id"], s["rig_id"])
            if frozen:
                sc = read_json(d / "review_scope.json")
                choice = (sc or {}).get("scope") or "all"
            rig = rigs.get(s["rig_id"], {})
            label = f"{(rig.get('camera') or {}).get('name') or s['rig_id']}, {_setting_label(rig, s['setting_id'])} ({s['session_id']})"
            minutes = {k: ({m: max(1, math.ceil(n * sec / 60)) for m, sec in REVIEW_SECONDS_2.items()} if n else None)
                       for k, n in (("all", n_all), ("gated", n_gated))}
            out.append({"session_id": s["session_id"], "rig_id": s["rig_id"], "setting_id": s["setting_id"], "label": label,
                        "n_all": n_all, "n_gated": n_gated, "choice": choice, "frozen": frozen,
                        "own_choice": isinstance(o, dict) and o.get(s["session_id"]) in ("gated", "all"), "minutes": minutes})
        return {"default": default, "preset_default": "all", "sessions": out, "explanation": GATED_EXPLANATION,
                "seconds_per_picture": REVIEW_SECONDS_2, "ai_on": _prelabel_choice(self.options.get("prelabel")) != "off"}

    def set_review_scope(self, default=None, sessions=None) -> dict:
        """T30c (app): the campaign default ("all" | "gated" | None = the rig's rule) and per-session overrides
        {session_id: "all" | "gated" | None (= the default)}. A reviewed session keeps its scope; asking to change it is
        refused with a plain message. Returns {ok, message, overview}."""
        if default not in (None, "all", "gated") or any(v not in (None, "all", "gated") for v in (sessions or {}).values()):
            return {"ok": False, "message": "Choose either 'Review everything' or 'Only the clicks the fit can use'."}
        ov = {x["session_id"]: x for x in self.review_scope_overview()["sessions"]}
        unknown = [k for k in (sessions or {}) if k not in ov]
        if unknown:
            return {"ok": False, "message": f"These are not sessions of this calibration: {', '.join(unknown)}."}
        new = {"*": default} if default else {}
        new.update({k: v for k, v in (sessions or {}).items() if v})
        changed = [x["label"] for k, x in ov.items() if x["frozen"] and
                   (new.get(k) or new.get("*") or ("all" if x["rig_id"] in D3_PRESET_RIGS else "gated")) != x["choice"]]
        if changed:
            return {"ok": False, "message": "These sessions are already reviewed, so their choice can no longer change: "
                    + "; ".join(changed) + ". Leave them as they are."}
        for k, x in ov.items():      # a reviewed session keeps exactly what it was reviewed with
            if x["frozen"]:
                new[k] = x["choice"]
        with self._locked():
            self.set_options(review_scope=new or None)
        return {"ok": True, "message": "Saved. The review uses this choice.", "overview": self.review_scope_overview()}

    def review_scope(self, rig_id) -> str:
        """'gated' or 'all' for `rig_id` (option review_scope; None = gated except for the GoPro + D3 presets)."""
        o = self.options.get("review_scope")
        if o in ("gated", "all"):
            return o
        return "all" if rig_id in D3_PRESET_RIGS else "gated"

    def fit_preregistration(self, rig_id=None) -> Path:
        """The fit protocol the S6 step uses for `rig_id`: the fit_preregistration option, else the tracked default (T28/I04):
        protocol 6 for the GoPro + D3 presets, the generic protocol for every other rig (T29)."""
        o = self.options.get("fit_preregistration")
        if o:
            return Path(o).expanduser().resolve()
        return DEFAULT_FIT_PREREG if rig_id is None or rig_id in D3_PRESET_RIGS else GENERIC_FIT_PREREG

    def _fit_protocol_items(self, plan, stage):
        """FAIL items for unreadable fit protocols of the rigs that will be fitted (T28/I04; T29: also before the data check)."""
        rigs = sorted({c["rig_id"] for c in plan["clickers"] if c.get("rig_id")}) or [None]
        out = []
        for path in sorted({str(self.fit_preregistration(r)) for r in rigs}):
            problem = fit_preregistration_problem(path)
            if problem:
                out.append(item(f"{stage.split('_')[0]}.fit_protocol", stage, "FAIL", "The fit protocol file cannot be read", problem,
                                "Reinstall the program, or choose a readable protocol file in the advanced settings, then "
                                "press Continue."))
        return out[:1]

    def _reuse_fit_products(self, u):
        """A rig change that does not touch the fit inputs (mount date, remount flag) gets a new fit dir, so the
        acceptance and install are redone; the fit products of the identical earlier fit are copied in, and
        T17's runner then skips the fit (it resumes when <out_dir>/fit holds the products)."""
        out = Path(u["out_dir"])
        write_json(out / "fit_key.json", {"fit_key": u["fit_key"]})
        if (out / "fit").is_dir():
            return
        for d in sorted((self.work_dir / "fits").glob(f"{slug(u['rig_id'])}__{slug(u['setting_id'])}__*")):
            if d != out and (d / "fit").is_dir() and (read_json(d / "fit_key.json") or {}).get("fit_key") == u["fit_key"]:
                shutil.copytree(d / "fit", out / "fit")
                return

    def _borrowable_lens(self, plan, runs, rid, sid):
        """'<rig>/<setting>' of another rig's lens measurement in the same recording mode, or None.
        Same mode = equal eis_mode, lens_mode and image size, and field of view within 0.01 deg (contract 1.1)."""
        clicks = [c for c in plan["clickers"] if c["rig_id"] == rid and c["setting_id"] == sid]
        if not clicks:
            return None
        inv = self.inventory()
        want = inv.recording(clicks[0]["video_recording"]).get("setting_identity") or {}
        for g in plan["boards"]:
            key = f"{g['rig_id']}/{g['setting_id']}"
            if g["rig_id"] == rid or key not in runs:
                continue
            have = inv.recording(g["recordings"][0]).get("setting_identity") or {}
            same = all(have.get(k) == want.get(k) for k in ("eis_mode", "lens_mode", "width", "height", "codec"))
            zf = (have.get("zfov_deg"), want.get("zfov_deg"))
            same = same and (zf[0] is None) == (zf[1] is None) and (zf[0] is None or abs(zf[0] - zf[1]) <= 0.01)
            if same:
                return key
        return None

    def _fit_config(self, u, plan, stages):
        rid, sid = u["rig_id"], u["setting_id"]
        pc = self.state.get("precheck") or {}
        rig = plan["rigs"][rid]
        cfg = {"schema_version": FIT_CONFIG_SCHEMA, "rig_path": self.state["rigs"][rid]["path"], "rig_id": rid,
               "setting_id": sid, "campaign": self.state["campaign"],
               "campaign_date": self._campaign_date(plan, rid, sid) or self._valid_from(plan, rid, sid)[0],
               "valid_from": self._valid_from(plan, rid, sid)[0],
               "sessions": [t["session_dir"] for t in u.get("sessions") or [u["session"]]], "out_dir": u["out_dir"],
               "stages": stages,
               "registry": self.options.get("registry"), "precheck_verdict": pc.get("verdict_path"),
               "remount_declared": (rig.get("mount") or {}).get("remount_declared", False)}
        if rid.startswith("gopro_d3_"):
            cfg["device"] = rid[-1]
        if u["lens"]:
            cfg["lens_prior"] = u["lens"]["intrinsics_json"]
        if u.get("lens_borrowed_from"):
            cfg["note"] = f"lens borrowed from {u['lens_borrowed_from']} (no checkerboard for this rig and setting)"
        cfg["fit_preregistration"] = str(self.fit_preregistration(rid))
        if len(cfg["sessions"]) > 1:
            cfg["merge_preregistration"] = str(self.merge_preregistration())     # T30c
            cfg["transfer_previous_profile"] = True      # the installed earlier profile on each session (transfer test)
        if rid not in D3_PRESET_RIGS and rig.get("sound_speed_m_s") is not None:
            cfg["sound_speed_m_s"] = float(rig["sound_speed_m_s"])   # T29/I08: the take's speed, recorded in the fit config
        path = Path(u["out_dir"]) / f"config_{'_'.join(stages)}.json"
        write_json(path, cfg)
        return path

    def _S6_fit(self, plan, on_progress):
        units, items = self._fit_units(plan)
        fits, todo = {}, []
        # delay tables (estimator_review.csv) of the sealed sessions: T21's pg_write_estimator_review, after
        # the review and before the fit (the hand pipeline's p2_write_estimator_review step)
        need = [t["session_dir"] for u in units if u["lens"] for t in u.get("sessions") or [u["session"]]
                if not t.get("extra") and not (Path(t["session_dir"]) / "estimator_review.csv").is_file()]
        if need:
            _emit(on_progress, "S6_fit", "Writing the delay tables of the reviewed sessions", 0.0)
            try:
                self.hooks.delay_tables(need, on_progress)
            except StageFailed as e:
                items.append(item("S6.delay_tables", "S6_fit", "FAIL", "The delay tables could not be written",
                                  e.message, _RETRY_ACTION, detail_technical=e.detail))
                return "failed", {}, {"level": "FAIL", "items": items}, e.message
        for u in units:
            key = f"{u['rig_id']}/{u['setting_id']}"
            label = f"{_rig_name(plan, u['rig_id'])}, {_setting_label(plan['rigs'][u['rig_id']], u['setting_id'])}"
            if not u["lens"]:
                items.append(item(f"S6.{key}.no_lens", "S6_fit", "MISSING", f"No lens measurement for {label}",
                                  "There is no checkerboard result for this setting, so it cannot be calibrated here.",
                                  "Record the checkerboard in this setting and add the folder, then press Continue."))
                continue
            if u.get("lens_borrowed_from"):
                brid, bsid = u["lens_borrowed_from"].split("/")
                items.append(item(f"S6.{key}.borrowed_lens", "S6_fit", "WARN", f"Lens borrowed for {label}",
                                  f"There is no checkerboard video for this camera in this setting, so the lens measured on "
                                  f"{_rig_name(plan, brid)} ({_setting_label(plan['rigs'][brid], bsid)}) was used. "
                                  "The result is marked provisional.",
                                  "Record the checkerboard with this camera in this setting and add the folder, "
                                  "then press Continue to recalculate."))
            vf, problem = self._valid_from(plan, u["rig_id"], u["setting_id"])
            if problem:
                unknown = problem.startswith("The date of these clicker recordings is not known")
                items.append(item(f"S6.{key}.{'recording_date' if unknown else 'mount_date'}", "S6_fit",
                                  "MISSING" if unknown else "FAIL",
                                  f"{'Recording date unknown' if unknown else 'Re-mount date does not fit'}: {label}",
                                  problem, "Enter the date in 'The camera or hydrophones were moved', then press Continue."
                                  if unknown else "Correct the date in 'The camera or hydrophones were moved', or untick "
                                  "it, then press Continue."))
                continue
            self._reuse_fit_products(u)
            todo.append((u, key, label, str(self._fit_config(u, plan, ["fit", "acceptance"]))))
        if todo:
            _emit(on_progress, "S6_fit", f"Calculating {len(todo)} calibration(s)", 0.1)
            logs = self.hooks.fit_install_many([t[3] for t in todo], "fit", "S6_fit", on_progress)
        for u, key, label, cfg in todo:
            log, e = logs[cfg]
            if e is not None:
                items.append(item(f"S6.{key}.failed", "S6_fit", "FAIL", f"The calculation failed for {label}",
                                  _log_message(log) or e.message, _RETRY_ACTION, detail_technical=e.detail))
                continue
            acc = read_json(Path(u["out_dir"]) / "acceptance.json", {})
            fits[key] = {**{k: u[k] for k in ("rig_id", "setting_id", "out_dir")}, "session_dir": u["session"]["session_dir"],
                         "session_dirs": [t["session_dir"] for t in u.get("sessions") or [u["session"]]],
                         "acceptance_json": str(Path(u["out_dir"]) / "acceptance.json"), "status": acc.get("status")}
            items.append(_acceptance_item(key, label, acc))
        if not units:
            items.append(item("S6.none", "S6_fit", "MISSING", "Nothing to calculate",
                              "No reviewed clicker session is available.", "Finish the review first."))
        status = "done" if fits else ("failed" if any(i["level"] == "FAIL" for i in items) else "needs_person")
        fp = hash_obj({k: sha_file(v["acceptance_json"]) for k, v in fits.items()})
        return status, {"fits": fits, "fingerprint": fp}, {"level": _worst(items), "items": items}, \
            f"{len(fits)} calibration(s) calculated."

    def _S7_install(self, plan, on_progress):
        fits = (self.stage("S6_fit")["outputs"] or {}).get("fits") or {}
        units = {f"{u['rig_id']}/{u['setting_id']}": u for u in self._fit_units(plan)[0]}
        items, installs, refused = [], {}, []
        todo = [(key, f, units[key], str(self._fit_config(units[key], plan, ["install"])))
                for key, f in sorted(fits.items()) if key in units]
        logs = self.hooks.fit_install_many([t[3] for t in todo], "install", "S7_install", on_progress) if todo else {}
        for key, f, u, cfg in todo:
            label = f"{_rig_name(plan, f['rig_id'])}, {_setting_label(plan['rigs'][f['rig_id']], f['setting_id'])}"
            log, e = logs[cfg]
            if e is not None:
                msg = _log_message(log) or e.message
                if msg.startswith("Not installed"):        # a refusal by the never-overwrite rule, not an error
                    refused.append(key)
                    items.append(item(f"S7.{key}.refused", "S7_install", "FAIL", f"Not installed: {label}",
                                      msg + " The new calibration itself is kept, with its results in the final report.",
                                      "Ask the person who manages the calibrations whether the earlier calibration "
                                      "should be retired; or, if the camera or hydrophones were moved after it, "
                                      "declare the re-mount with its date, then press Continue.",
                                      detail_technical=e.detail))
                    continue
                items.append(item(f"S7.{key}.failed", "S7_install", "FAIL", f"Installing failed for {label}",
                                  msg, _RETRY_ACTION, detail_technical=e.detail))
                continue
            inst = read_json(Path(u["out_dir"]) / "install.json", {})
            installs[key] = {"install_json": str(Path(u["out_dir"]) / "install.json"), "status": inst.get("status"),
                             "file": inst.get("profile_path") or inst.get("file")}
            prov = inst.get("status") == "provisional"
            items.append(item(f"S7.{key}", "S7_install", "WARN" if prov else "PASS",
                              f"Calibration installed for {label}" + (" (provisional)" if prov else ""),
                              ("It is marked provisional because: " + _join_reasons(inst.get("reasons")) + "."
                               if prov else "It passed every check and is ready to use.")
                              + (" Nothing was overwritten." if not inst.get("dry_run") else " (Trial run: nothing was written.)"),
                              "Read 'what to record next' in the final report to replace it with a full calibration."
                              if prov else "Nothing to do. New recordings of this rig will use it automatically."))
        errors = [i for i in items if i["id"].endswith(".failed")]
        # refusals are answers, not errors: the run goes on to the report (nothing to smoke-test without installs)
        status = "failed" if errors and not installs else ("done" if installs or refused else "skipped")
        fp = hash_obj({k: sha_file(v["install_json"]) for k, v in installs.items()})
        return status, {"installs": installs, "fingerprint": fp}, {"level": _worst(items) if items else "PASS",
                                                                   "items": items}, f"{len(installs)} profile(s) installed."

    def _S8_smoke(self, plan, on_progress):
        opt = self.options.get("smoke", False)
        installs = (self.stage("S7_install")["outputs"] or {}).get("installs") or {}
        if not opt or not installs:
            return "skipped", {"runs": {}}, {"level": "PASS", "items": []}, (
                "Optional test on a dolphin recording: not run." if not opt else "Test run skipped: no profile was installed.")
        items, runs, todo = [], {}, []
        rigs_done = set()
        for key, inst in sorted(installs.items()):
            rid, sid = key.split("/")
            if rid in rigs_done:
                continue
            if isinstance(opt, dict):                       # {rig_id: folder}
                folder = opt.get(rid)
            elif isinstance(opt, str):
                folder = opt
            else:
                folder = next((c["folder"] for c in plan["clickers"] if c["rig_id"] == rid and c["setting_id"] == sid), None)
            if not folder:
                continue
            fsid = _folder_setting(folder, plan["rigs"][rid])    # the folder's own setting picks the profile
            if fsid and fsid != sid:
                if f"{rid}/{fsid}" not in installs:
                    continue
                sid, inst = fsid, installs[f"{rid}/{fsid}"]
            rigs_done.add(rid)
            res_dir = self.work_dir / "smoke" / f"{slug(rid)}__{hash_obj([folder, inst.get('file')])[:10]}"
            todo.append((rid, folder, res_dir, (self.state["rigs"][rid]["path"], plan["rigs"][rid], folder, str(res_dir),
                                                inst.get("file"))))
        mode = self.options.get("smoke_mode", DEFAULT_OPTIONS["smoke_mode"])
        run_many = self.hooks.spotcheck_many if mode == "spotcheck" else self.hooks.smoke_many
        try:
            problems = run_many([t[3] for t in todo], on_progress) if todo else {}
        except HookUnavailable as e:
            problems = {str(t[2]): e for t in todo}
        for rid, folder, res_dir, _ in todo:
            label = _rig_name(plan, rid)
            e = problems.get(str(res_dir))
            if e is None and mode == "spotcheck":
                page = res_dir / "spotcheck" / "index.html"
                runs[rid] = {"res_dir": str(res_dir), "folder": folder, "spotcheck": str(res_dir / "spotcheck")}
                made = read_json(res_dir / "spotcheck" / "spotcheck.json") or {}
                counts = made.get("counts") or {}
                if not counts.get("picks_in_picture"):
                    items.append(item(f"S8.{rid}", "S8_smoke", "WARN", f"Spot check found nothing to judge: {label}",
                                      f"No picked sound of {Path(folder).name} lands in the picture "
                                      f"({counts.get('picks', 0)} picked).",
                                      "Check that the dolphin was clicking and visible in this recording, or choose "
                                      "another recording.", path=str(page)))
                    continue
                if made.get("complete") is False:       # T28/I20: some recorder files failed
                    failed = made.get("failed_files") or []
                    runs[rid].update(complete=False, failed_files=failed)
                    items.append(item(f"S8.{rid}.incomplete", "S8_smoke", "WARN", f"Spot check incomplete: {label}",
                                      f"Only part of {Path(folder).name} was analysed: "
                                      + (f"{len(failed)} recorder file(s) failed ({', '.join(failed)})" if failed else
                                         "some recorder files failed")
                                      + ". The pictures and the hit rate cover the other files only.",
                                      "Read the error in calibration_used.json of the spot check folder, fix it (for "
                                      "example a damaged file), then run the spot check again.", path=str(page)))
                forced = [w for w in made.get("warnings") or [] if w.startswith("FORCED")]
                items.append(item(f"S8.{rid}", "S8_smoke", "WARN" if forced else "PASS", f"Spot check ready: {label}",
                                  f"{counts['picks_in_picture']} pictures from {Path(folder).name}; "
                                  f"{counts.get('good_in_picture')} of {counts.get('good')} good detections land in the picture."
                                  + (" The calibration was used although it was not made for this recording." if forced else ""),
                                  "Open the spot check (Results tab or the final report) and tick whether each dot is on "
                                  "a dolphin.", path=str(page)))
                continue
            if e is None:
                runs[rid] = {"res_dir": str(res_dir), "folder": folder}
                items.append(item(f"S8.{rid}", "S8_smoke", "PASS", f"Test run finished: {label}",
                                  f"The new calibration was used on {Path(folder).name}.",
                                  "Look at the marked video frames in the final report: the dots should sit on the clicker."))
            else:
                items.append(item(f"S8.{rid}", "S8_smoke", "WARN", f"Test run did not work: {label}",
                                  getattr(e, "message", str(e)), "Not needed for the calibration itself. "
                                  "Tell the maintainer if it keeps failing."))
        return "done", {"runs": runs, "mode": mode, "fingerprint": hash_obj([mode, runs])}, \
            {"level": _worst(items) if items else "PASS", "items": items}, f"{len(runs)} test run(s)."

    def _S9_report(self, plan, on_progress):
        out_dir = self.work_dir / "report"
        spec = self.report_spec(plan)
        for s in spec["stages"]:          # the report describes itself as done (it is being written now)
            if s["id"] == "S9_report":
                s.update(status="done", status_text=_STATUS_WORDS["done"], message="Report written.")
        try:
            res = self.hooks.final_report(str(out_dir), spec)
        except HookUnavailable:
            res = write_minimal_report(out_dir, spec)
        items = [item("S9.report", "S9_report", "PASS", "Final report ready",
                      "All results of this calibration are in one page you can print or share.",
                      "Open the final report.", path=str(out_dir / "index.html"))]
        if isinstance(res, dict) and res.get("minimal"):
            items[0]["detail"] += " (Short version: the full report module is not installed yet.)"
        return "done", {"report": str(out_dir / "index.html"), "result": res if isinstance(res, dict) else str(res),
                        "fingerprint": sha_file(out_dir / "index.html")}, {"level": "PASS", "items": items}, "Report written."

    def report_spec(self, plan=None) -> dict:
        """The spec passed to T22's build_final_report(out_dir, spec)."""
        plan = plan or self._plan_or_none()
        st = self.state["stages"]
        outs = lambda s: st[s].get("outputs") or {}  # noqa: E731
        inv = self.inventory() or {}
        return {"schema": "calibrate_rig/report_spec/1", "campaign": self.state["campaign"], "created": now(),
                "work_dir": str(self.work_dir), "inventory_path": str(self.work_dir / "inventory.json"),
                "inventory_counts": inv.get("counts", {}),
                "rigs": {k: v["path"] for k, v in self.state["rigs"].items()},
                "precheck_dir": str(self.work_dir / "precheck"),
                "precheck_verdict": (self.state.get("precheck") or {}).get("verdict_path"),
                "intrinsics": [{"rig_id": k.split("/")[0], "setting_id": k.split("/")[1], **v}
                               for k, v in (outs("S2_intrinsics").get("runs") or {}).items()],
                "sessions": outs("S3_prepare").get("sessions") or [],
                "coverage_gates": outs("S3_prepare").get("gates") or {},
                "fits": [{**v, "install_json": (outs("S7_install").get("installs") or {}).get(k, {}).get("install_json")}
                         for k, v in (outs("S6_fit").get("fits") or {}).items()],
                "smoke": [{"rig_id": k, **v} for k, v in (outs("S8_smoke").get("runs") or {}).items()],
                "checklist_path": str(self.work_dir / "checklist.json"),
                "checklist": self._collect_items(),
                "stages": [{"id": s, "title": STAGE_TITLES[s], "status": st[s]["status"],
                            "status_text": _STATUS_WORDS.get(st[s]["status"], st[s]["status"]),
                            "message": st[s]["message"]} for s in STAGES]}

    def _campaign_date(self, plan, rid=None, sid=None):
        """The earliest clicker recording date (YYYY-MM-DD) of rig `rid` in setting `sid` (T28/I15: never another
        rig's or setting's takes; both None = the whole campaign). None when no take has a date."""
        starts = [d for c in plan["clickers"] if (rid is None or c["rig_id"] == rid) and (sid is None or c["setting_id"] == sid)
                  for d in [_parse_time(c["start"]) if c["start"] else None] if d is not None]
        return min(starts).date().isoformat() if starts else None

    def _valid_from(self, plan, rid, sid=None):
        """(valid_from, problem). The re-mount date when a re-mount is declared (it must not be after this rig's
        earliest clicker recording), else the earliest clicker recording date of this rig and setting. A missing date
        is a problem to answer, never today's date (T28/I15)."""
        mount = (plan["rigs"].get(rid) or {}).get("mount") or {}
        if mount.get("remount_declared") and mount.get("mounted_on"):
            first_rig = self._campaign_date(plan, rid)
            if first_rig and str(mount["mounted_on"]) > first_rig:
                return None, (f"The re-mount date ({mount['mounted_on']}) is after the clicker recordings of this camera "
                              f"({first_rig}), so they cannot belong to the new mounting.")
            return str(mount["mounted_on"]), None
        first = self._campaign_date(plan, rid, sid)
        if first is None:
            return None, ("The date of these clicker recordings is not known (the videos carry no recording date), so "
                          "the calibration cannot say from when it is valid. What to do: open the rig settings, tick "
                          "'The camera or hydrophones were moved' and enter the date the camera was mounted for these "
                          "recordings, then press Continue.")
        return first, None

    # ---------------------------------------------------------------- public: review
    def review_targets(self) -> list[dict]:
        """Sessions the person must review: {session_id, rig_id, setting_id, label, session_dir, n_frames,
        ingested, receipt_sha256, review_command}. `review_command` starts the review UI (T21's tool)."""
        sessions = (self.stage("S3_prepare").get("outputs") or {}).get("sessions") or []
        plan_rigs = {}
        try:
            plan_rigs = self.rigs()
        except OSError:
            pass
        out = []
        for s in sessions:
            d = Path(s["session_dir"])
            rec = read_json(d / "human_confirmation.json")
            ok = bool(rec) and rec.get("annotations_sha256") == sha_file(d / "annotations.csv") \
                and rec.get("split_sha256") in (None, sha_file(d / "split.json"))
            n = None
            if (d / "frames.csv").is_file():
                with (d / "frames.csv").open(encoding="utf-8", errors="replace") as f:
                    n = max(0, sum(1 for _ in f) - 1)
            sc = read_json(d / "review_scope.json")      # T29 phase 2: only the frames in the review scope are reviewed
            n_total = n
            if sc and sc.get("frames_sha256") == sha_file(d / "frames.csv"):
                n = len(sc.get("frame_ids") or [])
            rig = plan_rigs.get(s["rig_id"], {})
            label = f"{(rig.get('camera') or {}).get('name') or s['rig_id']}, {_setting_label(rig, s['setting_id'])} ({s['session_id']})"
            out.append({**s, "label": label, "n_frames": n, "n_frames_total": n_total, "ingested": ok,
                        "receipt_sha256": sha_file(d / "human_confirmation.json") if ok else None,
                        "review_command": py_cmd(TOOLS / "clicker_session_v2.py", "review", d)})
        return out

    def finish_review(self, session_dir, reviewer) -> dict:
        """'Finish review' button: ingest + seal one session, then re-check the review step.
        Returns {ok, message, remaining, receipt}. Never raises for a person's mistake."""
        reviewer = str(reviewer or "").strip()
        if not reviewer:
            return {"ok": False, "message": "Please type your name, so the review can be credited.", "remaining": None}
        with self._locked():
            targets = self.review_targets()
            d = str(Path(session_dir).resolve())
            if d not in {str(Path(t["session_dir"]).resolve()) for t in targets}:
                return {"ok": False, "message": "This folder is not one of the sessions to review in this calibration.",
                        "remaining": sum(not t["ingested"] for t in targets)}
            try:
                receipt = self.hooks.ingest(d, reviewer)
            except SystemExit as e:
                return {"ok": False, "remaining": sum(not t["ingested"] for t in targets),
                        "message": _ingest_message(str(e))}
            except Exception as e:
                _log_error("finish_review", e, self.work_dir)
                return {"ok": False, "remaining": sum(not t["ingested"] for t in targets),
                        "message": "Saving the review failed. Your marks are kept; try again, or tell the maintainer."}
            self._run_stage("S5_review", None)
            self._write_checklist()
            remaining = sum(not t["ingested"] for t in self.review_targets())
            return {"ok": True, "remaining": remaining, "receipt": receipt,
                    "message": "Review saved." + (f" {remaining} session(s) left to review." if remaining
                                                  else " All reviews are done: press Continue to calculate.")}

    # ---------------------------------------------------------------- public: checklist
    def _collect_items(self) -> list[dict]:
        items, seen = [], set()
        pc = self.state.get("precheck") or {}
        s1_done = self.stage("S1_board_coverage")["status"] == "done"
        if not s1_done:
            items += pc.get("items", [])
        for sid in STAGES:
            st = self.stage(sid)
            v = st.get("verdict") or {}
            items += v.get("items", [])
            if st["status"] == "failed" and not v.get("items"):
                items.append(item(f"{sid}.failed", sid, "FAIL", f"{STAGE_TITLES[sid]}: stopped",
                                  st.get("message") or "This step failed.", _RETRY_ACTION))
        out = []
        for it in items:
            if it["id"] in seen:
                continue
            seen.add(it["id"])
            out.append(it)
        out.sort(key=lambda i: (LEVEL_ORDER[i["level"]], STAGES.index(i["stage"]) if i["stage"] in STAGES else -1))
        return out

    def checklist(self) -> list[dict]:
        """The checklist: general questions first, then ONE CARD per camera setting (rig + setting; verdict Ready /
        Provisional / Needs more recordings / Not installed, at most 3 short actions in item['card']['actions']),
        then the few other general items. Every entry has the item keys {id, stage, level, title, detail, action}
        (+ optional form/session_dir/path/card). Written to checklist.json and checklist.md; the step-by-step items
        it is made from are in checklist_details.json (see detail_items)."""
        return self._write_checklist()

    def detail_items(self) -> list[dict]:
        """Every step item, worst first (what the cards are made from)."""
        return self._collect_items()

    def _card_inputs(self, plan):
        st = self.state["stages"]
        outs = lambda s: st[s].get("outputs") or {}  # noqa: E731
        pc = self.state.get("precheck") or {}
        settings = (read_json(pc["verdict_path"], {}) if pc.get("verdict_path") else {}).get("settings") or {}
        fits, installs = outs("S6_fit").get("fits") or {}, outs("S7_install").get("installs") or {}
        runs = outs("S2_intrinsics").get("runs") or {}
        clickers = {f"{c['rig_id']}/{c['setting_id']}" for c in plan["clickers"] if c["rig_id"] and c["setting_id"]}
        keys = clickers | {f"{g['rig_id']}/{g['setting_id']}" for g in plan["boards"]} | set(settings) | set(fits)
        finished = st["S7_install"]["status"] in ("done", "skipped", "failed")
        out = {}
        for k in sorted(keys):
            rid, sid = k.split("/", 1)
            if rid not in plan["rigs"]:
                continue
            out[k] = dict(camera=_rig_name(plan, rid), setting=_setting_label(plan["rigs"][rid], sid),
                          precheck=settings.get(k), acceptance=read_json(fits[k]["acceptance_json"]) if k in fits else None,
                          install=installs.get(k), lens_run=runs.get(k), has_clicker=k in clickers, finished=finished)
        return out

    def _write_checklist(self):
        items = self._collect_items()
        plan = self._plan_or_none()
        report = self.work_dir / ("report/index.html" if self.stage("S9_report")["status"] == "done" else "precheck/report.html")
        out = cards.build_checklist(items, self._card_inputs(plan) if plan else {},
                                    report=str(report) if report.is_file() else None)
        head = {"schema": CHECKLIST_SCHEMA, "campaign": self.state["campaign"], "updated": now()}
        write_json(self.work_dir / "checklist.json", {**head, "items": out})
        write_json(self.work_dir / "checklist_details.json", {**head, "items": items})
        atomic_write(self.work_dir / "checklist.md", render_checklist_md(self.state["campaign"], out))
        return out


# ====================================================================== checklist builders

_RETRY_ACTION = ("Press Continue to try again. If it fails again, send the maintainer the file "
                 "docs/error.log and the folder named in the details.")

_LEVEL_WORDS = {"PASS": "OK", "WARN": "Check", "MISSING": "Missing", "FAIL": "Problem"}


def render_checklist_md(campaign, items) -> str:
    lines = [f"# Calibration checklist: {campaign}", ""]
    if not items:
        lines.append("Nothing to report yet.")
    for i in items:
        c = i.get("card")
        lines.append(f"- **{c['verdict'] if c else _LEVEL_WORDS[i['level']]}**: {i['title']}.  ")
        if i.get("detail"):
            lines.append(f"  {i['detail']}  ")
        if c:
            lines += [f"  {n}. {a}  " for n, a in enumerate(c["actions"], 1)]
            if c.get("report"):
                lines.append(f"  Details: {c['report']}")
        else:
            lines.append(f"  *What to do next:* {i['action']}")
    return "\n".join(lines) + "\n"


def _worst(items):
    if not items:
        return "PASS"
    return min((i["level"] for i in items), key=lambda l: LEVEL_ORDER[l])


def _setting_label(rig, sid):
    for s in ((rig or {}).get("camera") or {}).get("settings") or []:
        if s.get("id") == sid:
            return s.get("label") or sid
    return sid or "unknown setting"


def _rig_name(plan, rid):
    rig = plan["rigs"].get(rid) or {}
    return (rig.get("camera") or {}).get("name") or rig.get("label") or rid


REVIEW_SECONDS_2 = {"ai": 1.5, "manual": 3.0}   # T30c review time per picture: with AI pre-marks (2026-11-25 reviews:
                                                # 1.1 s of active time per picture, rounded up), by hand (assumed)
GATED_EXPLANATION = ("'Only the clicks the fit can use' shows just the pictures whose click passed the sound checks "
                     "(clear echo-free sound, heard by both rigs); the calculation uses only these anyway. 'Review "
                     "everything' takes longer but also lets the sound checks themselves be tested later.")


def _count_rows(path):
    if not Path(path).is_file():
        return None
    with Path(path).open(encoding="utf-8", errors="replace") as f:
        return max(0, sum(1 for _ in f) - 1)


def _gated_frames_2(d):
    """T30c (from T29's review scope): (frame order, the gated frame ids in that order, the gated clicks) of a prepared
    session, or None without a gate table. Gated = single_rig_ok, a valid direction, sync mapped and, when another rig
    recorded too, heard by it (precheck_events.csv)."""
    d = Path(d)
    if not (d / "precheck_events.csv").is_file() or not (d / "frames.csv").is_file():
        return None
    truthy = lambda v: str(v).strip().lower() == "true"     # noqa: E731
    with (d / "precheck_events.csv").open(newline="", encoding="utf-8") as fh:
        rd = csv.DictReader(fh)
        if not {"frame_id", "sync_status", "single_rig_ok"} <= set(rd.fieldnames or []):
            return None                 # a gate table without the gate's columns (simulated sessions)
        ev = [r for r in rd
              if r.get("frame_id") and r.get("sync_status") == "mapped" and truthy(r.get("single_rig_ok"))
              and r.get("rough_status") != "impossible_tdoa" and str(r.get("heard_by_other_rig", "")).strip().lower() != "false"]
    with (d / "frames.csv").open(newline="", encoding="utf-8") as fh:
        order = [r["frame_id"] for r in csv.DictReader(fh)]
    keep = {r["frame_id"] for r in ev}
    return order, [x for x in order if x in keep], ev


def _session_order_2(t):
    """T30c: merged sessions in recording order (session 1 = the earliest; the folder breaks ties)."""
    meta = read_json(Path(t["session_dir"]) / "session.json") or {}
    files = meta.get("recorder_files") or []
    date = (files[0].get("bext_date") if files and isinstance(files[0], dict) else None) or meta.get("recording_date") or ""
    return (str(date), str(t["session_dir"]))


def _label_clicker_groups(clickers):
    """Clicker sessions of different rigs with overlapping times were recorded together: they get the same group label
    (T21 cross-checks a pair with the same 'session' label, and the fit's gate then needs the partner rig).
    T30c (user decision 2026-12-07, merge rules rule 6): pairing is by simultaneous recording, NOT by camera setting, so
    A in HS Boost and B in HS On recorded together are paired like an Off/Off pair. Label: the members' settings
    joined by '-' (one setting: as before T30c, e.g. off_01; mixed: e.g. hs_boost-hs_eis_01), numbered per label."""
    groups = []
    for c in clickers:
        g = next((g for g in groups if c["rig_id"] not in g["rigs"] and (_overlap_s(g["first"], c) or 0) > 0), None)
        if g is None:
            g = {"rigs": set(), "first": c, "members": []}
            groups.append(g)
        g["rigs"].add(c["rig_id"])
        g["members"].append(c)
    counts = {}
    for g in groups:
        base = "-".join(dict.fromkeys(slug(m["setting_id"] or "unknown") for m in g["members"]))
        counts[base] = counts.get(base, 0) + 1
        for m in g["members"]:
            m["group"] = f"{base}_{counts[base]:02d}"


def _lens_prior_from_intrinsics(path):
    """The rough pinhole camera T21 wants ({fx, fy, cx, cy, width, height}) from a checkerboard_intrinsics.json.
    It is only used for rough pre-review positions: the selected model's central focal lengths, the image
    centre. Not the file's 'pinhole' block (a diagnostic OpenCV fit that can be far off for wide lenses).
    A file that already has a profile-style 'camera' block is passed as a path. None when nothing fits."""
    d = read_json(path, {}) or {}
    cam = d.get("camera") or {}
    if all(k in cam for k in ("fx", "fy", "cx", "cy")):
        return str(path)
    res = d.get("resolution") or {}
    w, h = res.get("width"), res.get("height")
    sel = d.get("selection") or {}
    cf = (sel.get("variants_central_focal_px") or {}).get(sel.get("selected_variant")) or {}
    if w and h and cf.get("horizontal") and cf.get("vertical"):
        return {"fx": float(cf["horizontal"]), "fy": float(cf["vertical"]), "cx": (w - 1) / 2, "cy": (h - 1) / 2,
                "width": w, "height": h}
    K = (d.get("pinhole") or {}).get("camera_matrix")
    if w and h and K:
        return {"fx": K[0][0], "fy": K[1][1], "cx": K[0][2], "cy": K[1][2], "width": w, "height": h}
    return None


def _unavailable_item(stage, what, blocking=True, level="FAIL", what_plain=None, **kw):
    name = kw.get("what") or what_plain or "a part of the program"
    return item(f"{stage}.unavailable.{slug(what)}", stage, level, f"Not available yet: {name}",
                f"This version of the program is missing {what}.",
                "Nothing you did is wrong and nothing is lost. Tell the maintainer; once the missing part is "
                "installed, press Continue and the run resumes here.", blocking=blocking)


def _ingest_message(text):
    t = text.lower()
    if "undecided" in t:
        n = re.search(r"(\d+) frames", text)
        return (f"{n.group(1) if n else 'Some'} frames are not decided yet. In the review, mark the clicker or "
                "leave the frame unmarked for every frame, then press Finish again.")
    if "split.json" in t or "events.csv" in t or "frames.csv" in t:
        return ("The session files changed after the review started. Press Continue to prepare the session again, "
                "then review it.")
    return "The review could not be saved: " + text[:300]


_STOPPED_PREFIX = re.compile(r"^The fit/install step stopped with an error:\s*")


def _log_message(log):
    """The plain message of T17's fit_install_log.json, without its technical lead-in."""
    msg = None
    for s in (log or {}).get("stages", {}).values():
        if isinstance(s, dict) and s.get("status") not in ("done", "skipped", "not_requested") and s.get("message"):
            msg = s["message"]
            break
    msg = msg or (log or {}).get("message")
    return _STOPPED_PREFIX.sub("", msg) if msg else msg


def _log_error(operation, error, work_dir):
    import traceback
    rec = {"timestamp": now(), "worker": "calibrate_rig", "pid": os.getpid(), "operation": operation,
           "exception_type": type(error).__name__, "exception": str(error),
           "traceback": traceback.format_exc(), "context": {"work_dir": str(work_dir)}}
    try:
        with (REPO / "docs" / "error.log").open("a", encoding="utf-8") as f:
            f.write(json.dumps(rec) + "\n")
    except OSError:
        pass


_NOISE = re.compile(r"juliaup|`release` channel|in your terminal shell to install Julia|You currently have `|"
                    r"^\s*[{}\[\],]*\s*$")


def _is_noise(line) -> bool:
    """Lines that mean nothing to the user as progress (juliaup's update notice, bare JSON punctuation)."""
    return bool(_NOISE.search(line))


def _last_line(path):
    try:
        with open(path, "rb") as f:
            f.seek(0, 2)
            size = f.tell()
            f.seek(max(0, size - 4096))
            lines = [x for x in f.read().decode("utf-8", errors="replace").splitlines() if not _is_noise(x)]
            return lines[-1].strip() if lines else None
    except OSError:
        return None


def _prepare_item(stage, spec, man):
    st = man.get("status")
    msg = man.get("message") or "The preparation gave no result."
    name = f"{Path(spec['videos'][0]).parent.name} ({spec['_rig_id']})"
    if st == "needs_sync":
        return item(f"{stage}.sync.{spec['_session_id']}", stage, "MISSING", f"Sound and video not lined up: {name}",
                    msg, "Open this session's sync page and mark the clap or flash once in the video and in the sound, "
                         "or type the time offset if you know it. Next time, clap once in view of the camera at the start.",
                    form={"kind": "sync", "session_id": spec["_session_id"]}, blocking=True)
    if st == "refused":
        return item(f"{stage}.refused.{spec['_session_id']}", stage, "FAIL", f"Recording cannot be used: {name}",
                    msg, "Follow the advice above, or exclude this session and continue without it.",
                    form={"kind": "exclude_session", "session_id": spec["_session_id"]}, blocking=True)
    return item(f"{stage}.failed.{spec['_session_id']}", stage, "FAIL", f"Preparation failed: {name}", msg,
                _RETRY_ACTION + " You can also exclude this session and continue without it.",
                form={"kind": "exclude_session", "session_id": spec["_session_id"]}, blocking=True)


_VERDICT_LEVEL = {"sufficient": "PASS", "marginal": "WARN", "insufficient": "MISSING",   # pre-check verdicts
                  "ok": "PASS", "missing": "MISSING"}                                    # S3 gate statuses


def _verdict_item(stage, id, label, v, kind):
    verdict = v.get("verdict") or v.get("status")
    level = _VERDICT_LEVEL.get(verdict, "WARN")
    miss = [str(m).rstrip(".") for m in v.get("missing") or []]
    missing = "; ".join(miss[:4]) + (f"; and {len(miss) - 4} more (see the data-check report)" if len(miss) > 4 else "")
    instr = " ".join(map(str, v.get("instructions") or []))
    title = {"PASS": f"Enough {kind}: {label}", "WARN": f"Borderline {kind}: {label}",
             "MISSING": f"Not enough {kind}: {label}"}[level]
    detail = {"PASS": "The recordings cover the picture well enough.",
              "WARN": "You can go on, but the result may be marked provisional.",
              "MISSING": "Recording more is recommended before calibrating."}[level]
    if missing:
        detail += (f" It could still be better: {missing}." if level == "PASS" else f" Missing: {missing}.")
    if level == "PASS":
        action = ("Nothing needed now. To improve it next time: " + instr) if instr else "Nothing to do."
    else:
        action = instr or "Record more as described in the data-check report."
    return item(id, stage, level, title, detail, action, verdict=verdict)


def _precheck_items(verdict, plan):
    items = []
    for key, v in sorted((verdict.get("settings") or {}).items()):
        rid, _, sid = key.partition("/")
        rig = plan["rigs"].get(rid, {})
        label = f"{(rig.get('camera') or {}).get('name') or rid}, {_setting_label(rig, sid)}"
        if (v.get("checkerboard") or {}).get("check_failed"):
            # T30: the check itself stopped (e.g. a worker process died): a failure to retry, not missing data
            items.append(item(f"S1.{key}", "S1_board_coverage", "FAIL", f"The data check stopped: {label}",
                              "The check of the checkerboard videos stopped with an error before it could count the "
                              "board pictures. This says nothing about the videos themselves.",
                              "Press Check my data again. If it stops again, send docs/error.log to the maintainer.",
                              verdict=v.get("verdict")))
            continue
        items.append(_verdict_item("S1_board_coverage", f"S1.{key}", label, v, kind="data"))
    return items


def _join_reasons(reasons, empty="see the report") -> str:
    """Reasons (strings or {reason|message}) as one clause: no empty parts, no doubled full stops."""
    out = []
    for r in reasons or []:
        t = r if isinstance(r, str) else ((r or {}).get("reason") or (r or {}).get("message") or "")
        t = str(t).strip().rstrip(".;").strip()
        if t:
            out.append(t)
    return "; ".join(out) or empty


def _acceptance_item(key, label, acc):
    st = acc.get("status")
    if st == "fitted":
        return item(f"S6.{key}", "S6_fit", "PASS", f"Calibration passed every check: {label}",
                    "The accuracy criteria were met.", "Nothing to do; it will be installed.")
    actions = []
    for a in (str(a).strip() for a in acc.get("actions") or [] if a and str(a).strip()):
        if any(a in b for b in actions):
            continue
        actions = [b for b in actions if b not in a] + [a]
    action = " ".join(a if a.endswith(".") else a + "." for a in actions) + " " if actions else ""
    return item(f"S6.{key}", "S6_fit", "WARN", f"Calibration is provisional: {label}",
                "It did not pass every check: " + _join_reasons(acc.get("reasons")) + ".",
                action + "It is still installed, marked provisional. To improve it, record what the final report "
                "lists under 'what to record next'.")


def _discovery_items(inv, plan, campaign):
    items = []
    S = "S0_discover"
    for m in inv.get("missing_inputs", []):
        items.append(item(f"S0.missing_input.{slug(m)}", S, "FAIL", "A folder was not found", f"{m} does not exist "
                          "(maybe the drive is not connected).", "Connect the drive or pick the folder again.", blocking=True))
    if not inv.files and not inv.get("missing_inputs"):
        items.append(item("S0.empty", S, "FAIL", "No files found", "The chosen folders contain no files.",
                          "Pick the folders that hold the camera videos and sound recordings.", blocking=True))
    skipped = inv.skipped_files
    if skipped:
        names = _skipped_summary(skipped)
        items.append(item("S0.skipped", S, "PASS" if all(f.get("reason") != "could not be read" for f in skipped) else "WARN",
                          f"{len(skipped)} file(s) are not videos or sound recordings and were ignored", names,
                          "Nothing to do, unless one of them is a recording: then check that the file is complete "
                          "(copy it again from the camera or recorder).", files=[f["path"] for f in skipped]))
    counts = inv["counts"]
    items.append(item("S0.found", S, "PASS", f"{counts['video_files']} video file(s) and {counts['audio_files']} sound file(s) found",
                      f"They form {counts['recordings']} recording(s) in {counts['sessions']} folder group(s).",
                      "Check the list in 'Recordings' if you expected more."))
    rigs = plan["rigs"]
    # cameras without a rig
    unknown = {}
    for rid, a in plan["videos"].items():
        rec = inv.recording(rid)
        if a["rig_id"] is None:
            unknown.setdefault(rec["camera_key"], []).append(rec)
    for key, recs in sorted(unknown.items()):
        best, aud = _template_source(inv, recs)
        ident = best.get("identity") or {}
        items.append(item(f"S0.camera.{slug(key)}", S, "MISSING", "Unknown camera: please name it",
                          f"{len(recs)} video recording(s) come from a camera this program does not know "
                          f"({_describe_camera(ident)}), e.g. {best['names'][0]}.",
                          "Open 'Rig settings' and either pick the rig this camera belongs to, or create a new rig: "
                          "give the camera a name and enter the positions of the sound recorder's sensors.",
                          blocking=True, form={"kind": "new_rig", "camera_key": key,
                                               "template": new_rig_template(ident, n_channels=aud),
                                               "recordings": [r["id"] for r in recs]}))
    for rid, a in sorted(plan["videos"].items()):
        if a["rig_id"] and not a["setting_id"]:
            rec = inv.recording(rid)
            items.append(item(f"S0.setting.{slug(rid)}", S, "MISSING", f"Which camera setting is {rec['names'][0]}?",
                              a["problem"] or "Its recording mode matches no single setting of the rig.",
                              "Pick the setting for this video in 'Recordings', or add the setting in 'Rig settings'.",
                              blocking=True, form={"kind": "pick_setting", "recording_id": rid, "rig_id": a["rig_id"],
                                                   "choices": [s["id"] for s in rigs[a["rig_id"]]["camera"]["settings"]]}))
        rec = inv.recording(rid)
        if not rec.get("consistent", True):
            items.append(item(f"S0.inconsistent.{slug(rid)}", S, "WARN", f"Settings change inside {rec['names'][0]}",
                              "The parts of this recording do not all have the same camera settings.",
                              "Check the camera; the first part's setting is used."))
    for n in inv.get("notes", []):
        if n["kind"] == "audio_only":
            items.append(item(f"S0.audio_only.{slug(n['folder'])}", S, "WARN", f"Sound without video in {Path(n['folder']).name}",
                              "This folder has sound recordings but no camera video, so it cannot be used.",
                              "Put the camera video of the same session in this folder, or ignore this message."))
        elif n["kind"] == "unused_audio":
            items.append(item(f"S0.unused_audio.{slug(n['audio'][0])}", S, "PASS",
                              f"Sound file not used: {inv.recording(n['audio'][0])['names'][0]} "
                              f"(in {Path(n['folder']).parent.name}/{Path(n['folder']).name})",
                              "It was recorded at a different time from the videos in its folder.",
                              "Nothing to do, unless it belongs to a video: then check the recorder's clock."))
        elif n["kind"] == "pairing_guess":
            items.append(item(f"S0.pairing.{slug(n['video'])}", S, "WARN",
                              f"Sound and video matched by guess in {Path(n['folder']).name}",
                              f"The camera and recorder times do not overlap; matched by: {n['how']}.",
                              "Check that the right sound file goes with the video; set the clocks of both devices next time."))
    # array and sync checks on clicker sessions
    for c in plan["clickers"]:
        if not c["rig_id"]:
            continue
        rig = rigs[c["rig_id"]]
        nch = ((rig.get("array") or {}).get("recorder") or {}).get("n_channels")
        need = max(s["recorder_channel"] for s in rig["array"]["sensors"])
        have = c["audio_channels"]
        if have is not None and (have < need or (nch and have != nch)):
            items.append(item(f"S0.channels.{c['session_id']}", S, "FAIL", f"Wrong number of sound channels in {Path(c['folder']).name}",
                              f"The sound file has {have} channel(s), but the rig expects {nch or need}.",
                              "Check that you picked the right rig and sound file, or fix the channel numbers in 'Rig settings'.",
                              blocking=True))
        sync = c.get("sync") or rig.get("sync") or {}
        if sync.get("method", "camera_audio") == "camera_audio" and c["video_has_audio"] is False:
            items.append(item(f"S0.sync.{c['session_id']}", S, "MISSING", f"No camera sound to line up {Path(c['folder']).name}",
                              "The video has no sound track, so it cannot be lined up with the sound recorder automatically.",
                              "Mark a clap or flash once in the video and the sound, or type the time offset. "
                              "Next time, clap once in view of the camera at the start.",
                              blocking=True, form={"kind": "sync", "session_id": c["session_id"]}))
    have_board = {(g["rig_id"], g["setting_id"]) for g in plan["boards"]}
    have_click = {(c["rig_id"], c["setting_id"]) for c in plan["clickers"] if c["rig_id"] and c["setting_id"]}
    record_board = ("(still in each corner and edge, plus one slow sweep across the whole picture, including the "
                    "bottom), and add that folder.")
    for rid, sid in sorted(have_click - have_board):
        donor = campaign._borrowable_lens(plan, {f"{g['rig_id']}/{g['setting_id']}": True for g in plan["boards"]}, rid, sid) \
            if campaign.options.get("borrow_lens", True) else None
        label = f"{_rig_name(plan, rid)}, {_setting_label(rigs[rid], sid)}"
        if donor:
            drid, dsid = donor.split("/")
            items.append(item(f"S0.no_board.{rid}/{sid}", S, "WARN", f"No checkerboard video for {label}",
                              f"The lens measured on {_rig_name(plan, drid)} in the same setting will be used instead, "
                              "so this calibration will be marked provisional.",
                              f"For a full calibration, record the checkerboard with {_rig_name(plan, rid)} in this "
                              "setting " + record_board))
        else:
            items.append(item(f"S0.no_board.{rid}/{sid}", S, "MISSING", f"No checkerboard video for {label}",
                              "The lens of this setting cannot be measured from these folders, so this camera "
                              "setting cannot be calibrated yet.",
                              "Record the checkerboard in this setting " + record_board))
    for rid, sid in sorted(have_board - have_click):
        items.append(item(f"S0.no_clicker.{rid}/{sid}", S, "WARN",
                          f"Checkerboard but no clicker recording for {_rig_name(plan, rid)}, {_setting_label(rigs[rid], sid)}",
                          "The lens can be measured, but the direction of the sounds cannot be calibrated in this setting.",
                          "Record the clicker in this setting if you use it for observations."))
    if not plan["clickers"] and inv.files:
        items.append(item("S0.no_clicker_sessions", S, "MISSING", "No clicker recording found",
                          "A clicker recording is a folder with the camera video and the sound recorder's file(s).",
                          "Add the folder with the clicker video and sound, or record one."))
    for rid, meta in sorted(campaign.state["rigs"].items()):
        rig = rigs.get(rid, {})
        items.append(item(f"S0.rig.{rid}", S, "PASS", f"Rig: {rig.get('label') or (rig.get('camera') or {}).get('name') or rid}",
                          "Known rig (preset)." if meta["source"] == "preset" else "Rig entered by you.",
                          "Nothing to do, unless this is the wrong rig: then change it in 'Rig settings'."))
    return items


def _skipped_summary(skipped, limit=12) -> str:
    """'Notes.txt (4 files), GoPro_setting.txt, .DS_Store: not a video or sound file ...', grouped by reason."""
    by_reason = {}
    for f in skipped:
        by_reason.setdefault(f.get("reason") or "not usable", []).append(f["name"])
    parts = []
    for reason, names in by_reason.items():
        counts = {}
        for n in names:
            counts[n] = counts.get(n, 0) + 1
        shown = [f"{n} ({k} files)" if k > 1 else n for n, k in list(counts.items())[:limit]]
        more = f" and {len(counts) - limit} more" if len(counts) > limit else ""
        parts.append(", ".join(shown) + more + f": {reason}")
    return "; ".join(parts) + "."


def _folder_setting(folder, rig):
    """The rig setting of the first video in `folder` (None when unknown or ambiguous)."""
    try:
        mi = _media_identity()
        for f in sorted(Path(folder).iterdir()):
            if f.is_file():
                rec = mi.identify(str(f))
                if rec.get("kind") == "video":
                    return mi.match_rig(rec, rig).get("setting_id")
    except OSError:
        return None
    return None


def rig_core_sha(rig) -> str:
    """Hash of a rig without the fields that do not change preparation or review (mount date, remount flag)."""
    r = copy.deepcopy(rig or {})
    m = dict(r.get("mount") or {})
    m.pop("mounted_on", None)
    m.pop("remount_declared", None)
    r["mount"] = m
    return hash_obj(r)


def _template_source(inv, recs):
    """(video recording, recorder channel count) to prefill the rig wizard for one unknown camera.
    Prefers a video paired with a recorder file (clicker session), then one with its own sound track;
    a silent checkerboard video would otherwise give a 'clap' sync and no channel count."""
    paired = {}
    for s in inv.sessions:
        if s["kind"] == "clicker":
            for v in s["videos"]:
                chans = [inv.recording(a).get("channels") for a in s["audio"]]
                chans = [c for c in chans if c]
                if chans:
                    paired[v] = max(chans)
    for r in recs:
        if r["id"] in paired:
            return r, paired[r["id"]]
    for r in recs:
        if r.get("has_audio"):
            return r, None
    return recs[0], None


def _describe_camera(ident):
    co = ((ident.get("camera_identity") or {}).get("container")) or {}
    bits = [x for x in (co.get("make"), co.get("model")) if x]
    bits.append(f"{co.get('width')}x{co.get('height')}, {co.get('fps')} frames per second")
    if co.get("serial"):
        bits.append(f"serial {co['serial']}")
    return ", ".join(bits)


# ====================================================================== open_campaign

def open_campaign(work_dir=None, paths=None, rig=None, options=None) -> Campaign:
    """Open (or create) a campaign. `paths`: folders/files with the recordings (required for a new one);
    `rig`: a rig file path, dict, preset id or a list of them; `options`: see DEFAULT_OPTIONS.
    The default work dir is $CALF_ROOT/upload/results/calibrate_rig/<campaign>/."""
    options = dict(options or {})
    if "prelabel" in options:
        options["prelabel"] = _prelabel_choice(options["prelabel"])
    if work_dir is None:
        if not paths:
            raise ValueError("Choose the folders with your recordings first.")
        if options.get("campaign"):
            work_dir = default_work_root() / slug(options["campaign"], 100)
        else:
            work_dir, _ = find_campaign_dir(default_work_root(), paths)
    work_dir = Path(work_dir).expanduser().resolve()
    for p in paths or []:
        if _is_within(work_dir, Path(p)):
            raise ValueError("The work folder is inside one of your recording folders. Choose a work folder "
                             "somewhere else: the program never writes into the recording folders.")
    state = read_json(work_dir / "state.json")
    if state is None:
        if not paths:
            raise ValueError(f"There is no calibration in {work_dir} yet. Choose the folders with your recordings.")
        state = {"schema": STATE_SCHEMA, "campaign": options.get("campaign") or work_dir.name,
                 "created": now(), "updated": now(), "work_dir": str(work_dir),
                 "paths": [], "options": dict(DEFAULT_OPTIONS), "rigs": {},
                 "overrides": {"cameras": {}, "settings": {}, "sync": {}, "excluded_sessions": []},
                 "stages": {s: _new_stage() for s in STAGES}, "precheck": None, "jobs": []}
        state["options"]["campaign"] = state["campaign"]
    elif state.get("schema") != STATE_SCHEMA:
        raise ValueError(f"{work_dir}/state.json is not a calibrate_rig campaign.")
    if paths:
        state["paths"] = [str(Path(p).expanduser().resolve()) for p in paths]
    for k, v in options.items():
        if k not in DEFAULT_OPTIONS:
            raise ValueError(f"unknown option {k}")
        state["options"][k] = v
    work_dir.mkdir(parents=True, exist_ok=True)
    c = Campaign(work_dir, state)
    if not c.is_busy():
        c._recover_interrupted()
    c.save()
    for r in (rig if isinstance(rig, (list, tuple)) else ([rig] if rig is not None else [])):
        res = c.set_rig(r)
        if res["problems"]:
            raise ValueError("The rig settings have problems: " + " ".join(res["problems"]))
    return c


# ====================================================================== background runs (separate process)

RUN_SCHEMA = "calibrate_rig/run/1"
_RUN_ACTIONS = ("precheck", "advance")


def _runs_dir(work_dir) -> Path:
    return Path(work_dir).resolve() / "runs"


class BackgroundRun:
    """A precheck/advance running in its own process (started by launch()). The status file
    <work>/runs/<run_id>.json is written atomically by the worker; poll() reads it."""

    def __init__(self, work_dir, run_id):
        self.work_dir = Path(work_dir).resolve()
        self.run_id = run_id
        self.status_path = _runs_dir(work_dir) / f"{run_id}.json"
        self.log_path = _runs_dir(work_dir) / f"{run_id}.log"
        self.pid_path = _runs_dir(work_dir) / f"{run_id}.pid"

    def _read(self):
        for _ in range(20):
            try:
                return json.loads(self.status_path.read_text(encoding="utf-8"))
            except FileNotFoundError:
                return None
            except (ValueError, PermissionError):  # a half-visible file on some OSes: try again
                time.sleep(0.05)
        return None

    def poll(self) -> dict:
        """{run_id, action, state: starting|running|done|failed|busy|cancelled, pid, started, finished,
        progress, result, message, detail}. A worker that died without finishing reads as failed."""
        st = self._read() or {"schema": RUN_SCHEMA, "run_id": self.run_id, "state": "starting"}
        if st.get("pid") is None:
            st.update(read_json(self.pid_path) or {})
        if st.get("state") in ("starting", "running"):
            pid = st.get("pid")
            if pid and not _pid_alive(pid, st.get("pid_create_time")):
                st = self._read() or st          # it may have finished between the two reads
                if st.get("state") in ("starting", "running"):
                    st.update(state="failed", finished=now(),
                              message="The calculation stopped unexpectedly (the computer may have run out of "
                                      "memory or been restarted). Press Continue to run it again.",
                              detail=f"worker pid {pid} is gone; log {self.log_path}")
                    write_json(self.status_path, st)
        return st

    def wait(self, timeout=None, poll_s=0.5) -> dict:
        t0 = time.monotonic()
        while True:
            st = self.poll()
            if st.get("state") not in ("starting", "running"):
                return st
            if timeout is not None and time.monotonic() - t0 > timeout:
                return st
            time.sleep(poll_s)

    def cancel(self) -> dict:
        """Stop the worker and everything it started (Julia, ffmpeg, ...). The campaign can be resumed."""
        st = self.poll()
        if st.get("state") == "starting" and st.get("pid") is None:
            time.sleep(1.0)
            st = self.poll()
        pid = st.get("pid")
        if st.get("state") in ("starting", "running") and pid and _pid_alive(pid, st.get("pid_create_time")):
            import psutil
            try:
                root = psutil.Process(pid)
                rcj.kill_tree([root] + root.children(recursive=True))
            except psutil.Error:
                pass
            st = self._read() or st
            st.update(state="cancelled", finished=now(), message="Stopped. Press Continue to resume from where it stopped.")
            write_json(self.status_path, st)
            # the stage the worker was in is left 'running' with no lock holder: mark it interrupted
            c = open_campaign(self.work_dir)
            if not c.is_busy():
                c._recover_interrupted()
        return st


def _pid_alive(pid, create_time=None) -> bool:
    import psutil
    try:
        p = psutil.Process(pid)
        if create_time is not None and abs(p.create_time() - create_time) > 1.0:
            return False                 # the pid was reused by another program
        return p.is_running() and p.status() != psutil.STATUS_ZOMBIE
    except psutil.Error:
        return False


def launch(work_dir, action="advance", until=None, force=False) -> BackgroundRun:
    """Start `precheck` or `advance` for an existing campaign in a separate, detached process.
    Raises CampaignBusy at once when the campaign is running; ValueError for a bad action/campaign."""
    if action not in _RUN_ACTIONS:
        raise ValueError(f"action must be one of {_RUN_ACTIONS}")
    if until is not None and until not in STAGES:
        raise ValueError(f"until must be one of {STAGES}")
    work_dir = Path(work_dir).resolve()
    if read_json(work_dir / "state.json") is None:
        raise ValueError(f"There is no calibration in {work_dir} yet. Choose the folders with your recordings.")
    if campaign_busy(work_dir):
        raise CampaignBusy(BUSY_MESSAGE)
    run_id = _dt.datetime.now().strftime("%Y%m%dT%H%M%S%f") + f"_{action}"
    run = BackgroundRun(work_dir, run_id)
    run.status_path.parent.mkdir(parents=True, exist_ok=True)
    write_json(run.status_path, {"schema": RUN_SCHEMA, "run_id": run_id, "action": action, "until": until,
                                 "state": "starting", "pid": None, "started": now(), "finished": None,
                                 "progress": None, "result": None, "message": "Starting.", "detail": None})
    cmd = py_cmd(Path(__file__).resolve(), "_worker", "--work-dir", work_dir, "--action", action,
                 "--status", run.status_path)
    if until:
        cmd += ["--until", until]
    if force:
        cmd.append("--force")
    flags = (dict(creationflags=subprocess.CREATE_NEW_PROCESS_GROUP | getattr(subprocess, "CREATE_NO_WINDOW", 0))
             if os.name == "nt" else dict(start_new_session=True))
    with run.log_path.open("ab") as log:
        proc = subprocess.Popen(cmd, cwd=REPO, stdout=log, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL, **flags)
    import psutil
    try:
        ct = psutil.Process(proc.pid).create_time()
    except psutil.Error:
        ct = None
    # the launcher never rewrites the status file (the worker owns it): the pid goes beside it
    write_json(run.pid_path, {"pid": proc.pid, "pid_create_time": ct})
    return run


def latest_run(work_dir) -> BackgroundRun | None:
    """The most recent background run of a campaign (to re-attach after the app restarts)."""
    d = _runs_dir(work_dir)
    files = sorted(p for p in d.glob("*.json")) if d.is_dir() else []
    return BackgroundRun(work_dir, files[-1].stem) if files else None


def _cli_worker(argv):
    ap = argparse.ArgumentParser(prog="calibrate_rig.py _worker")
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--action", choices=_RUN_ACTIONS, required=True)
    ap.add_argument("--status", required=True)
    ap.add_argument("--until", choices=STAGES)
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args(argv)
    path = Path(a.status)
    st = read_json(path) or {"schema": RUN_SCHEMA, "run_id": path.stem, "action": a.action}
    import psutil
    st.update(state="running", pid=os.getpid(), pid_create_time=psutil.Process().create_time(), message="Running.")
    write_json(path, st)
    last = [0.0]
    lock = threading.Lock()

    def on_progress(p):
        with lock:
            st["progress"] = {k: p.get(k) for k in ("stage", "message", "fraction")}
            t = time.monotonic()
            if t - last[0] >= 0.5:
                last[0] = t
                write_json(path, st)

    try:
        c = open_campaign(a.work_dir)
        if a.action == "precheck":
            v = c.precheck(on_progress=on_progress, force=a.force)
            pc = c.state.get("precheck") or {}
            result = {"settings": {k: x.get("verdict") for k, x in (v.get("settings") or {}).items()},
                      "report_path": pc.get("report_path"), "verdict_path": pc.get("verdict_path"),
                      "items": v.get("items", []), "status": pc.get("status")}
            ok = pc.get("status") == "done"
        else:
            result = c.advance(until=a.until, on_progress=on_progress)
            ok = not result.get("failed")
        st.update(state="done", result=result, finished=now(),
                  message="Finished." if ok else "Finished with problems: see the checklist.")
    except CampaignBusy as e:
        st.update(state="busy", finished=now(), message=str(e))
    except ValueError as e:
        st.update(state="failed", finished=now(), message=str(e))
    except Exception as e:  # noqa: BLE001
        _log_error(f"worker {a.action}", e, a.work_dir)
        st.update(state="failed", finished=now(), detail=f"{type(e).__name__}: {e}",
                  message="An unexpected error stopped the calculation. The details were saved for the maintainer.")
    write_json(path, st)
    return 0 if st["state"] == "done" else 1


def _cli_call(argv):
    """calibrate_rig.py _call MODULE FUNC --kwargs K.json --out R.json [--progress P.jsonl --progress-kw NAME]"""
    ap = argparse.ArgumentParser(prog="calibrate_rig.py _call")
    ap.add_argument("module")
    ap.add_argument("func")
    ap.add_argument("--kwargs", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--progress")
    ap.add_argument("--progress-kw")
    a = ap.parse_args(argv)
    kwargs = read_json(a.kwargs) or {}
    if a.progress and a.progress_kw:
        kwargs[a.progress_kw] = _progress_writer(a.progress)
    import importlib
    try:
        res = getattr(importlib.import_module(a.module), a.func)(**kwargs)
    except Exception as e:  # noqa: BLE001  (the parent reads the error; the job runner logs it)
        import traceback
        write_json(a.out, {"error": f"{type(e).__name__}: {e}", "traceback": traceback.format_exc()})
        raise
    write_json(a.out, {"result": res if isinstance(res, (dict, list, str, int, float, bool, type(None))) else str(res)})
    return 0


# ====================================================================== CLI

def _cli_image_circle(argv):
    ap = argparse.ArgumentParser(prog="calibrate_rig.py _image-circle")
    ap.add_argument("run_dir")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    import image_circle
    s = image_circle.process_run(a.run_dir, dry_run=True)
    if s.get("found") and s.get("image_circle"):
        # image circle by DETECTION (black corners present), not by the mode name
        image_circle.write_image_circle(a.run_dir, s["image_circle"])
        s["written"] = True
    write_json(a.out, s)
    print(json.dumps({"found": s.get("found"), "written": s.get("written")}))
    return 0


def _print_progress(p):
    frac = p.get("fraction")
    pct = f"{100 * frac:5.1f}% " if isinstance(frac, (int, float)) else ""
    print(f"[{p.get('stage')}] {pct}{p.get('message')}", file=sys.stderr, flush=True)


def _print_checklist(c):
    print(render_checklist_md(c.state["campaign"], c.checklist()))


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if argv[:1] == ["_image-circle"]:
        return _cli_image_circle(argv[1:])
    if argv[:1] == ["_worker"]:
        return _cli_worker(argv[1:])
    if argv[:1] == ["_call"]:
        return _cli_call(argv[1:])
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("discover", help="print the inventory (writes nothing)")
    d.add_argument("paths", nargs="+")
    d.add_argument("--json", action="store_true", help="full JSON instead of the summary")
    for name in ("precheck", "run"):
        p = sub.add_parser(name)
        p.add_argument("paths", nargs="*")
        p.add_argument("--work-dir")
        p.add_argument("--campaign")
        p.add_argument("--rig", action="append", help="rig.json path or preset id (repeatable)")
        p.add_argument("--pattern", help="checkerboard inner corners, e.g. 9x6")
        p.add_argument("--prelabel", choices=["default", "off"])
        p.add_argument("--prelabel-harness")
        p.add_argument("--prelabel-model")
        p.add_argument("--prelabel-effort")
        p.add_argument("--registry", help="install into this registry file/dir instead of the default")
        p.add_argument("--no-smoke", action="store_true", help="skip the optional S8 test run (the default)")
        p.add_argument("--smoke", nargs="?", const="clicker", default=None, metavar="FOLDER",
                       help="run the optional S8 test on FOLDER (a dolphin recording; without FOLDER: the clicker folders)")
        p.add_argument("--smoke-mode", choices=["spotcheck", "full"], help="default: spotcheck (dots on about 30 frames)")
        p.add_argument("--smoke-method", help="spot check localization method (default Impulse6_srpPhat)")
        p.add_argument("--smoke-n", type=int, help="spot check: number of pictures (default 30)")
        p.add_argument("--smoke-force", action="store_true",
                       help="spot check: use the new profile although the recording's date or setting differs")
        p.add_argument("--shared-board-detection", action="store_true",
                       help="shared workers for checkerboard detection (~3%% faster, not bit-repeatable); "
                            "default: one fresh process per frame")
        p.add_argument("--sampled-board-frames", action="store_true",
                       help="T30: the earlier 3 frames/s board sampling instead of the dense scan + coverage picker")
        p.add_argument("--board-scan-step", type=int, default=None,
                       help="T30: dense board scan: every k-th frame (default 3; 1 = every frame)")
        p.add_argument("--extra-session", action="append", default=None, metavar="SESSION_DIR",
                       help="T30c: a sealed clicker session of an earlier calibration, fitted together with this "
                            "calibration's sessions of the same rig and setting (repeatable)")
        p.add_argument("--merge-sessions", choices=["auto", "on", "off"], default=None,
                       help="T30c: fit all reviewed sessions of a rig and setting together (auto: the GoPro + D3 presets)")
        p.add_argument("--simulate", action="store_true", help="fake stage outputs (testing only)")
        if name == "run":
            p.add_argument("--until", choices=STAGES)
    for name in ("status", "checklist"):
        p = sub.add_parser(name)
        p.add_argument("--work-dir", required=True)
    f = sub.add_parser("finish-review")
    f.add_argument("--work-dir", required=True)
    f.add_argument("session_dir")
    f.add_argument("--reviewer", required=True)
    a = ap.parse_args(argv)

    if a.cmd == "discover":
        inv = discover(a.paths, on_progress=_print_progress)
        if a.json:
            print(json.dumps(inv, indent=1, default=str))
        else:
            print(json.dumps({"counts": inv["counts"], "sessions": [{k: s[k] for k in ("id", "kind", "videos", "audio")}
                                                                    for s in inv.sessions],
                              "skipped": [(f["name"], f["reason"]) for f in inv.skipped_files]}, indent=1))
        return 0
    if a.cmd in ("precheck", "run"):
        opts = {}
        if a.campaign:
            opts["campaign"] = a.campaign
        if a.pattern:
            opts["pattern"] = a.pattern
        if a.prelabel_harness or a.prelabel_model or a.prelabel_effort:
            opts["prelabel"] = {"harness": a.prelabel_harness, "model": a.prelabel_model, "effort": a.prelabel_effort}
        elif a.prelabel:
            opts["prelabel"] = a.prelabel
        if a.registry:
            opts["registry"] = a.registry
        if a.no_smoke:
            opts["smoke"] = False
        elif getattr(a, "smoke", None):
            opts["smoke"] = True if a.smoke == "clicker" else a.smoke
        for key in ("smoke_mode", "smoke_method", "smoke_n"):
            if getattr(a, key, None) is not None:
                opts[key] = getattr(a, key)
        if getattr(a, "smoke_force", False):
            opts["smoke_force"] = True
        if getattr(a, "shared_board_detection", False):
            opts["isolated_board_detection"] = False
        if getattr(a, "extra_session", None):
            opts["extra_sessions"] = [str(Path(x).expanduser().resolve()) for x in a.extra_session]
        if getattr(a, "merge_sessions", None):
            opts["merge_sessions"] = {"auto": "auto", "on": True, "off": False}[a.merge_sessions]
        if getattr(a, "sampled_board_frames", False):
            opts["board_scan"] = "sampled"
        if getattr(a, "board_scan_step", None):
            opts["board_scan_step"] = a.board_scan_step
        if a.simulate:
            opts["simulate"] = True
        c = open_campaign(a.work_dir, a.paths or None, rig=a.rig, options=opts)
        print(f"work dir: {c.work_dir}", file=sys.stderr)
        if a.cmd == "precheck":
            v = c.precheck(on_progress=_print_progress)
            print(json.dumps({"report": (c.state.get("precheck") or {}).get("report_path"),
                              "settings": {k: x.get("verdict") for k, x in (v.get("settings") or {}).items()}}, indent=1))
        else:
            st = c.advance(until=a.until, on_progress=_print_progress)
            print(json.dumps({s["id"]: s["status"] for s in st["stages"]}, indent=1))
        _print_checklist(c)
        return 0
    c = open_campaign(a.work_dir)
    if a.cmd == "status":
        print(json.dumps(c.status(), indent=1, default=str))
    elif a.cmd == "checklist":
        _print_checklist(c)
    else:
        r = c.finish_review(a.session_dir, a.reviewer)
        print(r["message"])
        return 0 if r["ok"] else 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
