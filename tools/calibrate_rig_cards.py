"""The calibrate_rig checklist as ONE CARD PER CAMERA SETTING (rig + setting), plus a few general items.

A card has one verdict (VERDICTS), a one-sentence summary and at most 3 short actions (each under 200 characters);
the details stay in the data-check and final reports. The driver's step items are the input: an item belongs to a
card when its id names the card's '<rig_id>/<setting_id>'; every other item that needs attention stays as a general
item (questions, unknown cameras, missing tools, the review). Data-check items are replaced by the card as soon as a
fit or an install exists for that setting.

Cards keep the item keys {id, stage, level, title, detail, action} (action = the actions joined) so any item list
renderer shows them; `card` holds {rig_id, setting_id, verdict, actions, report}.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

VERDICTS = {"ready": ("Ready", "PASS"), "provisional": ("Provisional", "WARN"),
            "more": ("Needs more recordings", "MISSING"), "not_installed": ("Not installed", "WARN"),
            "failed": ("Not installed", "FAIL")}
LEVEL_ORDER = {"FAIL": 0, "MISSING": 1, "WARN": 2, "PASS": 3}
MAX_ACTIONS = 3
MAX_ACTION_CHARS = 200

REGION_WORDS = {"top_left": "top-left", "top_centre": "top-centre", "top_right": "top-right", "mid_left": "middle-left",
                "centre": "centre", "mid_right": "middle-right", "bottom_left": "bottom-left",
                "bottom_centre": "bottom-centre", "bottom_right": "bottom-right"}
_ROWS = (("top", ("top_left", "top_centre", "top_right")), ("middle", ("mid_left", "centre", "mid_right")),
         ("bottom", ("bottom_left", "bottom_centre", "bottom_right")))


def regions_phrase(names) -> str:
    """'the bottom third and the top-left part' (whole rows are named as thirds)."""
    names = [n for n in REGION_WORDS if n in set(names or [])]
    parts = []
    for word, row in _ROWS:
        if all(n in names for n in row):
            parts.append(f"the {word} third")
            names = [n for n in names if n not in row]
    if names:
        words = [REGION_WORDS[n] for n in names]
        parts.append("the " + (words[0] if len(words) == 1 else ", ".join(words[:-1]) + " and " + words[-1])
                     + (" parts" if len(words) > 1 else " part"))
    return " and ".join(parts) or "every part"


# ---------------------------------------------------------------- short actions (each < 200 characters)

def board_own(camera):
    return (f"Film the checkerboard with {camera} in this setting: hold it still for 3 s in every corner and edge, "
            "then sweep it slowly across the whole picture.")


def board_regions(regions):
    return (f"Film the checkerboard again in this setting: hold it still for 3 s in {regions_phrase(regions)} "
            "of the picture, then sweep it slowly across that area.")


def clicker_regions(regions):
    return (f"Record the clicker again: click 5 to 10 times in {regions_phrase(regions)} of the picture, "
            "at about 1 m and 3 m, away from walls and the surface.")


CLICKER_NEW = ("Record a new clicker session in open water, 1 to 4 m from the array, with the clicker held still at "
               "many places in the picture (top, bottom, corners).")
CLICKER_NONE = ("Record a clicker session in this setting: the clicker held still at many places in the picture, "
                "1 to 4 m from the array, with camera and recorder running.")
MOUNT = "If the camera or the array was re-mounted, say so in Rig settings with the date; otherwise check that the mount is tight."
RETIRE = ("Ask the person who manages the calibrations to retire the earlier calibration, or declare a re-mount "
          "with its date in Rig settings, then press Continue.")
RETRY = "Press Continue to try again. If it fails again, send docs/error.log to the maintainer."
CHECK_AGAIN = "Press Check my data again. If it stops again, send docs/error.log to the maintainer."
MOUNT_DATE = "Correct the re-mount date in Rig settings (it must be before the clicker recordings), or untick it."
CONTINUE = "Press Continue in step 3 to calculate it."


def _short(text, limit=MAX_ACTION_CHARS):
    text = " ".join(str(text).split())
    return text if len(text) < limit else text[:limit - 2].rsplit(" ", 1)[0] + " …"


# ---------------------------------------------------------------- card building

def _belongs(item_id, key):
    return re.search(r"(^|\.)" + re.escape(key) + r"(\.|$)", item_id) is not None


def _read(path):
    try:
        return json.loads(Path(path).read_text(encoding="utf-8")) if path else None
    except (OSError, ValueError):
        return None


def _criteria(acc):
    return {c.get("id"): c for c in (acc or {}).get("criteria") or [] if c.get("result") == "fail"}


def _reasons(fail, camera_other):
    words = []
    if "lens_coverage" in fail:
        v = fail["lens_coverage"].get("value") or {}
        if camera_other or (v.get("lens_camera_key") and v.get("lens_camera_key") != v.get("camera_key")):
            words.append("the lens was measured on another camera")      # (its own board covers the picture too)
        elif v.get("low_regions"):
            words.append("the checkerboard misses part of the picture")
    if "heldout_accuracy" in fail:
        v = fail["heldout_accuracy"].get("value") or {}
        d = v.get("leave_block_out_median_deg") if v.get("statistic") == "leave_block_out" else v.get("heldout_penalized_median_deg")
        words.append(f"it misses the clicker by {d:.1f}° on clicks it was not fitted to" if isinstance(d, (int, float))
                     else "it is not accurate enough on clicks it was not fitted to")
    if "beats_baseline" in fail:
        words.append("it is not better than the uncalibrated array")
    if "clicker_regions" in fail:
        words.append("the clicks do not cover enough of the picture")
    if "rotation_stability" in fail:
        a = (fail["rotation_stability"].get("value") or {}).get("angle_deg")
        words.append(f"the camera angle changed by {a:.1f}° since the last calibration" if isinstance(a, (int, float))
                     else "the camera angle changed since the last calibration")
    for k, c in fail.items():
        if k not in ("lens_coverage", "heldout_accuracy", "beats_baseline", "clicker_regions", "rotation_stability"):
            words.append((c.get("title") or k).rstrip(".").lower())
    return words


def _recording_actions(camera, *, own_board, board_low, clicker_new, clicker_low, no_clicker, mount):
    acts = []
    if not own_board:
        acts.append(board_own(camera))
    elif board_low:
        acts.append(board_regions(board_low))
    if no_clicker:
        acts.append(CLICKER_NONE)
    elif clicker_new:
        acts.append(CLICKER_NEW)
    elif clicker_low:
        acts.append(clicker_regions(clicker_low))
    if mount:
        acts.append(MOUNT)
    return acts


def build_card(key, camera, setting, *, items, precheck=None, acceptance=None, install=None, lens_run=None,
               has_clicker=True, finished=False, report=None):
    """One card. items: the step items of this (rig, setting); precheck: its entry of the data check verdict;
    acceptance / install: T17's acceptance.json / the driver's install record; lens_run: its own S2 lens (None
    when the lens is borrowed or missing); finished: the run is past the install step."""
    rid, sid = key.split("/", 1)
    fails = [i for i in items if i["level"] == "FAIL"]
    fail = _criteria(acceptance)
    pc = precheck or {}
    board_low = ((pc.get("checkerboard") or {}).get("low_regions") or []) if not acceptance else \
        ((fail.get("lens_coverage") or {}).get("value") or {}).get("low_regions") or []
    clicker_low = ((pc.get("clicker") or {}).get("thin_regions") or []) if not acceptance else \
        ((fail.get("clicker_regions") or {}).get("value") or {}).get("thin_regions") or []
    # its own lens: measured (S2), or (before any fit) a checkerboard video the data check found
    # T30b: before the data check, a setting is not told to film a board that discovery found (no S0.no_board item)
    own_board = lens_run is not None or (not (acceptance or install) and
                                         ((pc.get("checkerboard") or {}).get("status") not in (None, "missing") or
                                          (not pc and not any(i["id"].startswith("S0.no_board.") for i in items))))
    rec = dict(camera=camera, own_board=own_board, board_low=board_low, clicker_low=clicker_low,
               clicker_new=bool({"heldout_accuracy", "beats_baseline"} & set(fail)), no_clicker=not has_clicker,
               mount="rotation_stability" in fail)
    status = (install or {}).get("status")
    if fails:
        verdict = "failed"
        f = fails[0]
        if f["id"].endswith(".refused"):
            summary, acts = "Calculated, but not installed: an earlier calibration of this setting is still in use.", [RETIRE]
        elif f["id"].endswith(".mount_date"):
            summary, acts = "Not calculated: the re-mount date is after the clicker recordings.", [MOUNT_DATE]
        else:
            summary, acts = _short(f"{f['title']}.", 160), [RETRY]
    elif (pc.get("checkerboard") or {}).get("check_failed") and not (acceptance or install):
        # T30: the data check itself stopped (e.g. a worker process died); never "0 usable pictures"
        verdict, summary, acts = "failed", "The check of the checkerboard videos stopped with an error, so they were not judged.", [CHECK_AGAIN]
    elif status == "fitted":
        verdict, summary, acts = "ready", "Installed. It passed every check; new recordings in this setting use it automatically.", []
    elif status:
        verdict = "provisional"
        why = _reasons(fail, camera_other=not own_board) or ["not every check passed"]
        summary = _short("Installed, marked provisional: " + "; ".join(why) + ".", 240)
        acts = _recording_actions(**rec)
    elif acceptance and not finished:
        verdict, summary, acts = "not_installed", "Calculated; it is checked and installed in the next step.", [CONTINUE]
    elif finished or not has_clicker:
        verdict = "more"
        summary = ("There is no clicker recording for this setting, so it cannot be calibrated." if not has_clicker else
                   "It could not be calculated from these recordings.")
        acts = _recording_actions(**rec) or [CLICKER_NEW]
    elif pc.get("verdict") == "insufficient":
        verdict = "more"
        summary = "The data check found too little data for a full calibration. You can still continue; the result will be provisional."
        acts = _recording_actions(**rec)
    else:
        verdict = "not_installed"
        word = {"sufficient": "enough data", "marginal": "borderline data"}.get(pc.get("verdict"))
        summary = "Not calculated yet." + (f" The data check found {word}." if word else "")
        acts = ([] if pc.get("verdict") == "sufficient" else _recording_actions(**rec)[:2]) + [CONTINUE]
    acts = [_short(a) for a in dict.fromkeys(acts)][:MAX_ACTIONS]
    word, level = VERDICTS[verdict]
    stages = [i["stage"] for i in items]
    return {"id": f"card.{key}", "stage": stages[-1] if stages else "S1_board_coverage", "level": level,
            "title": f"{camera}, {setting}", "detail": summary,
            "action": " ".join(acts) if acts else "Nothing to do.",
            "card": {"rig_id": rid, "setting_id": sid, "verdict": word, "actions": acts, "report": report}}


def build_checklist(items, cards_input, report=None):
    """items: every step item (driver order); cards_input: {key: dict(camera, setting, precheck, acceptance,
    install, lens_run, has_clicker, finished)}. Returns the general questions first, then the cards (worst first),
    then the other general items. PASS step items are dropped (they are in the reports), except the final report."""
    keys = list(cards_input)
    by_key = {k: [i for i in items if _belongs(i["id"], k)] for k in keys}
    claimed = {i["id"] for v in by_key.values() for i in v}
    cards = [build_card(k, items=by_key[k], report=report, **cards_input[k]) for k in keys]
    cards.sort(key=lambda c: (LEVEL_ORDER[c["level"]], c["title"]))
    general = [i for i in items if i["id"] not in claimed and (i["level"] != "PASS" or i.get("path"))]
    questions = [i for i in general if i.get("form") or i.get("blocking") or i.get("session_dir")]
    rest = [i for i in general if i not in questions]
    rest.sort(key=lambda i: (LEVEL_ORDER[i["level"]], bool(i.get("path"))))
    return questions + cards + rest
