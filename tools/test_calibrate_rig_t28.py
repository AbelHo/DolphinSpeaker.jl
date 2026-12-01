"""T28 fixes of reviews/calibrate_rig_review_2026-12-01.md (Python side): fit protocol default and pre-check (I04),
content keys of the fit (I02), files replaced in place (I01), campaign identity (I13), unique recording ids (I14),
per-rig dates (I15), stable spot-check answers (I19), partial spot checks (I20), the files origin (I17) and the write
probe (M01). Synthetic folders made with ffmpeg; no Julia, no real data.

    .venv/bin/python -I -m pytest -p no:cacheprovider -q tools/test_calibrate_rig_t28.py
"""
import csv
import json
import os
import shutil
import sys
import urllib.error
import urllib.request
from pathlib import Path

import pytest

TOOLS = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOLS))

import calibrate_rig as cr  # noqa: E402
import calibrate_rig_app as app_mod  # noqa: E402
import calibrate_rig_spotcheck as sc  # noqa: E402
from test_calibrate_rig import RIG4, data_root, make_flac4, make_video, sim_campaign  # noqa: E402,F401
from test_calibrate_rig_app import recordings, served  # noqa: E402,F401
from test_calibrate_rig_spotcheck import METHOD, make_results  # noqa: E402

needs_ffmpeg = pytest.mark.skipif(shutil.which("ffmpeg") is None or shutil.which("ffprobe") is None,
                                  reason="needs ffmpeg and ffprobe")


def finish(c):
    c.advance()
    for t in c.review_targets():
        assert c.finish_review(t["session_dir"], "abel")["ok"]
    return c.advance()


# ---------------------------------------------------------------- I04, I02

def test_i04_default_fit_protocol_is_tracked_and_checked(tmp_path):
    assert cr.DEFAULT_FIT_PREREG == cr.REPO / "calibration_records" / "preregistration" / "preregistration_v6.json"
    assert cr.fit_preregistration_problem(cr.DEFAULT_FIT_PREREG) is None
    bad = tmp_path / "broken.json"
    bad.write_text("{not json")
    assert "cannot be read" in cr.fit_preregistration_problem(bad)
    assert "cannot be read" in cr.fit_preregistration_problem(tmp_path / "missing.json")
    checks = {c["id"]: c for c in app_mod.setup_check(tmp_path / "results", {"harnesses": []}, system="linux")["checks"]}
    assert checks["fit_protocol"]["ok"]


@needs_ffmpeg
def test_i04_unreadable_protocol_stops_before_preparation(tmp_path, data_root):  # noqa: F811
    c = sim_campaign(tmp_path, data_root, fit_preregistration=str(tmp_path / "missing.json"))
    c.advance()
    # T29: checked before the data check (S1) too, so the long preparation never starts
    st = c.stage("S1_board_coverage")
    assert st["status"] == "failed" and "fit protocol" in st["message"]
    assert c.stage("S3_prepare")["status"] == "pending" and c.stage("S5_review")["status"] == "pending"


@needs_ffmpeg
def test_i02_fit_folder_keyed_by_protocol_content(tmp_path, data_root):  # noqa: F811
    c = sim_campaign(tmp_path, data_root, prelabel="off")
    finish(c)
    fits = c.stage("S6_fit")["outputs"]["fits"]
    key = next(iter(fits))
    first_dir = fits[key]["out_dir"]
    cfg = json.loads(next(Path(first_dir).glob("config_fit_acceptance.json")).read_text())
    rid = cfg["rig_id"]                                                             # always the effective file
    # T29: protocol 6 for the GoPro + D3 presets, the generic protocol for every other rig
    assert cfg["fit_preregistration"] == str(cr.DEFAULT_FIT_PREREG if rid in cr.D3_PRESET_RIGS else cr.GENERIC_FIT_PREREG)
    other = tmp_path / "prereg_other.json"
    other.write_text(json.dumps({**json.loads(cr.DEFAULT_FIT_PREREG.read_text()), "note": "another protocol"}))
    c.set_options(fit_preregistration=str(other))
    c.advance()
    new_dir = c.stage("S6_fit")["outputs"]["fits"][key]["out_dir"]
    assert new_dir != first_dir and Path(first_dir).is_dir()                       # a new fit; the old one kept
    # a fit made before T28 (pre-T28 folder name) with the same contents is reused, not redone
    u = c._fit_units(c.resolve())[0][0]
    assert cr._fit_dir_inputs_match(tmp_path / "nothing_here", "a", "b")
    sel = Path(new_dir) / "fit" / "selection.json"
    sel.parent.mkdir(parents=True, exist_ok=True)
    sel.write_text(json.dumps({"inputs": {"preregistration": {"sha256": "x"}}}))
    assert not cr._fit_dir_inputs_match(new_dir, cr.sha_file(other), None) and u["fit_key"]


# ---------------------------------------------------------------- I01

@needs_ffmpeg
def test_i01_file_replaced_in_place_is_a_new_input(tmp_path):
    src = tmp_path / "rec"
    make_video(src / "clicker_day1" / "cam.mov", tags=(("make", "TestCam"), ("model", "X1"),
                                                      ("creation_time", "2026-01-01T10:00:00Z")))
    make_flac4(src / "clicker_day1" / "array.flac")
    c = cr.open_campaign(tmp_path / "work", paths=[src], rig=RIG4, options={"simulate": True, "smoke": False})
    c.advance(until="S3_prepare")
    old = {s["session_dir"] for s in c.stage("S3_prepare")["outputs"]["sessions"]}
    runs = c.stage("S3_prepare")["runs"]
    assert old and c.stage("S3_prepare")["sources_keyed"]
    # the same name, other contents
    make_flac4(src / "clicker_day1" / "array.flac", seconds=4)
    c.advance(until="S3_prepare")
    new = {s["session_dir"] for s in c.stage("S3_prepare")["outputs"]["sessions"]}
    assert c.stage("S3_prepare")["runs"] == runs + 1 and new and not (new & old) and all(Path(d).is_dir() for d in old)
    rec = json.loads((Path(next(iter(new))) / "calibrate_rig_session.json").read_text())
    assert rec["sources"] and rec["setting_id"] == "s320"
    # a stage finished before T28 (no source fingerprints) is accepted once, not redone
    st = c.stage("S3_prepare")
    st.pop("sources_keyed")
    st["input_hash"] = cr.hash_obj(c._stage_inputs("S3_prepare", c.resolve(), legacy=True))
    c.save()
    runs = st["runs"]
    c.advance(until="S3_prepare")
    assert c.stage("S3_prepare")["runs"] == runs and c.stage("S3_prepare")["sources_keyed"]


def test_i01_legacy_folder_reuse_rule(tmp_path):
    new, old = tmp_path / "new", tmp_path / "old"
    assert cr._reuse_legacy_dir(new, old, lambda d: True) == new                    # nothing exists: the new name
    old.mkdir()
    assert cr._reuse_legacy_dir(new, old, lambda d: True) == old
    assert cr._reuse_legacy_dir(new, old, lambda d: False) == new
    new.mkdir()
    assert cr._reuse_legacy_dir(new, old, lambda d: True) == new
    f = tmp_path / "a.bin"
    f.write_bytes(b"1")
    a = cr.source_fingerprint([f])
    f.write_bytes(b"22")
    assert cr.source_fingerprint([f]) != a and cr.source_fingerprint([tmp_path / "gone"])[0][1] is None


# ---------------------------------------------------------------- I13

def test_i13_campaign_names_differ_by_full_path_and_legacy_dirs_are_kept(tmp_path):
    a, b = tmp_path / "survey_a" / "Clicker", tmp_path / "survey_b" / "Clicker"
    a.mkdir(parents=True)
    b.mkdir(parents=True)
    assert cr.campaign_name_for([a]) != cr.campaign_name_for([b])
    assert cr.campaign_name_for([a]) == cr.campaign_name_for([a]) and cr.campaign_name_for([a]).startswith("Clicker_")
    root = tmp_path / "results"
    # a campaign made before T28 under the old name, for folder a
    legacy = root / cr.slug(cr.legacy_campaign_name_for([a]), 100)
    legacy.mkdir(parents=True)
    (legacy / "state.json").write_text(json.dumps({"paths": [str(a.resolve())], "campaign": legacy.name}))
    assert cr.find_campaign_dir(root, [a]) == (legacy.resolve(), True)              # same folders: reopened
    wd_b, exists = cr.find_campaign_dir(root, [b])
    assert not exists and wd_b != legacy.resolve()                                  # other folders: a new campaign
    assert json.loads((legacy / "state.json").read_text())["paths"] == [str(a.resolve())]


@needs_ffmpeg
def test_i13_app_keeps_two_surveys_apart(served, tmp_path):  # noqa: F811
    for s in ("survey_a", "survey_b"):
        make_video(tmp_path / s / "board" / "board.mov", seconds=1, audio=False)
    ida = served.post("/api/new", {"paths": [str(tmp_path / "survey_a" / "board")]})["id"]
    served.wait(ida)
    idb = served.post("/api/new", {"paths": [str(tmp_path / "survey_b" / "board")]})
    served.wait(idb["id"])
    assert idb["id"] != ida and not idb["existed"]
    wa = json.loads((served.app.work_dir(ida) / "state.json").read_text())
    assert wa["paths"] == [str((tmp_path / "survey_a" / "board").resolve())]
    again = served.post("/api/new", {"paths": [str(tmp_path / "survey_a" / "board")]})
    assert again["id"] == ida and again["existed"]
    served.wait(ida)


# ---------------------------------------------------------------- I14

@needs_ffmpeg
def test_i14_same_stem_video_and_audio_get_unique_ids(tmp_path):
    d = tmp_path / "rec" / "clicker"
    make_video(d / "take.mov", tags=(("creation_time", "2026-01-01T10:00:00Z"),))
    make_flac4(d / "take.flac")
    inv = cr.discover([tmp_path / "rec"])
    ids = [r["id"] for r in inv.recordings]
    assert len(ids) == len(set(ids)) == 2
    s = next(s for s in inv.sessions if s["kind"] == "clicker")
    assert inv.recording(s["videos"][0])["kind"] == "video" and inv.recording(s["audio"][0])["kind"] == "audio"
    assert all(r.get("legacy_id") for r in inv.recordings)
    # unique names stay as they were (existing answers keep working)
    recs = [{"id": "x", "kind": "video", "files": ["a"]}, {"id": "y", "kind": "audio", "files": ["b"]},
            {"id": "z", "kind": "video", "files": ["c"]}, {"id": "z", "kind": "video", "files": ["d"]}]
    cr._unique_recording_ids(recs)
    assert [r["id"] for r in recs[:2]] == ["x", "y"] and "legacy_id" not in recs[0]
    assert recs[2]["id"] != recs[3]["id"] and recs[2]["legacy_id"] == "z"


# ---------------------------------------------------------------- I15

@needs_ffmpeg
def test_i15_dates_per_rig_and_setting(tmp_path, data_root):  # noqa: F811
    c = sim_campaign(tmp_path, data_root)
    plan = {"clickers": [{"rig_id": "A", "setting_id": "s", "start": "2026-11-20T10:00:00"},
                         {"rig_id": "B", "setting_id": "s", "start": "2026-11-25T10:00:00"},
                         {"rig_id": "C", "setting_id": "s", "start": None}],
            "rigs": {"A": {}, "B": {"mount": {"remount_declared": True, "mounted_on": "2026-11-24"}}, "C": {}}}
    assert c._valid_from(plan, "B", "s") == ("2026-11-24", None)        # B's remount is not judged by A's take
    assert c._valid_from(plan, "A", "s") == ("2026-11-20", None)
    plan["rigs"]["B"] = {}
    assert c._valid_from(plan, "B", "s") == ("2026-11-25", None)        # never backdated to A's take
    vf, problem = c._valid_from(plan, "C", "s")
    assert vf is None and "not known" in problem and "What to do" in problem
    plan["rigs"]["B"] = {"mount": {"remount_declared": True, "mounted_on": "2026-11-26"}}
    assert "after the clicker recordings" in c._valid_from(plan, "B", "s")[1]


# ---------------------------------------------------------------- I19, I20

@needs_ffmpeg
def test_i19_answers_follow_the_picture_not_the_row(tmp_path):
    res = make_results(tmp_path)
    m = sc.spotcheck(res, n=30, bins=10)
    out = res / "spotcheck"
    shown = [p for p in m["picks"] if p["image"]]
    sc.save_answer(out, shown[0]["id"], "yes")
    sc.save_answer(out, shown[1]["id"], "no")
    # rebuild after the detections changed: row 1's dot moved, the other rows are the same
    path = res / f"{METHOD}_status.csv"
    rows = list(csv.DictReader(open(path, newline="")))
    moved_row = str(shown[0]["row"])
    for r in rows:
        if r["row"] == moved_row:
            r["px"] = str(float(r["px"]) + 7)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    m2 = sc.spotcheck(res, n=30, bins=10)
    ids2 = {p["id"] for p in m2["picks"]}
    assert shown[0]["id"] not in ids2 and shown[1]["id"] in ids2
    assert sc.load_answers(out) == {shown[1]["id"]: "no"}                      # the old answer is not applied
    archive = json.loads((out / "answers_archive.json").read_text())
    assert archive["archived"][-1]["answers"] == {shown[0]["id"]: "yes"}
    # another calibration file: every id changes
    used = json.loads((res / "calibration_used.json").read_text())
    (res / "calibration_used.json").write_text(json.dumps({**used, "profile_sha256": "other"}))
    assert not ({p["id"] for p in sc.spotcheck(res, n=30, bins=10)["picks"]} & ids2)


def test_i10_gallery_seeks_the_exact_frame_time():
    fm = {"fps": 10, "chapters": [{"path": "a", "cum_frames_before": 0, "first_pts_s": 0.0},
                                  {"path": "b", "cum_frames_before": 100, "first_pts_s": 0.0}]}
    c, i, pts = sc.frame_of_row(fm, {"frame": "102", "chapter": "2", "frame_pts_s": "0.25"})
    assert c["path"] == "b" and i == 2 and pts == 0.25
    assert abs(sc.seek_time_pts(0.25, 0.0, 10) - 0.225) < 1e-12
    assert sc.frame_of_row(fm, {"frame": "102"}) == (fm["chapters"][1], 2, None)  # older results: the frame number


@needs_ffmpeg
def test_i20_partial_run_is_marked_incomplete(tmp_path):
    res = make_results(tmp_path)
    used = json.loads((res / "calibration_used.json").read_text())
    (res / "calibration_used.json").write_text(json.dumps({**used, "status": "completed_with_errors",
                                                            "file_errors": {"rec_0002.wav": "damaged"}}))
    m = sc.spotcheck(res, n=10, bins=5)
    assert m["complete"] is False and m["failed_files"] == ["rec_0002.wav"]
    assert m["warnings"][0].startswith("Only part of the recording was analysed") and "rec_0002.wav" in m["warnings"][0]
    assert "Only part of the recording" in (res / "spotcheck" / "index.html").read_text(encoding="utf-8")


@needs_ffmpeg
def test_i20_driver_says_the_spot_check_is_incomplete(tmp_path, data_root):  # noqa: F811
    dolphin = tmp_path / "dolphin"
    dolphin.mkdir()
    c = cr.open_campaign(tmp_path / "work", paths=[data_root], rig=RIG4, options={"simulate": True, "smoke": str(dolphin)})

    def partial_runs(runs, on_progress=None):       # a runner result where one recorder file failed
        for *_, res_dir, _profile in runs:
            out = Path(res_dir) / "spotcheck"
            out.mkdir(parents=True, exist_ok=True)
            (out / "index.html").write_text("<p>gallery</p>")
            (out / "spotcheck.json").write_text(json.dumps({"picks": [], "warnings": [], "complete": False,
                                                            "failed_files": ["rec_0002.wav"],
                                                            "counts": {"picks": 3, "picks_in_picture": 2, "good": 5, "good_in_picture": 4}}))
        return {}
    c.hooks.spotcheck_many = partial_runs
    finish(c)
    items = {i["id"]: i for i in c.detail_items()}
    inc = [i for k, i in items.items() if k.endswith(".incomplete")]
    assert inc and "rec_0002.wav" in inc[0]["detail"] and inc[0]["level"] == "WARN"
    run = next(iter(c.stage("S8_smoke")["outputs"]["runs"].values()))
    assert run["complete"] is False and run["failed_files"] == ["rec_0002.wav"]


# ---------------------------------------------------------------- I17, M01

def test_m01_write_probe_never_touches_existing_files(tmp_path):
    keep = tmp_path / f".write_test_{os.getpid()}"
    keep.write_text("mine")
    app_mod.write_probe(tmp_path)
    assert keep.read_text() == "mine" and sorted(p.name for p in tmp_path.iterdir()) == [keep.name]


@needs_ffmpeg
def test_m01_unwritable_results_folder_is_a_plain_message(served, recordings, tmp_path, monkeypatch):  # noqa: F811
    def no_write(*a, **k):
        raise PermissionError(13, "Permission denied")
    monkeypatch.setattr(served.app.cr, "open_campaign", no_write)
    r = served.post("/api/new", {"paths": [str(recordings / "board")]}, expect=400)
    assert "cannot save files in the results folder" in r["error"] and "Setup" in r["error"]


@needs_ffmpeg
def test_i17_files_have_their_own_origin_and_token(served, recordings):  # noqa: F811
    cid = served.post("/api/new", {"paths": [str(recordings / "board")]})["id"]
    served.wait(cid)
    wd = served.app.work_dir(cid)
    d = wd / "smoke" / "run1" / "spotcheck"
    d.mkdir(parents=True)
    (d / "spotcheck.json").write_text(json.dumps({"picks": [{"id": "m:1", "in_picture": True}]}))
    (d / "index.html").write_text("<p>gallery</p>")
    fb, ft, at = served.app.files_base, served.app.file_token, served.app.token
    assert fb != served.base and fb.startswith("http://127.0.0.1:")
    code, _ = served.raw(f"{fb}/files/{ft}/{cid}/smoke/run1/spotcheck/index.html")
    assert code == 200
    assert served.raw(f"{fb}/files/{at}/{cid}/smoke/run1/spotcheck/index.html")[0] == 403    # the app token is not a key
    assert served.raw(f"{fb}/api/home", headers={"X-CA-Token": at})[0] == 404                # no API on the files origin
    # the one write: a tick, with the file token, from the gallery's own origin
    body = json.dumps({"id": cid, "folder": "smoke/run1/spotcheck", "pick": "m:1", "answer": "yes"}).encode()
    code, out = served.raw(f"{fb}/api/spotcheck/answer", data=body,
                           headers={"X-CA-Token": ft, "Content-Type": "application/json"})
    assert code == 200 and sc.load_answers(d) == {"m:1": "yes"}
    assert served.raw(f"{fb}/api/spotcheck/answer", data=body, headers={"X-CA-Token": at, "Content-Type": "application/json"})[0] == 403
    assert served.raw(f"{fb}/api/new", data=b"{}", headers={"X-CA-Token": ft, "Content-Type": "application/json"})[0] == 403
    assert served.raw(f"{fb}/files/{ft}/{cid}/smoke/run1/spotcheck/index.html", headers={"Host": "evil.example"})[0] == 403
