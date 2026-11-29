"""Tests for tools/clicker_session_v2.py (T12). Run from the repo root:
.venv/bin/python -I -m unittest test/clicker_calibration/test_clicker_session_v2.py
Scratch lives under calibration_runs/t12_scratch (git-ignored), never /tmp."""
import csv
import hashlib
import importlib.util
import json
import io
import math
import sys
import tempfile
import threading
import unittest
import urllib.request
from pathlib import Path

from PIL import Image, ImageDraw

REPO = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location("clicker_session_v2", REPO / "tools/clicker_session_v2.py")
tool = importlib.util.module_from_spec(spec)
sys.modules["clicker_session_v2"] = tool          # worker processes pickle _screen_one by module name
spec.loader.exec_module(tool)
SCRATCH = REPO / "calibration_runs/t12_scratch/pytests"
SCRATCH.mkdir(parents=True, exist_ok=True)


def read_text(path):
    return Path(path).read_text()


def write_csv(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


class Session(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(dir=SCRATCH)
        d = self.d = Path(self.temp.name)
        (d / "frames").mkdir()
        frames, events = [], []
        for k in range(8):
            p = d / "frames" / f"A-x-f{k}.png"
            im = Image.new("RGB", (320, 180), (40, 120, 200))     # static pool background
            ImageDraw.Draw(im).rectangle([0, 120, 319, 179], fill=(190, 180, 150))
            if k % 2 == 0:                                         # diver (dark) holding the clicker
                dr = ImageDraw.Draw(im)
                dr.rectangle([60 + 10 * k, 70, 180 + 10 * k, 150], fill=(15, 15, 20))
                dr.rectangle([190 + 10 * k, 80, 214 + 10 * k, 100], fill=(20, 40, 220))
            im.save(p)
            frames.append(dict(frame_id=f"A-x-f{k}", video_file="/v/GH010001.MP4", frame_index=k, frame_pts_s=0.5 + k,
                               video_global_time_s=0.5 + k, image_path=str(p), width=320, height=180))
            events.append(dict(event_id=f"A-e{k}", frame_id=f"A-x-f{k}", video_file="/v/GH010001.MP4",
                               frame_pts_s=0.5 + k, sync_status="mapped", recording_time_s=1.0 + k))
        events.append(dict(event_id="A-e9", frame_id="", video_file="", frame_pts_s="", sync_status="outside_video",
                           recording_time_s=99.0))
        write_csv(d / "frames.csv", frames)
        write_csv(d / "events.csv", events)
        (d / "split.json").write_text(json.dumps({"events_sha256": sha(d / "events.csv")}))
        self.frames = frames

    def tearDown(self):
        self.temp.cleanup()

    def test_iori_slerp_and_status(self):
        o = self.d / "orientation"
        o.mkdir()
        half = math.radians(30) / 2
        with open(o / "GH010001_orientation.csv", "w") as f:
            f.write("t_s,cori_w,cori_x,cori_y,cori_z,iori_w,iori_x,iori_y,iori_z\n")
            f.write("0.0,1,0,0,0,1,0,0,0\n")
            f.write(f"10.0,1,0,0,0,{math.cos(half)},0,0,{math.sin(half)}\n")
        res = tool.iori(self.d / "events.csv", o, self.d / "event_iori.csv")
        rows = list(csv.DictReader(io.StringIO(read_text(self.d / "event_iori.csv"))))
        self.assertEqual(res["status_counts"], {"ok": 8, "no_frame": 1})
        # t = 0.5 s of 10 s -> 1.5 degrees of a 30 degree rotation
        self.assertAlmostEqual(float(rows[0]["iori_angle_deg"]), 1.5, places=4)
        self.assertAlmostEqual(float(rows[3]["iori_angle_deg"]), 10.5, places=4)

    def test_screening_flags_absent_frames(self):
        res = tool.previews(self.d, workers=2, min_blob_px=50)
        rows = {r["frame_id"]: r for r in csv.DictReader(io.StringIO(read_text(self.d / "review_work/screening.csv")))}
        self.assertEqual(res["auto_absent_candidates"], 4)
        self.assertEqual(rows["A-x-f0"]["auto_absent_candidate"], "false")
        self.assertEqual(rows["A-x-f1"]["auto_absent_candidate"], "true")
        self.assertTrue(Path(rows["A-x-f0"]["preview"]).is_file())
        with Image.open(rows["A-x-f0"]["preview"]) as im:
            self.assertEqual(im.size, (160, 90))

    def test_review_server_and_ingest_seal(self):
        tool.previews(self.d, workers=2, min_blob_px=50)
        write_csv(self.d / "prelabels.csv", [dict(frame_id=f["frame_id"], x=162 if i % 2 == 0 else "", y=90 if i % 2 == 0 else "",
                                                 visibility="visible" if i % 2 == 0 else "absent",
                                                 uncertainty_px=8 if i % 2 == 0 else "", note="", annotator="gpt-6.1-terra")
                                            for i, f in enumerate(self.frames)])
        (self.d / "review_work").mkdir(exist_ok=True)
        tool.ReviewHandler.session, tool.ReviewHandler.reviewer = self.d, "tester"
        tool.atomic_json(tool._state_path(self.d), tool._load_state(self.d))
        server = tool.http.server.ThreadingHTTPServer(("127.0.0.1", 0), tool.ReviewHandler)
        port = server.server_address[1]
        threading.Thread(target=server.serve_forever, daemon=True).start()
        try:
            base = f"http://127.0.0.1:{port}/"
            self.assertIn(b"Clicker confirm", urllib.request.urlopen(base).read())
            items = json.loads(urllib.request.urlopen(base + "api/items").read())["items"]
            self.assertEqual(len(items), 8)
            self.assertTrue(items[-1]["auto_absent"])               # absent candidates sorted last
            self.assertEqual(urllib.request.urlopen(base + "full/A-x-f0").read()[:4], b"\x89PNG")
            decisions = {"A-x-f0": dict(vis="visible", x=161.5, y=90.0, r=6, medium="underwater"),
                         "A-x-f1": dict(vis="absent", x=None, y=None, r=None, medium="underwater"),
                         "A-x-f2": dict(vis="uncertain", x=10.0, y=12.0, r=30, medium="underwater")}
            post = lambda body: urllib.request.urlopen(urllib.request.Request(
                base + "api/save", data=json.dumps(body).encode(), headers={"Content-Type": "application/json"}))
            post({"decisions": decisions})
            with self.assertRaises(SystemExit):                      # one frame still undecided
                tool.ingest(self.d, "tester")
            for k in range(3, 8):
                decisions[f"A-x-f{k}"] = dict(vis="absent", x=None, y=None, r=None, medium="underwater", bulk=True)
            post({"decisions": decisions})
            with self.assertRaises(urllib.error.HTTPError):
                post({"decisions": {"nope": decisions["A-x-f0"]}})
        finally:
            server.shutdown()
            server.server_close()
        receipt = tool.ingest(self.d, "tester")
        self.assertEqual(receipt["counts"], {"visible": 1, "absent": 6, "uncertain": 1})
        self.assertEqual(receipt["changed_from_prelabel"], 3)        # f2, f4, f6: prelabel visible, confirmed otherwise
        ann = {r["frame_id"]: r for r in csv.DictReader(io.StringIO(read_text(self.d / "annotations.csv")))}
        self.assertEqual(ann["A-x-f0"]["x"], "161.50")
        self.assertEqual(ann["A-x-f1"]["x"], "")
        self.assertIn("human:tester", ann["A-x-f0"]["annotator"])
        self.assertTrue((self.d / "annotations.complete.json").is_file())
        # ingest_2 (UTF-8 seal child) gives the same annotations and counts on the same review
        before = read_text(self.d / "annotations.csv")
        receipt2 = tool.ingest_2(self.d, "tester")
        self.assertEqual(read_text(self.d / "annotations.csv"), before)
        self.assertEqual(receipt2["counts"], receipt["counts"])
        untimed = lambda seal: {k: v for k, v in seal.items() if not any(w in k for w in ("utc", "time", "created"))}
        self.assertEqual(untimed(receipt2["seal"]), untimed(receipt["seal"]))

    def test_chunks_and_merge(self):
        tool.previews(self.d, workers=2, min_blob_px=50)
        tool.contact_sheets(self.d)
        row = lambda f, v: dict(frame_id=f, x="", y="", visibility=v, medium="underwater", uncertainty_px="", note="", annotator="t")
        write_csv(self.d / "prelabels.csv", [row("A-x-f0", "absent"), row("A-x-f1", "absent")])
        res = tool.terra_chunks(self.d, size=4, parent="p")
        self.assertEqual((res["already_labelled"], res["remaining"]), (2, 6))
        self.assertEqual([c["frames"] for c in res["chunks"]], [4, 2])
        self.assertIn("CHUNK TASK", Path(res["chunks"][0]["prompt"]).read_text())
        ids = [l for l in read_text(res["chunks"][0]["list"]).split()[1:]]
        write_csv(Path(res["chunks"][0]["out"]), [row(i, "occluded") for i in ids])
        m = tool.merge_prelabels(self.d)
        self.assertEqual((m["labelled"], m["missing"]), (6, 2))
        self.assertEqual(tool.terra_chunks(self.d, size=4)["remaining"], 2)   # only the unfinished chunk's frames
        write_csv(Path(res["chunks"][1]["out"]), [row(ids[0], "visible")])     # conflicting duplicate
        with self.assertRaises(SystemExit):
            tool.merge_prelabels(self.d)

    def test_terra_prompt(self):
        tool.previews(self.d, workers=2, min_blob_px=50)
        (self.d / "session.json").write_text(json.dumps({"eis_mode": "N/A", "zfov_deg": 148.277}))
        res = tool.terra_prompt(self.d, "cal2-test")
        text = Path(res["prompt"]).read_text()
        self.assertEqual(res["contact_sheets"]["candidates"], 4)
        self.assertTrue((self.d / "review_work/contact_sheets/auto_absent_01.jpg").is_file())
        self.assertIn("OUTSIDE the lens", text)
        self.assertIn("frame_id,x,y,visibility,medium,uncertainty_px", text)
        self.assertIn("Never open events.csv", text)
        self.assertIn("cal2-test", text)
        self.assertIn("prelabels.csv", text)
        self.assertIn("Do NOT write annotations.csv", text)


class Portable2(unittest.TestCase):
    """T23 follow-ups: prompts use the session's real sizes; the seal child is UTF-8; the UI guards resize."""

    def _session(self, W, H, pw, ph):
        d = Path(tempfile.mkdtemp(dir=SCRATCH))
        (d / "review_work" / "previews").mkdir(parents=True)
        write_csv(d / "frames.csv", [{"frame_id": "F-1", "video_file": "v.mp4", "frame_index": 0, "frame_pts_s": 0.0,
                                      "video_global_time_s": 0.0, "image_path": str(d / "F-1.png"), "width": W, "height": H}])
        Image.new("RGB", (pw, ph)).save(d / "review_work" / "previews" / "F-1.jpg")
        return d

    def test_prompt_sizes_from_session(self):
        d = self._session(1920, 1080, 960, 540)
        text = tool.terra_prompt_2(d, write=False)
        self.assertIn("(960x540: multiply coordinates by 2)", text)
        self.assertIn("ORIGINAL 1920x1080 pixels", text)
        self.assertNotIn("2704x1520", text)
        self.assertNotIn("1352x760", text)
        # the two rules, once, before the auto-absent paragraph
        self.assertEqual(text.count("HIDDEN HOUSING RULE"), 1)
        self.assertIn("being used in this scene", text)
        self.assertIn("inside the field of view", text)
        self.assertIn("No colour/component detectors", text)
        self.assertLess(text.index("HIDDEN HOUSING RULE"), text.index("Auto-absent candidates ("))
        self.assertEqual(tool._prompt_with_rules_2(text), text)
        d2 = self._session(1280, 720, 320, 360)
        self.assertIn("multiply x by 4 and y by 2", tool.terra_prompt_2(d2, write=False))

    def test_seal_command_is_utf8(self):
        cmd = tool._seal_command_2("python3", Path("/x"))
        self.assertEqual(cmd[:4], ["python3", "-X", "utf8", "-I"])
        self.assertTrue(cmd[4].endswith("annotation_tools.py") and cmd[-2:] == ["seal", str(Path("/x"))])

    def test_resize_handler_guarded(self):
        src = (REPO / "tools" / "clicker_session_v2.py").read_text()
        self.assertIn("window.addEventListener('resize',()=>{if(!S.items.length)return;draw()});", src)
        self.assertNotIn("window.addEventListener('resize',draw);", src)


if __name__ == "__main__":
    unittest.main()
