import csv

from import_review_raven import parse_table


def test_raven_import_accepts_unsorted_markers_and_isolates_clip_seams(tmp_path):
    table = tmp_path / "review.txt"
    fields = ["Selection", "Channel", "Begin Time (s)", "End Time (s)", "Low Freq (Hz)",
              "High Freq (Hz)", "Begin File", "End File", "File Offset (s)", "Delta Time (s)", "Notes"]
    with table.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(fields)
        writer.writerow(["1", "1", ".125", ".5", "0", "24000", "I001.wav", "I001.wav", ".125", ".375", "engine"])
        writer.writerow(["2", "1", ".875", "1.125", "2600", "5200", "I001.wav", "I002.wav", ".875", ".25", "chirp"])
    session = {"markers": [
        {"channel":0, "type":"frequency_range", "start":.875, "end":1.125, "freqMin":2600,
         "freqMax":5200, "recordingFile":"I001.wav", "fileOffsetSeconds":.875, "tagName":"chirp"},
        {"channel":0, "type":"time_range", "start":.125, "end":.5, "freqMin":None,
         "freqMax":None, "recordingFile":"I001.wav", "fileOffsetSeconds":.125, "tagName":"engine"},
    ]}
    positions = {"I001.wav": (0, 48000), "I002.wav": (48000, 96000)}
    clips = {"I001":{"clip_start_sample":240000, "unique_id":"test", "category":"control",
                     "group":"A", "recording":"first.flac", "acquisition_groups":["A"]}}
    start, seam = parse_table(table, session, positions, clips)
    assert start["label"] == "boat engine"
    assert (start["start_sample"], start["end_sample"]) == (246000, 264000)
    assert seam["disposition"] == "cross_clip" and "start_sample" not in seam


def test_confirmed_clip_and_type_are_applied_only_to_their_fitting_group(tmp_path):
    import json
    from pathlib import Path

    from common import HERE, TABLES, digest
    from corpus import Recording
    from import_review_raven import apply_clip_adjudications
    from labels import Label
    from review_reference import adjudicated_records

    seam = {"selection":"17", "item_id":"I016", "end_file":"I017.wav", "label":"chirp",
            "disposition":"cross_clip", "use":"excluded", "clip_start_s":.875, "clip_stop_s":1.125}
    positions = {"I016.wav":(0,48000), "I017.wav":(48000,96000)}
    clip = dict(clip_start_sample=240000, clip_end_sample=288000, group="D", acquisition_groups=["D"],
                unique_id="test", category="control", recording="D1_080426/20260411_000000.flac")
    apply_clip_adjudications([seam], {"clip_corrections":{"17":"I017"},
                             "engine_scope":"approximate full marked clip"}, positions, {"I017":clip})
    assert (seam["item_id"], seam["start_sample"], seam["end_sample"]) == ("I017",240000,246000)

    path = Path(clip["recording"])
    original = Label(path.name, "271", 5., 5.125, 2600., 5200., "trill", False, "trill")
    records = {clip["recording"]:Recording(path, 480000, 1, [original])}
    overlay = tmp_path/"review.json"
    overlay.write_text(json.dumps({
        "reference_code_sha256":digest(HERE/"review_reference.py"),
        "items":[{"recording":clip["recording"], "group":"D", "acquisition_groups":["D"],
                   "annotations":[{"classes":["chirp"], "supersedes":{"label":"trill",
                    "selection":"271", "table":TABLES["D1_080426"]}}]}]}))
    assert adjudicated_records(records, overlay, "AB") is records
    revised = adjudicated_records(records, overlay, "AD")
    assert revised[clip["recording"]].targets[0].kind == "chirp"
    assert records[clip["recording"]].targets[0] == original
