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
