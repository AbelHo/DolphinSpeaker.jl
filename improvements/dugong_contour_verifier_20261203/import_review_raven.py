"""Import a Raven selection table from the virtually concatenated April review clips."""
from argparse import ArgumentParser
from bisect import bisect_right
from collections import Counter, defaultdict
import csv
import json
from math import isfinite
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment
import soundfile as sf

from common import ARTIFACTS, GROUPS, HERE, KINDS, ROOT, SR, digest, dump

REVIEW = ARTIFACTS / "review"
LABELS = {"chirp": "chirp", "trill": "trill", "engine": "boat engine", "harmonics": "vocal harmonics",
          "uncertain, biotic": "uncertain biotic", "whistle": "whistle"}
TONAL = {*KINDS, "whistle", "ambiguous", "mixed"}


def read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def wav_name(value):
    return Path(value.replace(chr(92), "/")).name


def samples(seconds):
    value = float(seconds)
    if not isfinite(value):
        raise ValueError(f"Nonfinite time: {seconds!r}")
    return round(value * SR)


def timeline(session, items, clips):
    by_name, cursor, verified = {}, 0, 0
    for part in session["meta"]["parts"]:
        name = wav_name(part["name"])
        if name in by_name or not name.endswith(".wav"):
            raise ValueError(f"Unexpected or duplicate WAV part: {name}")
        clip = items[Path(name).stem]
        first, last = clip["clip_start_sample"], clip["clip_end_sample"]
        frames = last-first
        if (samples(part["start"]) != cursor or part["frames"] != frames
                or part["sampleRate"] != SR or part["channels"] != 1 or clip["sample_rate"] != SR):
            raise ValueError(f"Session layout differs from packet: {name}")
        with sf.SoundFile(clips/name) as stream:
            if (stream.frames, stream.samplerate, stream.channels) != (frames, SR, 1):
                raise ValueError(f"WAV header differs from packet: {name}")
            rendered = stream.read(dtype="float32")
        with sf.SoundFile(ROOT/clip["recording"]) as source:
            source.seek(first)
            if (source.samplerate, source.channels) != (SR, 1):
                raise ValueError(f"Unexpected April source format: {clip['recording']}")
            original = source.read(frames, dtype="float32")
        if len(original) != frames or np.max(np.abs(original-rendered)) > 1/32768:
            raise ValueError(f"Review WAV PCM differs from its April source: {name}")
        by_name[name] = (cursor, cursor+frames)
        verified += frames
        cursor += frames
    if set(by_name) != {f"{ident}.wav" for ident in items} or cursor != session["meta"]["frames"]:
        raise ValueError("Review session inventory differs from the issued packet")
    return by_name, verified


def parse_table(path, session, positions, clips):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    markers = defaultdict(list)
    for marker in session["markers"]:
        if marker["channel"] != 0:
            raise ValueError("Review session contains a non-mono annotation")
        band = (0, SR/2) if marker["type"] == "time_range" else (marker["freqMin"], marker["freqMax"])
        key = (samples(marker["start"]), samples(marker["end"]), *band,
               wav_name(marker["recordingFile"]), samples(marker["fileOffsetSeconds"]),
               marker["tagName"].strip().casefold())
        markers[key].append(marker["type"])
    if len(rows) != len(session["markers"]):
        raise ValueError("Raven table and companion session contain different numbers of selections")
    starts = [a for a, _ in positions.values()]
    names = list(positions)
    seen, observations = set(), []
    for row in rows:
        selection = row["Selection"]
        if selection in seen or row["Channel"] != "1":
            raise ValueError(f"Duplicate selection or non-mono annotation: {selection}")
        seen.add(selection)
        note = row["Notes"].strip().casefold()
        label = LABELS.get(note)
        if label is None:
            raise ValueError(f"Unrecognized or inconsistent label on selection {selection}: {note}")
        name = wav_name(row["Begin File"])
        end_name = wav_name(row["End File"])
        start, stop = (samples(row[k]) for k in ("Begin Time (s)", "End Time (s)"))
        low, high = (float(row[k]) for k in ("Low Freq (Hz)", "High Freq (Hz)"))
        offset = samples(row["File Offset (s)"])
        part_start, _ = positions[name]
        marker = markers[(start, stop, low, high, name, offset, note)]
        if (not (0 <= low < high <= SR/2 and 0 <= start < stop <= positions[names[-1]][1])
                or part_start + offset != start or samples(row["Delta Time (s)"]) != stop-start
                or names[bisect_right(starts, start)-1] != name
                or names[bisect_right(starts, stop-1)-1] != end_name or not marker):
            raise ValueError(f"Inconsistent Raven/session geometry on selection {selection}")
        ident = Path(name).stem
        item = clips[ident]
        common = dict(selection=selection, item_id=ident, unique_id=item["unique_id"],
                      category=item["category"], group=item["group"], recording=item["recording"],
                      acquisition_groups=item["acquisition_groups"], original_note=row["Notes"],
                      label=label, marker_type=marker.pop(), low_hz=low, high_hz=high, clip_start_s=offset/SR,
                      clip_stop_s=(stop-part_start)/SR, end_file=end_name)
        if name != end_name:
            observations.append(dict(common, disposition="cross_clip", use="excluded"))
            continue
        clip_origin = item["clip_start_sample"]
        observations.append(dict(common, start_sample=clip_origin+offset,
                                 end_sample=clip_origin+stop-part_start))
    return observations


def rectangle(row):
    return row["start_sample"], row["end_sample"], row["low_hz"], row["high_hz"]


def overlaps(a, b):
    start, stop = max(a[0], b[0]), min(a[1], b[1])
    lo, hi = max(a[2], b[2]), min(a[3], b[3])
    if stop <= start or hi <= lo:
        return 0., 0., 0.
    return ((stop-start)/(max(a[1], b[1])-min(a[0], b[0])),
            (hi-lo)/(max(a[3], b[3])-min(a[2], b[2])),
            (stop-start)/min(a[1]-a[0], b[1]-b[0]))


def joint_pairs(left, right):
    if not left or not right:
        return []
    cost = np.zeros((len(left), len(right)))
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            ti, fi, _ = overlaps(rectangle(a), rectangle(b))
            if a["label"] == b["label"] and ti >= .30 and fi >= .10:
                cost[i, j] = min(len(left), len(right)) + 1 + ti*fi
    return [(i,j) for i,j in zip(*linear_sum_assignment(cost, maximize=True)) if cost[i,j]]


def classify(observations, original):
    by_record, repeated_original = defaultdict(list), defaultdict(list)
    for row in original:
        if row["disposition"] in TONAL:
            by_record[row["recording"]].append({**row, "end_sample":row["stop_sample"]})
    for row in observations:
        if row.get("disposition") == "cross_clip":
            continue
        if row["label"] not in KINDS or row["marker_type"] == "time_range":
            row.update(disposition="ancillary", use="diagnostic")
            continue
        candidates = []
        for source in by_record[row["recording"]]:
            ti, fi, contained = overlaps(rectangle(row), rectangle(source))
            if fi >= .10 and (ti >= .30 or contained >= .65):
                candidates.append(dict(selection=source["selection"], table=source["table"],
                                       label=source["disposition"], time_iou=ti,
                                       band_iou=fi, time_containment=contained))
        candidates.sort(key=lambda x: (x["time_iou"] >= .30, x["time_iou"] * x["band_iou"]), reverse=True)
        row["original_matches"] = candidates
        match = candidates[0] if candidates else None
        strong = [x for x in candidates if x["time_iou"] >= .30]
        if any(x["label"] != row["label"] for x in strong):
            status = "class_conflict"
        elif match and match["time_iou"] >= .30:
            status = "agrees"
            repeated_original[row["item_id"], match["selection"]].append(row)
        elif match:
            status = "possible_segmentation_difference"
        else:
            status = "possible_addition"
        row["disposition"] = status
        row["use"] = "eligible" if status in ("agrees","possible_addition") else "excluded"
        if set(row["acquisition_groups"]) != {row["group"]}:
            row["use"] = "diagnostic"
    for rows in repeated_original.values():
        if len(rows) > 1:
            for row in rows:
                row.update(disposition="possible_segmentation_difference", use="excluded")


def apply_clip_adjudications(observations, adjudication, positions, clips):
    by_selection = {row["selection"]: row for row in observations}
    for selection, ident in adjudication["clip_corrections"].items():
        row = by_selection[selection]
        name = f"{ident}.wav"
        original_file = f"{row['item_id']}.wav"
        if row["disposition"] != "cross_clip" or name != row["end_file"]:
            raise ValueError(f"Selection {selection} does not end in confirmed clip {ident}")
        part_start = positions[original_file][0]
        session_start = part_start + samples(row["clip_start_s"])
        session_stop = part_start + samples(row["clip_stop_s"])
        first, last = positions[name]
        start, stop = max(first, session_start)-first, min(last, session_stop)-first
        if start >= stop:
            raise ValueError(f"Selection {selection} has no samples in confirmed clip {ident}")
        clip = clips[ident]
        origin = clip["clip_start_sample"]
        row.pop("disposition")
        row.pop("use")
        row.update(source_begin_file=original_file, owner_confirmed_clip=ident, item_id=ident,
                   unique_id=clip["unique_id"], category=clip["category"], group=clip["group"],
                   recording=clip["recording"], acquisition_groups=clip["acquisition_groups"],
                   clip_start_s=start/SR, clip_stop_s=stop/SR,
                   start_sample=origin+start, end_sample=origin+stop)

    if adjudication["engine_scope"] != "approximate full marked clip":
        raise ValueError("Unsupported scope for engine observations")
    for row in observations:
        if row["label"] == "boat engine":
            clip = clips[row["item_id"]]
            row.update(engine_scope=adjudication["engine_scope"],
                       approximate_start_sample=clip["clip_start_sample"],
                       approximate_end_sample=clip["clip_end_sample"])


def apply_type_adjudications(observations, adjudication):
    by_selection = {row["selection"]: row for row in observations}
    for selection, approved in adjudication["confirmed_types"].items():
        row = by_selection[selection]
        original = [m for m in row["original_matches"]
                    if m["selection"] == approved["original_selection"]
                    and m["label"] == approved["original_label"] and m["time_iou"] >= .30]
        if (row["disposition"] != "class_conflict" or row["label"] != approved["label"]
                or row["item_id"] != approved["clip"] or len(original) != 1):
            raise ValueError(f"Confirmed subtype does not match the audit for selection {selection}")
        row.update(disposition="owner_confirmed_subtype",
                   supersedes={k: original[0][k] for k in ("table", "selection", "label")})
        if set(row["acquisition_groups"]) == {row["group"]}:
            row["use"] = "eligible"


def deduplicate(observations, clips):
    displayed, marks = defaultdict(list), defaultdict(list)
    for ident, clip in clips.items():
        displayed[clip["unique_id"]].append(ident)
    for row in observations:
        if row.get("disposition") != "cross_clip":
            marks[row["item_id"]].append(row)
    repeats = []
    for ids in displayed.values():
        if len(ids) != 2:
            continue
        left, right = (marks[i] for i in sorted(ids))
        pairs = joint_pairs(left, right)
        by_display = {entry["item_id"]:set() for entry in (*left,*right)}
        for i,j in pairs:
            a,b = left[i],right[j]
            by_display[a["item_id"]].add(a["selection"])
            by_display[b["item_id"]].add(b["selection"])
            if a["use"] == b["use"] == "eligible":
                b["use"] = "repeat_duplicate"
            elif a["use"] == "eligible" or b["use"] == "eligible":
                a["use"] = b["use"] = "repeat_unresolved"
        for row in (*left,*right):
            if row["use"] == "eligible" and row["selection"] not in by_display[row["item_id"]]:
                row["use"] = "repeat_unresolved"
        repeats.append(dict(clips=sorted(ids), rows=[len(left),len(right)], matched=len(pairs),
                            unmatched=[[r["selection"] for r in side
                                        if r["selection"] not in by_display[r["item_id"]]]
                                       for side in (left,right)]))
    accepted = defaultdict(list)
    for row in observations:
        if row["use"] != "eligible":
            continue
        first = row["original_matches"][0] if row["original_matches"] else None
        for previous in accepted[row["recording"]]:
            past = previous["original_matches"][0] if previous["original_matches"] else None
            ti, fi, _ = overlaps(rectangle(row), rectangle(previous))
            if ((first and past and (first["table"],first["selection"]) == (past["table"],past["selection"]))
                    or (row["label"] == previous["label"] and ti >= .30 and fi >= .10)):
                row["use"] = "overlapping_display_duplicate"
                break
        if row["use"] == "eligible":
            accepted[row["recording"]].append(row)
    return repeats


def make_overlay(observations, clips):
    accepted = defaultdict(list)
    for row in observations:
        if row["use"] == "eligible":
            accepted[row["item_id"]].append(dict(
                start_sample=row["start_sample"], end_sample=row["end_sample"],
                low_hz=row["low_hz"], high_hz=row["high_hz"], classes=[row["label"]],
                confidence="high", visibility="partial", points=[],
                reviewer_confidence=None, raven_selection=row["selection"]))
            if "supersedes" in row:
                accepted[row["item_id"]][-1]["supersedes"] = row["supersedes"]
    return {"schema":"dugong-review-overlay-v1","items":[dict(
        item_id=ident, unique_id=clip["unique_id"], recording=clip["recording"],
        group=clip["group"], reviewed_start_sample=clip["clip_start_sample"],
        reviewed_end_sample=clip["clip_end_sample"], sample_rate=SR,
        acquisition_groups=clip["acquisition_groups"], annotations=annotations,
        notes="Explicit accepted Raven boxes only; coverage and annotator confidence were not recorded.")
        for ident, annotations in accepted.items() for clip in (clips[ident],)]}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("raven", type=Path)
    parser.add_argument("--session", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--adjudication", type=Path)
    parser.add_argument("--key", type=Path, default=REVIEW/"private/key.json")
    parser.add_argument("--clips", type=Path, default=REVIEW/"public/audio")
    parser.add_argument("--original", type=Path, default=ARTIFACTS/"annotations.json")
    args = parser.parse_args()
    clips = read(args.key)["items"]
    session_path = args.session or args.raven.with_suffix(".json")
    session = read(session_path)
    positions, verified = timeline(session, clips, args.clips)
    observations = parse_table(args.raven, session, positions, clips)
    adjudication = read(args.adjudication) if args.adjudication else None
    if adjudication is not None:
        if adjudication["source_sha256"] != digest(args.raven):
            raise ValueError("Adjudication does not match this Raven export")
        apply_clip_adjudications(observations, adjudication, positions, clips)
    classify(observations, read(args.original))
    if adjudication is not None:
        apply_type_adjudications(observations, adjudication)
    repeats = deduplicate(observations, clips)
    overlay = make_overlay(observations, clips)
    if adjudication is not None:
        overlay.update(adjudication_sha256=digest(args.adjudication),
                       reference_code_sha256=digest(HERE/"review_reference.py"))
    eligible = [r for r in observations if r["use"] == "eligible"]
    if not eligible:
        raise ValueError("No verified, split-safe marks were eligible for supervision")
    result = dict(raven_sha256=digest(args.raven), session_sha256=digest(session_path),
                  original_sha256=digest(args.original), key_sha256=digest(args.key),
                  verified_samples=verified, displays=len(clips), rows=len(observations),
                  counts=dict(Counter(r["label"] for r in observations)),
                  dispositions=dict(Counter(r["disposition"] for r in observations)),
                  use=dict(Counter(r["use"] for r in observations)),
                  eligible_by_group={g:dict(Counter(r["label"] for r in eligible if r["group"] == g))
                                     for g in GROUPS},
                  repeats=repeats, observations=observations)
    if adjudication is not None:
        result["adjudication_sha256"] = digest(args.adjudication)
        result["approximate_engine_clips"] = len({r["unique_id"] for r in observations if "engine_scope" in r})
    dump(args.out/"overlay.json", overlay)
    dump(args.out/"annotation_audit.json", result)
    print(f"{len(observations)} Raven rows, {len(eligible)} eligible marks, "
          f"{len(clips)} clips verified from April PCM", flush=True)


if __name__ == "__main__":
    main()
