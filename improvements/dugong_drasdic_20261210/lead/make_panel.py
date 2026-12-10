"""Freeze actual owner decisions and chronological, recording-disjoint April replay roles."""
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
OLD = HERE.parents[1] / "dugong_contour_verifier_20261203"
ART = OLD / "artifacts"
EXPORT = ART / "review/public/human_annotation/april-b409d89fc5282a9d-review.json"
OWNER = OLD / "alert_review/owner_clarifications_20261210.json"
NATIVE_SR = 48000
# Cumulative reuse of existing decisions. Display numbers differ from case IDs.
SUPPORT = [1, 6, 5, 10, 11]
VERIFIED = {1:"trill", 6:"chirp", 5:"water sound", 10:"trill", 11:"diffuse noise"}


def read(path):
    return json.loads(path.read_text())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def day(key):
    return Path(key).name[:8]


def main():
    exported = read(EXPORT)
    notes = read(OWNER)
    assert notes["export_sha256"] == digest(EXPORT)
    water = {x["display"]: x["case_id"] for x in notes["clarifications"]}
    assert water == {2: "case-08", 5: "case-10"}
    files = read(ART/"inventory.json")["recordings"]
    ann = read(ART/"annotations.json")
    order = []
    checks = []
    for n, case in enumerate(exported["cases"], 1):
        answer = exported["answers"][case["id"]]
        rate = case["rate"]
        assert rate == NATIVE_SR and case["file"] in files
        if answer["verdict"] == "No target in box":
            observation = "water sound" if n in water else answer["detail"].lower()
            a,b = case["box"]["start"], case["box"]["end"]
            context_scope = "owner-negative inside detector time and frequency box only"
        else:
            observation = next(k.lower() for k in ("Chirp","Trill") if k in (answer["verdict"],answer["detail"]))
            a, = [m["sample"] for m in answer["marks"] if m["tool"]=="Call start"]
            b, = [m["sample"] for m in answer["marks"] if m["tool"]=="Call end"]
            context_scope = "owner marked this call; other intervals are not exhaustively reviewed"
        assert case["start"] <= a < b <= case["end"] <= files[case["file"]]["frames"]
        row = dict(display=n, case_id=case["id"], file=case["file"], observation=observation,
                   audio_start_sample=case["start"], audio_end_sample=case["end"],
                   event_start_sample=a,event_end_sample=b,
                   detector_band_hz=[case["box"]["low"],case["box"]["high"]],
                   candidate_id=case["box"]["id"], scope=context_scope)
        if n in SUPPORT:
            assert observation==VERIFIED[n]
            order.append(row)
        else:
            checks.append(row)

    order.sort(key=lambda x: SUPPORT.index(x["display"]))
    assert [x["display"] for x in order]==SUPPORT
    source=sorted(k for k in files if k.startswith("D1_080426/") and day(k)<="20260410")
    calibration=sorted(k for k in files if k.startswith("D1_080426/") and day(k)=="20260411")
    query=sorted(k for k in files if k.startswith("D1_120426/") and
                 Path(k).name >= "20260413_100000.flac")
    support={x["file"] for x in order}
    assert not (support & (set(source)|set(calibration)|set(query)))
    assert all(Path(k).name < Path(query[0]).name for k in support)
    assert set(source).isdisjoint(calibration) and set(query).isdisjoint(source+calibration)
    withheld=[r for r in checks if r["file"] in query]
    assert 2 in {r["display"] for r in withheld}
    assert 5 not in {r["display"] for r in withheld}

    doc = dict(schema="dugong-drasdic-reviewed-feedback-v1", recording_sample_rate=NATIVE_SR,
               review_export_sha256=digest(EXPORT), reviewer_clarifications_sha256=digest(OWNER),
               inventory_sha256=digest(ART/"inventory.json"),
               annotations_sha256=digest(ART/"annotations.json"),
               decisions_in_budget_order=order, held_owner_checks=withheld,
               source_files=source, calibration_files=calibration, query_files=query,
               exposure={})
    for name, keys in [("source",source),("calibration",calibration),("query",query)]:
        scope=set(keys)
        counts=Counter(r["disposition"] for r in ann if r["recording"] in scope and r["disposition"] in {"chirp","trill"})
        frames=sum(files[k]["frames"] for k in keys)
        doc["exposure"][name]=dict(files=len(scope),frames=frames,hours=frames/NATIVE_SR/3600,
                                   targets=dict(counts))
    path=HERE/"correction_panel.json"
    expected=json.dumps(doc,indent=2)+"\n"
    if path.exists() and path.read_text()!=expected:
        raise ValueError("Panel changed; preserve the original and version the replacement")
    path.write_text(expected)
    print(digest(path))
    print(json.dumps(doc["exposure"]))


if __name__=="__main__":
    main()
