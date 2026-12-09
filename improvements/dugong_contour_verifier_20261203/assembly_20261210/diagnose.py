"""Separate owner-case checks and the 633/634 and long-trill replay fixtures."""
from collections import defaultdict

import numpy as np

from replay import (ARTIFACTS, FLOOR, HERE, IOUS, METHODS, OUT, SR, TAGS, Saved, april,
                    digest, dump, load_inputs, make_events, read, read_table)
from assemble import NAMES, extract_record, variants
from common import OLD
from event import intervals, iou_matrix, match
from metrics import _matching
from run_job import log_error

OWNER = ARTIFACTS/"review/public/human_annotation/april-b409d89fc5282a9d-review.json"
CLARIFICATION = HERE.parent/"alert_review/owner_clarifications_20261210.json"
CLOSE = "D1_080426/20260411_020000.flac"
LONG_TRILLS = "D1_120426/20260412_150000.flac"


def location(rows, ids, expected):
    select = np.flatnonzero(ids == expected)
    return rows[select[0]] if len(select) == 1 else None


def geometric_case(row, marks):
    left, = [m["sample"]/SR for m in marks if m["tool"] == "Call start"]
    right, = [m["sample"]/SR for m in marks if m["tool"] == "Call end"]
    iou, covered = iou_matrix(np.array([[left,right]]), row[None,:2])[0,0], defaultdict(list)
    for m in marks:
        if m["tool"] == "Contour point":
            t,f = m["sample"]/SR,m["hz"]
            covered[m["segment"]].append(row[0] <= t < row[1] and row[2] <= f <= row[3])
    return dict(owner_time_iou=float(iou), segments=[dict(segment=k, points=len(v), contained=int(sum(v)))
                                                     for k,v in covered.items()])


def owner_geometry(rows, ids, marks):
    # Existing-box hindsight is tabulated solely within the original
    # cutoff selections, with the label-free inference already frozen.
    left, = [m["sample"]/SR for m in marks if m["tool"] == "Call start"]
    right, = [m["sample"]/SR for m in marks if m["tool"] == "Call end"]
    quality = iou_matrix(np.array([[left,right]]), rows[:,:2])[0]
    candidates = [dict(id=int(ids[i])+1, **geometric_case(rows[i], marks))
                  for i in np.flatnonzero(quality > 0)]

    def points(x):
        return sum(v["contained"] for v in x["segments"])

    def key(x):
        return (x["owner_time_iou"], points(x), -x["id"])

    return dict(time_only=max(candidates,key=key),
                with_marked_band=max((x for x in candidates if points(x)),key=key,default=None))


def owner_cases(records, inventory, frozen):
    owner = read(OWNER)
    decisions = read(CLARIFICATION)
    if (owner["packet"] != decisions["packet"] or digest(OWNER) != decisions["export_sha256"]
            or len(owner["cases"]) != 12 or len(owner["answers"]) != 12):
        raise ValueError("Owner case provenance changed")
    sources = {x["case_id"]: x["owner_sound_source"] for x in decisions["clarifications"]}
    result = []
    for display, case in enumerate(owner["cases"], 1):
        key, tag = case["file"], case["arm"]
        group = inventory["recordings"][key]["group"]
        spec = Saved(ARTIFACTS, group, group, key)
        archive = ARTIFACTS/"evaluation"/tag/f"floor-{FLOOR:g}"/"calibration_selected"/"f2"/"raven"
        table = archive/f"{key}.Table.1.selections.txt"
        if digest(table) != case["table_sha256"]:
            raise ValueError(f"Archived Raven table differs for {case['id']}")
        source_rows, original_ids, _ = read_table(table)
        source_id = int(case["box"]["id"]) - 1
        source_row = location(source_rows, original_ids, source_id)
        if source_row is None:
            raise ValueError(f"Missing original selected candidate {case['id']}")
        box = case["box"]
        np.testing.assert_allclose(source_row[:4], [box["start"]/SR, box["end"]/SR, box["low"], box["high"]],
                                   rtol=0, atol=1e-7)
        item = load_inputs(spec, tag, inventory["recordings"][key], OUT, frozen["inference_sha256"])
        methods = make_events(records[key], item)
        answer = owner["answers"][case["id"]]
        negative = answer["verdict"] == "No target in box"
        case_row = dict(display=display, case=case["id"], file=key, tag=tag, source_id=source_id+1,
                        verdict=answer["verdict"], description=sources.get(case["id"],answer["detail"]),
                        is_verified_negative=negative, has_qualifying_path=bool(item.paths[source_id] >= 0),
                        features={name:float(value) for name,value in zip(NAMES,item.features[source_id],strict=True)})
        if not negative:
            case_row["source_box_owner"] = geometric_case(source_row, answer["marks"])
            case_row["best_existing_box_hindsight"] = owner_geometry(source_rows, original_ids, answer["marks"])
        comparisons = {}
        for method, x in methods.items():
            anchor = x.representatives[source_id]
            row = x.rows[anchor]
            by_profile = {}
            for profile in ("saved_f2", "calibrated_f2", "review_10"):
                folder = OUT/"predictions"/tag/method/profile
                p = folder/"raven"/f"{key}.Table.1.selections.txt"
                emitted, ids, _ = read_table(p)
                item_row = location(emitted, ids, anchor)
                by_profile[profile] = dict(group_emitted=item_row is not None,
                    original_candidate_emitted=bool(source_id in ids))
            comparisons[method] = dict(representative=int(anchor)+1, supports=int((x.representatives==anchor).sum()),
                                      profiles=by_profile, output_span=row[:4].tolist())
            if not negative:
                comparisons[method]["owner_agreement"] = geometric_case(row, answer["marks"])
        case_row["comparisons"] = comparisons
        result.append(case_row)
    positives = [x for x in result if not x["is_verified_negative"]]
    negatives = [x for x in result if x["is_verified_negative"]]
    assert len(positives)==8 and len(negatives)==4
    directions = dict.fromkeys(NAMES,1)
    directions.update(broadband_db=-1, runner_up_coverage=-1)
    rank = {}
    for field, direction in directions.items():
        comparisons = np.array([direction*(a["features"][field]-b["features"][field])
                                for a in positives for b in negatives])
        rank[field] = dict(favorable=int((comparisons>0).sum()), ties=int((comparisons==0).sum()),
                           unfavorable=int((comparisons<0).sum()))
    return dict(owner_export_sha256=digest(OWNER), candidates=result, favorable_pair_ordering_of_32=rank,
                path_supported=dict(calls=sum(x["has_qualifying_path"] for x in positives),
                                    verified_negatives=sum(x["has_qualifying_path"] for x in negatives)))


def close_pairs(records, inventory, frozen):
    record = records[CLOSE]
    truth = sorted((x for x in record.targets if x.selection in ("633","634")), key=lambda t: t.selection)
    assert [x.selection for x in truth] == ["633","634"]

    def recounted(rows, indices):
        return {str(iou):{truth[i].selection:int(indices[j])+1
                          for i,j,_ in _matching(truth, rows, iou, .10)} for iou in IOUS}

    result = {}
    group = inventory["recordings"][CLOSE]["group"]
    for tag in TAGS:
        x = load_inputs(Saved(ARTIFACTS, group, group, CLOSE), tag, inventory["recordings"][CLOSE],
                        OUT, frozen["inference_sha256"])
        y = make_events(record,x)
        found = {}
        for method, events in y.items():
            item = dict(pool=recounted(events.rows[events.ids],events.ids))
            for profile in ("saved_f2","calibrated_f2","review_10"):
                table = OUT/"predictions"/tag/method/profile/"raven"/f"{CLOSE}.Table.1.selections.txt"
                rows, ids, _ = read_table(table)
                item[profile] = recounted(rows, ids)
            found[method] = item
        result[tag] = found
    path = OLD/"artifacts/pilot/fit_123/mined_whole/D1_080426_20260411_020000.flac/0-144000000.npz"
    with np.load(path,allow_pickle=False) as saved:
        boxes = saved["reduced"]
    boxes = boxes[boxes[:,4] >= FLOOR]
    data, = extract_record(record.path, record.frames, [boxes])
    archived = {}
    for name, (rows, reps) in zip(METHODS, variants(boxes,boxes[:,4],data.tracks,data.summary,record.frames),strict=True):
        ids = np.flatnonzero(reps==np.arange(len(rows)))
        archived[name] = recounted(rows[ids],ids)
    result["historical_pilot_geometry_with_archived_generator_rank"] = archived
    return result


def long_trills(records):
    truth = records[LONG_TRILLS].targets
    requested = {"77","84","109"}
    out = {}
    for tag in TAGS:
        out[tag] = {}
        for method in METHODS:
            out[tag][method] = {}
            for profile in ("saved_f2","review_10"):
                table = OUT/"predictions"/tag/method/profile/"raven"/f"{LONG_TRILLS}.Table.1.selections.txt"
                rows, ids, _ = read_table(table)
                pairs = {i:j for i,j,_ in match(intervals(truth), rows[:,:2], .30)}
                detail = {}
                for i,t in enumerate(truth):
                    if t.selection not in requested:
                        continue
                    time_overlap = (rows[:,0]<t.end) & (rows[:,1]>t.start)
                    band_overlap = iou_matrix(np.array([[t.low,t.high]]),rows[:,2:4])[0] >= .10
                    detail[t.selection] = dict(selected_in_time_and_band=int((time_overlap&band_overlap).sum()),
                                               matched_id=int(ids[pairs[i]])+1 if i in pairs else None)
                assert set(detail)==requested
                out[tag][method][profile] = detail
    return out


def main():
    try:
        records, _, inventory = april(ARTIFACTS)
        frozen = read(OUT/"CALIBRATION_FREEZE.json")
        print("auditing the 12 owner challenges and both close-pair sources", flush=True)
        cases = owner_cases(records,inventory,frozen)
        close = close_pairs(records,inventory,frozen)
        trills = long_trills(records)
        dump(OUT/"diagnostics.json",dict(owner=cases,close_pair=close,long_trills=trills))
        print("owner, close pair and long-trill diagnostics verified", flush=True)
    except Exception as error:
        log_error("dugong assembly owner and fixture diagnostics",error,output=str(OUT))
        raise


if __name__ == "__main__":
    main()
