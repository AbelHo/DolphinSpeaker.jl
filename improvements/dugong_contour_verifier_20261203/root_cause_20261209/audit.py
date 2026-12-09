"""Describe existing April selections using published profiles. No fitting or cutoff search."""
from collections import Counter, defaultdict
from hashlib import sha256
import csv
import json
from pathlib import Path
import sys

import numpy as np
from sklearn.metrics import average_precision_score

HERE = Path(__file__).resolve().parent
ART = HERE.parent / "artifacts"
sys.path.insert(0, str(HERE.parents[1] / "tonal_ridge_20261128"))
from event import match

TAGS = ("box-only", "raven-20261209-corrected")
PROFILES = ("f2", "f1", "review_2", "review_10", "review_50")
SR = 48000


def read(path):
    return json.loads(path.read_text())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def group(row, fields, counts):
    for keys in fields:
        counts["/".join(keys)]["|".join(str(row[k]) for k in keys)] += 1


def partition(box, targets):
    """All distances in samples. Take the best qualifying edge to any target."""
    if not len(targets):
        return "no_target", "no_target"
    a, b, lo, hi = box
    inter = np.minimum(b, targets[:, 1]) - np.maximum(a, targets[:, 0])
    union = np.maximum(b, targets[:, 1]) - np.minimum(a, targets[:, 0])
    band_inter = np.minimum(hi, targets[:, 3]) - np.maximum(lo, targets[:, 2])
    band_union = np.maximum(hi, targets[:, 3]) - np.minimum(lo, targets[:, 2])
    time = inter >= .30 * union
    band = band_inter >= .10 * band_union
    if (time & band).any():
        return "duplicate_band", "eligible_band"
    if time.any():
        return "duplicate_time", "eligible_wrong_band"
    near = inter >= -.25 * SR
    if near.any():
        return "near", ("overlap" if inter.max() > 0 else "adjacent") + (
            "_band" if (near & band).any() else "_wrong_band")
    return "distant", "distant"


def bins(value, edges, labels):
    return labels[np.searchsorted(edges, value, side="right")]


def selections(root, records, labels, expected):
    manifest = read(root / "raven_manifest.json")
    assert records.keys() == manifest["files"].keys()
    obs, hit_targets = {}, set()
    counts = defaultdict(Counter)
    for key, info in records.items():
        source = root / "raven" / (key + ".Table.1.selections.txt")
        assert digest(source) == manifest["files"][key]["sha256"]
        with source.open(newline="") as f:
            rows = sorted(csv.DictReader(f, delimiter="\t"), key=lambda x: int(x["Candidate ID"]))
        canonical = [x for x in labels[key] if x["disposition"] in ("chirp", "trill")]
        others = [x for x in labels[key] if x["disposition"] not in ("chirp", "trill", "checkpoint")
                  and x["stop_sample"] > x["start_sample"]]
        truth = np.array([[x["start_sample"], x["stop_sample"], x["low_hz"], x["high_hz"]]
                          for x in canonical]).reshape(-1, 4)
        det = np.array([[int(x["Begin Sample"]), int(x["End Sample"]), float(x["Low Freq (Hz)"]),
                         float(x["High Freq (Hz)"])] for x in rows]).reshape(-1, 4)
        pairs = match(truth[:, :2]/SR, det[:, :2]/SR, .30)
        hit = {j for _, j, _ in pairs}
        covered = {i for i, _, _ in pairs}
        hit_targets.update((key, canonical[i]["selection"]) for i, _, _ in pairs)
        for j, (r, box) in enumerate(zip(rows, det)):
            cat, fine = partition(box, truth)
            kinds = {x["disposition"] for x in others
                     if x["start_sample"] < box[1] and x["stop_sample"] > box[0]}
            if j in hit:
                cat = "matched"
            elif cat in ("distant", "no_target") and kinds:
                cat = "other"
            is_hit = cat == "matched"
            a, b, lo, hi = box
            o = dict(cat=cat, fine=fine, status="hit" if is_hit else "unmatched",
                     date=Path(key).name[:8], file=key, filetype="with_target" if len(truth) else "no_target",
                     annotations="has_rows" if labels[key] else "no_rows", head=r["CNN Head"],
                     band=bins((lo+hi)/2, [2000,4000,8000], ("<2","2-4","4-8","8+")),
                     length=bins((b-a)/SR, [.08,.16,.32], ("<80","80-160","160-320","320+")),
                     seconds=int(a)/SR)
            ident = (key, int(r["Candidate ID"]))
            assert ident not in obs
            obs[ident] = o
            group(o, [("cat",), ("status","head"), ("status","length"), ("status","band"),
                      ("cat","date"), ("cat","filetype"), ("cat","annotations"), ("cat","fine"),
                      ("status","filetype"), ("status","file")], counts)
            if cat in ("near", "duplicate_band", "duplicate_time"):
                # Describe one plausible parent only. Prioritize a qualifying band,
                # then time IoU and distance. This does not assign acoustic identity.
                inter = np.minimum(b,truth[:,1]) - np.maximum(a,truth[:,0])
                union = np.maximum(b,truth[:,1]) - np.minimum(a,truth[:,0])
                tiou = np.maximum(inter,0) / union
                band_overlap = np.minimum(hi,truth[:,3])-np.maximum(lo,truth[:,2])
                compatible = band_overlap >= .10*(np.maximum(hi,truth[:,3])-np.minimum(lo,truth[:,2]))
                valid = inter >= -.25*SR if cat == "near" else tiou >= .30
                parent = np.lexsort((inter, tiou, compatible, valid))[-1]
                t = canonical[parent]
                duration = t["stop_sample"] - t["start_sample"]
                parent_key = f"{key}#{t['selection']}"
                counts["local_parent"][parent_key] += 1
                if cat == "near" and t["disposition"] == "trill":
                    state = "matched" if parent in covered else "missed"
                    counts["near_trill_parent"][state+"|"+parent_key] += 1
                fit_inside = t["start_sample"] <= a and b <= t["stop_sample"]
                counts["local_geometry"][f"{cat}|{t['disposition']}|inside={fit_inside}"] += 1
                ratio = bins(duration/(b-a), [1, 2, 4, 10], ("<1","1-2","2-4","4-10","10+"))
                counts["local_length_ratio"][cat+"|"+ratio] += 1
            if cat == "other":
                counts["other_kind"]["+".join(sorted(kinds))] += 1
    h = counts["cat"]["matched"]
    assert (h, len(obs)-h) == (expected["tp"], expected["fp"]) == (manifest["tp"], manifest["unmatched"])
    return obs, hit_targets, counts


def contrast(obs, targets):
    out = {}
    for name, day in (("all", ""), ("April13", "20260413")):
        a,b = [{k for k,v in arm.items() if v["date"].startswith(day)} for arm in obs]
        tally = {}
        for tag,selected,side in (("retained_before",a&b,0), ("retained_after",a&b,1),
                                  ("removed",a-b,0), ("added",b-a,1)):
            counts = defaultdict(Counter)
            for k in selected:
                o = obs[side][k]
                group(o, [("cat",),("cat","file"),("status","date"),("cat","band"),
                          ("cat","length"),("cat","head")], counts)
            tally[tag] = counts
        ta,tb = [{k for k in target if Path(k[0]).name.startswith(day)} for target in targets]
        tally["target_overlap"] = dict(shared=len(ta&tb), lost=len(ta-tb), gained=len(tb-ta))
        out[name] = tally
    return out


def april13_arms(records, labels, summaries, observed):
    arms = ("event", "trace", "trace_mined")
    ids = defaultdict(set)
    eligible, scores = [], defaultdict(list)
    for key in records:
        if not Path(key).name.startswith("20260413"):
            continue
        folder = ART/"generators/AB/proposals/C"
        proposal = folder / (key+".npz")
        proposal_hash = digest(proposal)
        with np.load(proposal) as data:
            boxes = data["reduced"]
            boxes = boxes[boxes[:,4] >= .075]
        y = np.zeros(len(boxes), dtype=bool)
        for mark in labels[key]:
            if mark["disposition"] not in ("chirp", "trill"):
                continue
            t,u = mark["start_sample"]/SR,mark["stop_sample"]/SR
            l,h = mark["low_hz"],mark["high_hz"]
            y |= ((np.minimum(u,boxes[:,1])-np.maximum(t,boxes[:,0]) >= .3*(np.maximum(u,boxes[:,1])-np.minimum(t,boxes[:,0])))
                  & (np.minimum(h,boxes[:,3])-np.maximum(l,boxes[:,2]) >= .1*(np.maximum(h,boxes[:,3])-np.minimum(l,boxes[:,2]))))
        eligible.append(y)
        for tag in TAGS:
            path = ART/"verifiers"/tag/"floor-0.075/C/scores/C"/(key+".npz")
            assert read(path.with_suffix(".receipt.json"))["proposal_sha256"] == proposal_hash
            with np.load(path) as values:
                for arm in arms:
                    score = values[arm]
                    assert len(score) == len(y)
                    scores[tag,arm].append(score)
                    cut = summaries[tag]["split"]["C"]["cutoffs"][arm]["f2"]
                    ids[tag,arm].update((key, int(i+1)) for i in np.flatnonzero(score >= cut))
    y = np.concatenate(eligible)
    table = {}
    for i,tag in enumerate(TAGS):
        sel = summaries[tag]["split"]["C"]["chooser"]
        assert ids[tag,sel] == {k for k,v in observed[i].items() if v["date"] == "20260413"}
        for arm in arms:
            s = summaries[tag]
            row = s["results"][arm]["profiles"]["f2"]["metrics"]["by_date"]["20260413"]["0.3"]
            assert row["tp"]+row["fp"] == len(ids[tag,arm])
            table[tag,arm] = dict(cut=s["split"]["C"]["cutoffs"][arm]["f2"], matched=row["tp"],
                                  unmatched=row["fp"], candidate_AP=average_precision_score(y,np.concatenate(scores[tag,arm])))
    overlaps = {}
    for arm1 in arms:
        for arm2 in arms:
            a,b = ids[TAGS[0],arm1], ids[TAGS[1],arm2]
            overlaps[arm1+" to "+arm2] = dict(common=len(a&b), removed=len(a-b), added=len(b-a))
    return dict(proposals=len(y), joint_eligible=int(y.sum()), overlap=overlaps,
                arms={tag+" "+arm:value for (tag,arm),value in table.items()})


def main():
    records = read(ART/"inventory.json")["recordings"]
    labels = defaultdict(list)
    for x in read(ART/"annotations.json"):
        labels[x["recording"]].append(x)
    sources = {tag:ART/"evaluation"/tag/"floor-0.075" for tag in TAGS}
    summaries = {tag:read(root/"summary.json") for tag,root in sources.items()}
    result = dict(summary_sha256={tag:digest(root/"summary.json") for tag,root in sources.items()},
                  labels_sha256=digest(ART/"annotations.json"), profiles={})
    for p in PROFILES:
        obs, target, by_fit = [], [], {}
        for tag in TAGS:
            point = summaries[tag]["results"]["calibration_selected"]["profiles"][p]["metrics"]
            detections, truth_ids, counts = selections(sources[tag]/"calibration_selected"/p, records, labels,
                                                       point["thresholds"]["0.3"])
            obs.append(detections)
            target.append(truth_ids)
            by_fit[tag] = counts
        result["profiles"][p] = dict(fits=by_fit, changes=contrast(obs,target))
        if p == "f2":
            result["april13"] = april13_arms(records, labels, summaries, obs)
    brief = dict(summary_sha256=result["summary_sha256"], april13=result["april13"], profiles={}, crossed_f2={})
    for profile, details in result["profiles"].items():
        brief["profiles"][profile] = {
            tag: {field: counts[field] for field in ("cat", "cat/date", "local_geometry", "status/filetype")}
            for tag, counts in details["fits"].items()}
    for fit in TAGS:
        for choices in TAGS:
            tally = Counter()
            for record_group, split in summaries[choices]["split"].items():
                arm = split["chooser"]
                dates = {Path(key).name[:8] for key, r in records.items() if r["group"] == record_group}
                per_date = summaries[fit]["results"][arm]["profiles"]["f2"]["metrics"]["by_date"]
                for date in dates:
                    row = per_date[date]["0.3"]
                    tally.update({k: row[k] for k in ("tp", "fp", "fn")})
            brief["crossed_f2"][fit+" with choices from "+choices] = dict(tally)
    (HERE/"summary.json").write_text(json.dumps(brief, sort_keys=True, indent=2)+"\n")
    (HERE/"counts.json").write_text(json.dumps(result, sort_keys=True, indent=2)+"\n")


if __name__ == "__main__":
    main()
