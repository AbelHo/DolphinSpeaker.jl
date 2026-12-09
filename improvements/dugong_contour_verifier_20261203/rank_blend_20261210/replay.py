"""Fixed equal interleave of two existing April review queues; no truths in selection."""
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ART = HERE.parent / "artifacts"
sys.path.insert(0, str(HERE.parents[1] / "tonal_ridge_20261128"))
from event import match


def read_queue(tag, profile):
    root = ART / "assembly_20261210" / "predictions" / tag / "extent" / profile / "raven"
    queue = []
    files = sorted(root.rglob("*.txt"))
    assert len(files) == 150
    for path in files:
        key = path.relative_to(root).as_posix().removesuffix(".Table.1.selections.txt")
        with path.open() as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                ident = key, int(row["Candidate ID"])
                bounds = int(row["Begin Sample"]), int(row["End Sample"])
                queue.append((float(row["Rank Score"]), ident, bounds))
    return sorted(queue, key=lambda row: (-row[0], row[1]))


def interleave(queues, slots):
    selected = {}
    iters = [iter(q) for q in queues]
    while len(selected) < slots:
        for source in iters:
            row = next(r for r in source if r[1] not in selected)
            selected[row[1]] = row
            if len(selected) == slots:
                break
    return list(selected.values())


def score(queue, labels, iou):
    per_file = defaultdict(list)
    for _, (key, ident), bounds in queue:
        per_file[key].append((ident, bounds))
    hits = {}
    for key, rows in per_file.items():
        truth = labels[key]
        target = np.array([(x["start_sample"], x["stop_sample"]) for x in truth]).reshape(-1, 2)
        predictions = np.array([b for _, b in sorted(rows)])
        for i, _, _ in match(target/48000, predictions/48000, iou):
            hits[(key,truth[i]["selection"])] = truth[i]["disposition"]
    return hits


def main():
    labels = defaultdict(list)
    for r in json.loads((ART/"annotations.json").read_text()):
        if r["disposition"] in {"chirp","trill"}:
            labels[r["recording"]].append(r)
    result = {}
    for profile, slots in (("review_2",247),("review_10",1233),("review_50",6166)):
        queues = [read_queue(tag,profile) for tag in ("box-only","raven-20261209-corrected")]
        assert all(len(q)==slots for q in queues)
        mixed = interleave(queues,slots)
        for threshold in (.30,.50):
            a,b,c = [score(q,labels,threshold) for q in [*queues,mixed]]
            result[f"{profile}_{threshold}"] = {
                "slots":slots,"box":dict(Counter(a.values())),"reviewed":dict(Counter(b.values())),
                "interleaved":dict(Counter(c.values())), "union_of_original_matched_target_ids":len(a.keys()|b.keys()),
                "gained_vs_box":dict(Counter(c[k] for k in c.keys()-a.keys())),
                "lost_vs_box":dict(Counter(a[k] for k in a.keys()-c.keys()))}
    assert [sum(result["review_10_0.3"][k].values()) for k in ("box","reviewed")] == [330,311]
    (HERE/"results.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result["review_10_0.3"]))


if __name__ == "__main__":
    main()
