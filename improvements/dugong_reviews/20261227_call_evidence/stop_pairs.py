"""Apply exactly the same unlabeled audibility rule to known pauses and continuous fades."""

from collections import defaultdict
import csv
import gzip
import numpy as np
from restore_api import restore
from persistent import POLICIES, proposals, spans
from corpus import SUM, ART, OLD, POOLS, load, read, tsv

restore()
import injections as test  # noqa: E402

METRICS = ("detected", "both", "bridge", "split", "inside_parent", "located")
CONDITIONS = ("natural_one", "natural_two")


def local(event, no):
    return dict(
        event,
        frame=event["frame"] - no * test.CORE,
        start=event["start"] - no * test.DUR,
        end=event["end"] - no * test.DUR,
    )


def measure(raw, events, no, meta, pitch):
    parts = {m: [] for m in POLICIES}
    center = (no + 0.5) * test.DUR
    for j, e in enumerate(events):
        if not center - 1.0 < (e["start"] + e["end"]) / 2 < center + 1.0:
            continue
        v = local(e, no)
        v["others"] = [local(a, no) for a in e["others"]]
        if v["end"] <= meta["begin"] / test.SR or v["start"] >= meta["end"] / test.SR:
            continue
        energy = test.envelope.track(test.Wave(raw), v)
        u = test.line(j, v, energy)
        active, cuts, valley = proposals(
            energy[:, 0].astype(float), energy[:, 1].astype(float), u.odds, test.DT
        )
        cache = {}
        for mode in POLICIES:
            points = valley if mode.startswith("trough") else cuts
            chunks = spans(u.length, test.DT, mode, active, [a for a, _ in points])
            for a, b in chunks:
                start, end, *_ = test.box(u, a, b, "grown" if mode == "whole" else "padded", test.DUR)
                if end <= meta["begin"] / test.SR or start >= meta["end"] / test.SR:
                    continue
                if (a, b) not in cache:
                    i, k = np.searchsorted(v["frame"], v["frame"][0] + np.array([a, b]))
                    if k <= i:
                        continue
                    child = test.piece(v, int(i), int(k))
                    cache[a, b] = test.active(child, meta, pitch)
                parts[mode].append((start, end, *cache[a, b], j))
    return {m: test.outcome(v, meta) for m, v in parts.items()}


def experiment():
    rows = []
    meta = read(OLD / "injections" / "stimuli.json")
    with gzip.open(OLD / "injections" / "trials.tsv.gz", "rt") as src:
        frozen = {
            (r["pool"], r["tag"], int(r["pair"]), r["mode"]): r
            for r in csv.DictReader(src, delimiter="\t")
            if r["tag"] in CONDITIONS
        }
    for base in range(0, 400, 10):
        x = [load(test.BASE / "stimuli" / f"{i:03}.npz") for i in range(base, base + 10)]
        for p in POOLS:
            for s, tag in enumerate(CONDITIONS):
                path = test.BASE / "trials" / f"{base:03}" / p / (tag + ".npz")
                events = test.calls.group(test.hear.load(path))
                for j, d in enumerate(x):
                    m = meta[base + j]
                    assert test.sha(d["x"].tobytes()) == m["bed_sha256"]
                    assert test.sha(d["signal"].tobytes()) == m["target_sha256"]
                    raw = d["x"].copy()
                    raw[m["begin"] : m["end"]] += d["signal"][s] * m["gain"]
                    result = measure(raw, events, j, m, d["f"])
                    for method, k in (("whole", "grown"), ("pad", "padded"), ("trough", "conservative")):
                        prior = frozen[p, tag, base + j, k]
                        for metric in METRICS:
                            assert result[method][metric] == (prior[metric] == "True"), (
                                p,
                                tag,
                                base + j,
                                k,
                                metric,
                            )
                    for method, r in result.items():
                        rows.append(
                            dict(
                                pool=p,
                                pair=base + j,
                                tag=tag,
                                method=method,
                                **{k: int(r[k]) for k in METRICS},
                            )
                        )
    assert len(rows) == 400 * len(POOLS) * 2 * len(POLICIES)
    tsv(ART / "stop_pairs.tsv", rows)
    return rows


def summary(rows):
    by = defaultdict(dict)
    for row in rows:
        by[row["pool"], row["method"], row["tag"]][int(row["pair"])] = row
    result = []
    for p in POOLS:
        for method in POLICIES:
            for k in METRICS:
                a, b = (
                    np.array([int(by[p, method, tag][n][k]) for n in range(400)], bool) for tag in CONDITIONS
                )
                result.append(
                    dict(
                        pool=p,
                        method=method,
                        measure=k,
                        fade=a.sum(),
                        stop=b.sum(),
                        fade_only=(a & ~b).sum(),
                        stop_only=(b & ~a).sum(),
                    )
                )
                if k == "split":
                    print(p, method, a.sum(), b.sum())
    return result


if __name__ == "__main__":
    tsv(SUM / "stop_pairs.tsv", summary(experiment()))
