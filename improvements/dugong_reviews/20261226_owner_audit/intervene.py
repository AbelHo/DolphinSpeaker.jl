"""Replay natural-bed fade/stop pairs with new interval readouts. Uses the local cached stimuli."""

import sys
from collections import defaultdict

import numpy as np

import visibility
from highlights import MODES, variants
from shared import BASE, LAB, POOLS, load, read, save, sha, table, write

sys.path.insert(0, str(BASE))
import injections as I  # noqa: E402

MODES = MODES + visibility.MODES
TAGS = ("natural_one", "natural_two")
SCORES = ("detected", "both", "split", "bridge", "located", "inside_parent")


def measure(raw, events, row, truth, cut):
    parts = {m: [] for m in ("grown", *MODES)}
    wave = I.Wave(raw)
    for j, e in enumerate(events):
        if e["end"] <= row["begin"] / I.SR or e["start"] >= row["end"] / I.SR:
            continue
        energy = I.envelope.track(wave, e)
        spans = variants(energy)
        spans.update(visibility.variants(energy, cut))
        spans["grown"] = [(0, len(energy))]
        cache = {}
        for m, intervals in spans.items():
            for a, b in intervals:
                start, end = e["start"] + a * I.DT, e["start"] + b * I.DT
                if end <= row["begin"] / I.SR or start >= row["end"] / I.SR:
                    continue
                if (a, b) not in cache:
                    left, right = np.searchsorted(e["frame"], e["frame"][0] + np.array([a, b]))
                    if left < right:
                        sub = I.piece(e, int(left), int(right))
                        cache[a, b] = I.active(sub, row, truth)
                    else:
                        cache[a, b] = (0.0, 0.0)
                parts[m].append((start, end, *cache[a, b], j))
    return {k: I.outcome(v, row) for k, v in parts.items()}


def local_events(grouped, j):
    center = (j + 0.5) * I.DUR

    def adjust(q):
        return dict(
            q, frame=q["frame"] - j * I.CORE, start=q["start"] - j * I.DUR, end=q["end"] - j * I.DUR
        )

    events = []
    for e in grouped:
        if center - 1.0 < (e["start"] + e["end"]) / 2 < center + 1.0:
            q = adjust(e)
            q["others"] = [adjust(u) for u in e["others"]]
            events.append(q)
    return events


def main():
    cuts = visibility.thresholds()
    prior = {
        (v["pool"], v["tag"], int(v["pair"])): v
        for v in table(LAB / "injections/trials.tsv.gz")
        if v["mode"] == "grown" and v["tag"] in TAGS
    }
    prep = read(LAB / "injections/stimuli.json")
    assert len(prep) == 400 and len(prior) == 1600
    rows = []
    hashes = {}
    for start in range(0, len(prep), I.BLOCK):
        block = prep[start : start + I.BLOCK]
        stimuli = [load(I.BASE / "stimuli" / f"{v['pair']:03}.npz") for v in block]
        for row, z in zip(block, stimuli):
            assert (
                I.sha(z["x"].tobytes()) == row["bed_sha256"]
                and I.sha(z["signal"].tobytes()) == row["target_sha256"]
            )
        for pool in POOLS:
            for i, tag in enumerate(TAGS):
                path = I.BASE / "trials" / f"{start:03}" / pool / (tag + ".npz")
                hashes[str(path.relative_to(I.BASE))] = sha(path)
                grouped = I.calls.group(I.hear.load(path))
                for j, (r, z) in enumerate(zip(block, stimuli)):
                    raw = z["x"].copy()
                    raw[r["begin"] : r["end"]] += z["signal"][i] * r["gain"]
                    measures = measure(raw, local_events(grouped, j), r, z["f"], cuts[r["group"]])
                    old = prior[pool, tag, r["pair"]]
                    for name in SCORES:
                        assert measures["grown"][name] == (old[name] == "True"), (
                            pool,
                            tag,
                            r["pair"],
                            name,
                        )
                    for mode, y in measures.items():
                        rows.append(
                            dict(
                                pair=r["pair"],
                                group=r["group"],
                                bed=r["bed"],
                                pool=pool,
                                tag=tag,
                                mode=mode,
                                **{k: int(y[k]) for k in SCORES},
                            )
                        )
        if (start + I.BLOCK) % 100 == 0:
            print("complete pairs per front end", start + I.BLOCK, flush=True)
    write("interventions.tsv", rows)
    results = summarize(rows)
    save(
        "intervention_sources.json",
        dict(
            inputs=hashes,
            stimuli=sha(LAB / "injections/stimuli.json"),
            reference=sha(LAB / "injections/trials.tsv.gz"),
            checks=len(prior) * len(SCORES),
            comparisons=results,
        ),
    )
    for p in POOLS:
        print(p, [(k, v["split"]["one"], v["split"]["two"]) for k, v in results[p].items()])


def summarize(rows):
    data = defaultdict(dict)
    for r in rows:
        data[r["pool"], r["mode"], r["pair"]][r["tag"]] = r
    out = {}
    for p in POOLS:
        out[p] = {}
        for name in ("grown", *MODES):
            out[p][name] = {}
            for metric in SCORES:
                pairs = np.array(
                    [[int(data[p, name, i][tag][metric]) for tag in TAGS] for i in range(400)], bool
                )
                a, b = pairs.T
                out[p][name][metric] = dict(
                    one=a.sum(), two=b.sum(), only_one=(a & ~b).sum(), only_two=(b & ~a).sum()
                )
    return out


if __name__ == "__main__":
    main()
