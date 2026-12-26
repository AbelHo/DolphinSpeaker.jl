"""Check archives, disjoint group calibration, row selection and Raven exports without project imports."""

from collections import Counter, defaultdict
import csv
import io
from zipfile import ZipFile
import numpy as np
import networkx as nx
from scipy.stats import rankdata

from certify import (
    FILES,
    FREQ,
    HERE,
    OLD,
    OUT,
    POOLS,
    REF,
    RECORD,
    KIND,
    TIME,
    digest,
    load,
    read,
    table,
    write,
)

AUDIT = HERE.parent / "20261226_owner_audit/results"


def acquisition():
    scan = read(OUT / "scan_index.json")
    cfg = read(OUT / "scan_spec.json")
    for name, h in cfg["code"].items():
        assert digest(HERE / name) == h
    physical = read(OUT / "physical_scan.json")
    for name, h in physical["sources"].items():
        assert digest(HERE / name) == h
    assert len(FILES) == 149 and len(scan["empty"]) == 1
    assert len(scan["hashes"]) == len(physical["inputs"]) == len(FILES)
    tally = Counter()
    for i, rec in enumerate(FILES):
        source = OUT / f"scan/{i:03}.npz"
        data = OUT / f"physical/{i:03}.npz"
        meta = read(source.with_suffix(".json"))
        assert meta["key"] == rec and meta["digest"] == scan["hashes"][rec] == digest(source)
        assert digest(data) == physical["inputs"][rec]
        phys = load(data)
        assert str(phys["scan"]) == digest(source) and np.isfinite(phys["features"]).all()
        assert str(phys["method"]) == physical["token"]
        assert (phys["ids"][:, 1] == i).all()
        tally["remeasured_lines"] += len(phys["ids"])
        z = load(source)
        for mode in ("real", "null"):
            cells = []
            for name, (n, shift) in cfg["specs"].items():
                view = mode + "_" + name
                log = meta["measures"][view]
                cells.append(log["cnn_cells_per_ear"])
                assert log["posterior_frames"] == (meta["frames"] - shift) // (n // 4) + 1
                for p in POOLS:
                    sub = view + "_" + p + "__"
                    offsets = z[sub + "offset"]
                    assert offsets[0] == 0 and (np.diff(offsets) > 0).all()
                    assert len(offsets) - 1 == log[p]["events"] == len(z[sub + "core"])
                    assert (
                        offsets[-1]
                        == log[p]["observations"]
                        == len(z[sub + "frame"])
                        == len(z[sub + "bin"])
                    )
                    assert np.all((z[sub + "frame"] >= 0) & (z[sub + "frame"] < log["posterior_frames"]))
                    assert np.all((z[sub + "bin"] >= 0) & (z[sub + "bin"] < 288 * n // 1024))
                    tally["raw_" + mode] += len(offsets) - 1
                    tally["per_file_scans"] += 1
            assert len(set(cells)) == 1
            tally[mode + "_cells_each_view"] += cells[0]
    assert tally["real_cells_each_view"] == tally["null_cells_each_view"]
    return dict(tally)


def verify_choices(p):
    """Recalculate the previous calibration masks and transfer with independent empirical ranks."""
    root = OUT / p
    t = load(root / "lines.npz")
    old_data = load(OLD / "rank" / p / "calibration.npz")
    r = load(OLD / "routing" / p / "predictions.npz")
    prep = read(OLD / "routing" / p / "cuts.json")["cuts"]
    origin = read(AUDIT / "transfer.json")["pools"][p]["cuts"]
    anchors = load(AUDIT / p / "transfer.npz")["score_peak"]
    with np.load(OLD / f"tracks/{p}.npz") as tr:
        power = -tr["x"][tr["eligible"], 11]
    families = load(root / "families.npz")
    scores = load(root / "frozen_scores.npz")
    masks = load(root / "masks.npz")
    info = read(OLD / "manifest.json")["recordings"]
    groups = np.array([info[name]["group"] for name in FILES])[t["file_index"]]
    lead = np.flatnonzero(t["member"] == 0)
    protected = np.zeros(len(t["view"]), bool)
    protected[lead[anchors]] = True
    decisions = 0
    for h, (_, cal) in read(OLD.parent / "spec.json")["held_fit_cal"].items():
        idx = np.flatnonzero(groups[lead] == cal)
        assert np.array_equal(idx, old_data[h + "_index"])
        x, y = old_data[h + "_S"], old_data[h + "_C"]
        kind = r[h + "_cal"]

        def included(rate):
            q = prep[h][rate]
            return np.where(kind, x >= q["local"], y >= q["context"])

        s, b = included("R_10"), included("R_28")
        remain = b & ~s
        score = np.where(kind, rankdata(-x, method="max"), rankdata(-y, method="max"))
        total = rankdata(score[remain], method="average") + rankdata(power[idx[remain]], method="average")
        raw = np.where(kind, x, y)
        # An average rank includes a half unit per cue, unlike the 0-based mid-distribution.
        order = sorted(zip(total, score[remain], -raw[remain], idx[remain]))
        first = order[int(len(order) * 0.8)]
        ids = [o[-1] for o in order if o[:3] < first[:3]]
        chosen = np.r_[idx[s], ids].astype(int)
        assert len(chosen) == origin[h]["score_peak"]["cal_rows"]
        mask = np.zeros_like(protected)
        mask[lead[chosen]] = True
        capacity = int(
            28
            * sum(m["frames"] / 48000 - m["trim_seconds"] for m in info.values() if m.get("group") == cal)
            / 3600
        )
        free = capacity - len(chosen)
        for case in ("short", "long", "short256", "short512", "null", "shift", "null_long"):
            family = families[case]
            extra = np.flatnonzero((family >= 0) & (t["view"] > 0))
            for kind in ("S", "confidence"):
                values = t["conf"] if kind == "confidence" else None
                calvals = values if values is not None else scores["cal"]
                actual = values if values is not None else scores["held"]
                q = extra[(groups[extra] == cal) & ~mask[family[extra]]]
                best = np.full(len(family), -np.inf)
                np.maximum.at(best, family[q], calvals[q])
                cut = np.partition(best, -free - 1)[-free - 1]
                test = (groups == h) & (family >= 0)
                passed = extra[(groups[extra] == h) & (actual[extra] > cut)]
                selected = protected.copy()
                selected[family[passed]] = True
                assert np.array_equal(masks[case + "__" + kind + "_cut"][test], selected[family[test]])
                decisions += 1
    return decisions


def ratio(interval, box):
    return max(0.0, min(interval[1], box[1]) - max(interval[0], box[0])) / (
        max(interval[1], box[1]) - min(interval[0], box[0])
    )


def raven(path):
    filenames = {name.replace(".flac", ".Table.1.selections.txt"): i for i, name in enumerate(FILES)}
    all_refs = defaultdict(list)
    for i, file in enumerate(RECORD):
        all_refs[file].append(i)
    stats = {k: np.zeros(len(REF), bool) for k in ["time30", "joint", "time50", "strict"]}
    total = 0
    parent = set()
    with ZipFile(path) as z:
        assert len(z.namelist()) == len(set(z.namelist())) == 150 and set(filenames) <= set(z.namelist())
        for name in z.namelist():
            picks = list(csv.DictReader(io.StringIO(z.read(name).decode("utf-8")), delimiter="\t"))
            total += len(picks)
            for v in picks:
                assert v["Family"] not in parent
                parent.add(v["Family"])
            if name not in filenames:
                assert not picks
                continue
            possible = []
            for r in all_refs[filenames[name]]:
                for j, v in enumerate(picks):
                    a, b, c, d = [
                        float(v[k])
                        for k in ["Begin Time (s)", "End Time (s)", "Low Freq (Hz)", "High Freq (Hz)"]
                    ]
                    iou = ratio(TIME[r], (round(a * 48000), round(b * 48000)))
                    if iou >= 0.30:
                        possible.append((r, -j - 1, iou, ratio(FREQ[r], (c, d))))
            for metric, u in stats.items():
                time = 0.50 if metric in ("strict", "time50") else 0.30
                band = 0.10 if metric in ("strict", "joint") else 0
                graph = nx.Graph()
                graph.add_weighted_edges_from(
                    [(a, b, w) for a, b, w, v in possible if w >= time and v >= band]
                )
                for nodes in nx.connected_components(graph):
                    for i, j in nx.max_weight_matching(graph.subgraph(nodes), maxcardinality=True):
                        u[max(i, j)] = True
    return total, stats


def check_exports():
    verified = []
    summary = table(OUT / "concrete.tsv")
    for p in POOLS:
        for file in sorted((OUT / p).glob("*_raven.zip")):
            label = file.name.removesuffix("_raven.zip")
            (row,) = [r for r in summary if r["pool"] == p and r["case"] + "_" + r["queue"] == label]
            n, match = raven(file)
            assert int(row["parents"]) == n
            values = {k: [int(np.sum(u & (KIND == v))) for v in [0, 1]] for k, u in match.items()}
            for k, items in values.items():
                assert items == [int(row[k + "_" + kind]) for kind in ["chirp", "trill"]]
            verified.append(dict(pool=p, name=label, alerts=n, sha=digest(file), counts=values))
    assert len(verified) == 6
    return verified


if __name__ == "__main__":
    result = acquisition()
    result["verified_transfers"] = sum(verify_choices(p) for p in POOLS)
    result["recounted"] = check_exports()
    result["raven_tables"] = len(result["recounted"]) * 150
    print(result["per_file_scans"], result["verified_transfers"], result["raven_tables"])
    write(OUT / "audit.json", result)
