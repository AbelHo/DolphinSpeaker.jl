"""Independent readback. Imports no other project code and does not load precomputed matching edges."""

import bisect
import csv
from collections import Counter, defaultdict
from fractions import Fraction
import gzip
import hashlib
import json
from math import isclose
from pathlib import Path

import networkx as nx
import numpy as np

ROOT = Path(__file__).resolve().parent
OLD = ROOT.parent / "20261213_contour_identity/results"
OUT = ROOT / "results"
AUD = OLD / "audit_route"
POOLS = ("june_b2", "april_b")
EXPECTED = "fea0b02f40ee93a1dc54a51014a84f5deecb041dcecf6c92b97005df7c5eac50"


def read(path):
    return json.loads(path.read_text())


def tsv(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def arrays(path):
    with np.load(path, allow_pickle=False) as z:
        return {k: z[k] for k in z.files}


def audit_votes():
    src = ROOT / "inputs/owner-20261218.json"
    assert sha(src) == EXPECTED
    d = read(src)
    assert d["sheet_sha256"] == sha(AUD / "sheets.json")
    h = {int(i): r["code"] for i, r in d["ratings"].items()}
    assert sorted(h) == list(range(1009)) and Counter(h.values()) == dict(C=600, N=271, P=90, U=40, O=8)
    prior = []
    for f in ("reading.txt", "muse/reading.txt"):
        rows = []
        for s in (AUD / f).read_text().splitlines():
            idx, *values = s.split()
            assert int(idx) == len(rows)
            rows.extend("".join(values))
        assert len(rows) == len(h)
        prior.append(rows)
    keys = read(AUD / "private/key.json")
    sampled = {(v["name"], v["uid"]): v["number"] for v in keys if v["source"] == "sample"}
    panels = tsv(OUT / "panels.tsv")
    for i, r in enumerate(panels):
        assert r["owner"] == h[i] and r["codex"] == prior[0][i] and r["muse"] == prior[1][i]
        assert d["ratings"][str(i)]["note"].strip() == r["note"]
        in_sample = [v for v in keys if v["number"] == i]
        assert {v["source"] for v in in_sample} == {r["role"]}
        assert int(r["changed_split"]) == int(
            any(v["source"] == "sample" and v["side"] != "shared" for v in in_sample)
            and (r["codex"] == "C") != (r["muse"] == "C")
        )
    assert len(sampled) == 800 and len(panels) == 1009
    orig = read(OUT / "review.json")
    frame = tsv(AUD / "private/frame.tsv.gz")
    weights = {}
    checks = 0
    for name, report in orig["comparisons"].items():
        strata = defaultdict(list)
        for r in frame:
            if r["name"] == name:
                strata[r["stratum"]].append(r)
        for arm, omit in [("switch", "lost"), ("context", "new")]:
            size = 0
            totals = Counter()
            for s, rows in strata.items():
                if rows[0]["side"] == omit:
                    continue
                samples = [r for r in rows if (name, r["uid"]) in sampled]
                weight = Fraction(len(rows), len(samples))
                size += len(rows)
                for r in samples:
                    vote = h[sampled[name, r["uid"]]]
                    totals[vote] += weight
                    if arm == "switch":
                        weights[name, r["uid"]] = (weight, vote)
            assert size == report[arm]["population"]
            for k in "CPNUOH":
                assert isclose(float(totals[k] / size), report[arm]["estimates"][k]["rate"], abs_tol=1e-12)
                checks += 1
    return weights, checks


def pair_ratio(p, q):
    overlap = min(p[1], q[1]) - max(p[0], q[0])
    return max(0.0, overlap) / (max(p[1], q[1]) - min(p[0], q[0]))


REF = tsv(OLD / "references.tsv")
TRILL = np.array([v["type"] == "trill" for v in REF])
TRUTH = np.array(
    [
        [int(v["start_sample"]) / 48000, int(v["stop_sample"]) / 48000, float(v["low"]), float(v["high"])]
        for v in REF
    ]
)


def geometry(pool, z):
    """Rebuild reference edges from full-resolution clocks and raw lead tracks."""
    with np.load(OLD / "tracks" / f"{pool}.npz") as d:
        frame, freq, offset = d["frame"], d["freq"], d["offset"]
        line = np.flatnonzero(d["member"] == 0)[d["eligible"]]
        assert np.array_equal(d["pid"][d["eligible"]], z["uid"])
    files = defaultdict(list)
    for j, v in enumerate(z["rec"]):
        files[v].append(j)
    edges = []
    for i, row in enumerate(REF):
        q = TRUTH[i]
        grid = np.linspace(q[0], q[1], 40)
        for j in files[row["recording"]]:
            b = z["boxes"][j]
            v = pair_ratio(b, q)
            if v <= 0:
                continue
            k = line[j]
            a, h = offset[k : k + 2]
            ts = frame[a:h]
            clock = np.arange(ts[0], ts[-1] + 1)
            f = np.interp(clock, ts, freq[a:h])
            if len(f) >= 5:
                pad = np.pad(f, (2, 2), mode="edge")
                f = (pad[:-4] + 2 * pad[1:-3] + 3 * pad[2:-2] + 2 * pad[3:-1] + pad[4:]) / 9.0
            trace = np.interp(grid, clock * 256 / 48000, f, left=-1.0, right=-1.0)
            through = np.count_nonzero((trace > q[2] - 150) & (trace < q[3] + 150)) >= 20
            edges.append(
                (i, j, v, pair_ratio(b[2:], q[2:]), bool(through), bool(TRILL[i] == (z["type_p"][j] > 0.5)))
            )
    return edges


def matching(edge):
    # Solve connected pieces using a general-graph blossom solver. Singletons are exact.
    u = Counter(i for i, j, v in edge)
    v = Counter(j for i, j, score in edge)
    graph = nx.Graph()
    hit = np.zeros(len(REF), bool)
    for i, j, w in edge:
        if u[i] == v[j] == 1:
            hit[i] = True
        else:
            graph.add_edge(i, -j - 1, weight=w)
    for cc in nx.connected_components(graph):
        for a, b in nx.max_weight_matching(graph.subgraph(cc), maxcardinality=True):
            hit[max(a, b)] = True
    return hit


def recount(edges, mask):
    available = [e for e in edges if mask[e[1]]]
    time30 = [(i, j, s) for i, j, s, _, _, _ in available if s >= 0.30]
    hit = matching(time30)
    through = np.zeros(len(REF), bool)
    for i, j, s, b, k, c in available:
        through[i] |= k
    return dict(
        matched=hit,
        found=hit | through,
        joint=matching([(i, j, s) for i, j, s, b, _, _ in available if s >= 0.30 and b >= 0.10]),
        typed=matching([(i, j, s) for i, j, s, b, _, c in available if s >= 0.30 and c]),
        time50=matching([(i, j, s) for i, j, s in time30 if s >= 0.5]),
    )


def peak_test(p, z, r):
    """Rebuild the operational score-plus-peak queue using Python scalar comparisons."""
    split = read(OLD.parent / "spec.json")["held_fit_cal"]
    inv = read(OLD / "manifest.json")["recordings"]
    cal = arrays(OLD / "rank" / p / "calibration.npz")
    cuts = read(OLD / "routing" / p / "cuts.json")["cuts"]
    with np.load(OLD / "tracks" / f"{p}.npz") as d:
        strength = d["x"][d["eligible"], 11]
    expected = np.zeros(len(strength), bool)
    for held, (_, cg) in split.items():
        sc = cal[held + "_S"]
        cc = cal[held + "_C"]
        loc, ctx = sorted(sc), sorted(cc)
        train_idx = cal[held + "_index"]
        assert all(inv[z["rec"][j]]["group"] == cg for j in train_idx)

        def row(j, is_trill, s, context):
            x = s if is_trill else context
            ref = loc if is_trill else ctx
            key = "local" if is_trill else "context"
            level = 10 if x >= cuts[held]["R_10"][key] else 28 if x >= cuts[held]["R_28"][key] else 0
            return level, len(ref) - bisect.bisect_left(ref, x), float(-strength[j]), -float(x)

        records = [row(j, kind, s, c) for j, kind, s, c in zip(train_idx, r[held + "_cal"], sc, cc)]
        tail = [q for q in records if q[0] == 28]

        def value(v):
            mid = sum((q[k] < v[k]) + (q[k] <= v[k]) for q in tail for k in (1, 2))
            return mid, v[1], v[3]

        # The same empirical mid-distribution via ordinary sorted lists for speed.
        lists = [sorted(q[k] for q in tail) for k in (1, 2)]

        def fast(v):
            return (
                sum(
                    bisect.bisect_left(ref, x) + bisect.bisect_right(ref, x)
                    for ref, x in zip(lists, v[1:3])
                ),
                v[1],
                v[3],
            )

        assert all(value(v) == fast(v) for v in tail[:5])
        threshold = sorted(fast(v) for v in tail)[len(tail) * 4 // 5]
        for j, file in enumerate(z["rec"]):
            if inv[file]["group"] != held:
                continue
            rec = row(j, z["type_p"][j] > 0.5, z["score_S"][j], z["score_C"][j])
            expected[j] = rec[0] == 10 or (rec[0] == 28 and fast(rec) < threshold)
    return expected


def main():
    weights, checks = audit_votes()
    report = dict(
        owner=EXPECTED,
        queue_proportions=checks,
        direct_panels=1009,
        geometry={},
        masks=0,
        hit_vectors=0,
        acceptance_estimates=0,
        threshold_decisions=0,
    )
    union_edges = []
    contributions = []
    for p in POOLS:
        z = arrays(OLD / "rank" / p / "predictions.npz")
        r = arrays(OLD / "routing" / p / "predictions.npz")
        edges = geometry(p, z)
        offset = sum(len(x) for x in contributions)
        union_edges.extend((i, j + offset, s, b, v, c) for i, j, s, b, v, c in edges)
        report["geometry"][p] = len(edges)
        head = set(r["R_order"][:1233])
        pts = []
        for j, uid in enumerate(z["uid"]):
            k = (p + ("_short" if j in head else "_broad"), str(uid))
            w, h = weights.get(k, (0, None))
            pts.append(float(w) * (1 if h == "C" else -1))
        contributions.append(np.array(pts))
        for base, outcomes, labels, field in [
            ("queues", "hits", "subsets", "retained"),
            ("transfer", "transfer_hits", "transfer", "review"),
        ]:
            masks = arrays(OUT / p / (base + ".npz"))
            if base == "transfer":
                assert np.array_equal(peak_test(p, z, r), masks["score_peak"])
                report["threshold_decisions"] += len(z["rec"])
            expected = read(OUT / p / (labels + ".json"))
            stored = arrays(OUT / p / (outcomes + ".npz"))
            for name, m in masks.items():
                assert (m <= r["R_28"]).all()
                acceptance = (1 + contributions[-1][m].sum() / m.sum()) / 2
                assert isclose(acceptance, expected[name][field]["estimate"]["rate"], abs_tol=1e-12)
                report["acceptance_estimates"] += 1
                report["masks"] += 1
                for metric, v in recount(edges, m).items():
                    assert np.array_equal(v, stored[name + "__" + metric]), (p, name, metric)
                    report["hit_vectors"] += 1
    scores = read(OUT / "fusion.json")
    detailed = arrays(OUT / "fusion_hits.npz")
    for name, m in arrays(OUT / "fusion.npz").items():
        v = (1 + np.concatenate(contributions)[m].sum() / m.sum()) / 2
        assert isclose(v, scores[name]["vote"]["rate"])
        report["masks"] += 1
        report["acceptance_estimates"] += 1
        for metric, found in recount(union_edges, m).items():
            assert np.array_equal(found, detailed[name + "__" + metric]), (name, metric)
            report["hit_vectors"] += 1
    report["intervention_rows"] = len(tsv(OUT / "interventions.tsv"))
    assert report["intervention_rows"] == 20800
    print(report)
    (OUT / "verification.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
