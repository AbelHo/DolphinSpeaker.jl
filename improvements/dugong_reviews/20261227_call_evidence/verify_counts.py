"""Second checks of the stored forecasts, paired trigger decisions, matches, costs and ceilings.

No score generation, signal processing, Hungarian evaluator, or family subset solver imported.
"""

from collections import defaultdict
import csv
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import min_weight_full_bipartite_matching
from corpus import ART, SUM, POOLS, OLD, OUT, FILES, GROUPS, FIRST, LENS, SR, load, read, save
from certify import independent_bounds

with (OLD / "references.tsv").open() as src:
    refs = list(csv.DictReader(src, delimiter="\t"))
KIND = np.array([r["type"] == "trill" for r in refs])
AA = np.array([int(r["start_sample"]) for r in refs], np.int64)
BB = np.array([int(r["stop_sample"]) for r in refs], np.int64)
FF = np.array([FILES.index(r["recording"]) for r in refs])


def table(name, p):
    with (SUM / (name + ".tsv")).open() as src:
        return [r for r in csv.DictReader(src, delimiter="\t") if r["pool"] == p]


def metadata(p):
    z = load(OUT / p / "lines.npz")
    offsets = z.pop("offset")
    z["u"] = offsets[:-1]
    z["v"] = offsets[1:]
    return z


def composite(p, q):
    a, b = metadata(p), metadata(q)
    for k in ("u", "v"):
        b[k] = b[k] + len(a["clock"])
    z = {k: np.concatenate([a[k], b[k]]) for k in ("u", "v", "file_index", "clock", "freq", "view", "null")}
    z["step"] = np.choose(z["view"], [256, 64, 128, 256, 256])
    z["split"] = len(a["u"])
    return z


def cost(start, stop, file):
    intervals = defaultdict(list)
    for a, b, i in zip(start, stop, file):
        intervals[i].append((max(a - SR, FIRST[i]), min(b + SR, LENS[i])))
    n = 0
    for spans in intervals.values():
        last = -1
        for a, b in sorted(spans):
            n += max(0, b - max(last, a))
            last = max(last, b)
    return n / SR


def checker(v, z):
    ids, start, stop = v[:, :3].astype(np.int64).T
    file = z["file_index"][ids]
    assert np.all((start >= FIRST[file]) & (stop <= LENS[file]) & (stop > start))
    assert not z["null"][ids].any()
    assert np.all((v[:, 3] >= 0) & (v[:, 3] < v[:, 4]) & (v[:, 4] <= SR / 2))
    edges = []
    for u, r in enumerate(refs):
        a, b = AA[u], BB[u]
        low, high = float(r["low"]), float(r["high"])
        for j in np.flatnonzero((file == FF[u]) & (start < b) & (stop > a)):
            overlap = min(b, stop[j]) - max(a, start[j])
            union = b - a + stop[j] - start[j] - overlap
            if overlap * 10 < 3 * union:
                continue
            width = min(high, v[j, 4]) - max(low, v[j, 3])
            bo = 10 * width >= high - low + v[j, 4] - v[j, 3] - width
            k = ids[j]
            x = z["clock"][z["u"][k] : z["v"][k]].astype(np.int64)
            f = z["freq"][z["u"][k] : z["v"][k]].astype(float)
            step = z["step"][k]
            window = (x - x[0]) // step
            inside = (window >= v[j, 5]) & (window < v[j, 6])
            xx = x[inside & (x >= a) & (x < b) & (f >= low) & (f <= high)]
            actual = len(xx) * step
            if len(xx):
                actual -= max(0, a - xx[0] + step // 2) + max(0, xx[-1] + step // 2 - b)
            edges.append((u, j, overlap / union, bo, 2 * overlap >= union, len(xx) >= 3, actual * 2 >= b - a))
    r, c, frac, band, strict, three, half = np.array(edges).T
    r, c = r.astype(int), c.astype(int)
    return (
        start,
        stop,
        file,
        r,
        c,
        frac,
        dict(
            time30=(frac > 0),
            time50=strict > 0,
            joint=band > 0,
            strict=band * strict > 0,
            three=band * three > 0,
            half=band * half > 0,
        ),
    )


def prove_matching(r, c, w, valid, assignment, n):
    """Private dummy column per mark. Unmatched costs more than every change of IoU combined."""
    N = len(refs)
    x, y, val = r[valid], c[valid], w[valid]
    left = np.arange(N)
    cost = coo_matrix(
        (np.r_[2 - val, np.full(N, 3 * N)], (np.r_[x, left], np.r_[y, n + left])), shape=(N, n + N)
    ).tocsr()
    i, j = min_weight_full_bipartite_matching(cost)
    assert np.array_equal(i, left)
    actual = assignment >= 0
    assert len(np.unique(assignment[actual])) == actual.sum() == (j < n).sum()
    price = cost[left[actual], assignment[actual]].A1
    assert (price > 0).all() and (price <= 2).all()
    opt = cost[i[j < n], j[j < n]].A1
    assert abs(opt.sum() - price.sum()) < 1.0e-8


def verify_actual(p, q, z):
    dest = ART / p / "comparisons"
    lines = load(dest / "intervals.npz")
    accepted = load(dest / "hits.npz")
    parent = load(ART / p / "paired" / "owners.npz", ["aligned"])["aligned"]
    n = reports = ex = 0
    for row in table("actual", p):
        method = row["policy"]
        v = lines[method]
        assert len(v) == int(row["intervals"])
        start, stop, file, r, c, overlap, policy = checker(v, z)
        assert abs(cost(start, stop, file) - float(row["merged_s"])) < 0.00051
        assert abs(np.sum(stop - start) / SR - float(row["center_s"])) < 0.00051
        ids = v[:, 0].astype(int)
        owner = ids if method.startswith(("old_", "switch")) else parent[ids]
        assert len(np.unique(owner)) == int(row["parents"]) and np.all(owner >= 0)
        order = np.lexsort((start, owner))
        assert np.all((stop[order[:-1]] <= start[order[1:]]) | (np.diff(owner[order]) != 0))
        for k, valid in policy.items():
            assign = accepted[method + "__" + k]
            actual = assign >= 0
            assert (actual & ~KIND).sum() == int(row[k + "_c"]) and (actual & KIND).sum() == int(
                row[k + "_t"]
            )
            prove_matching(r, c, overlap, valid, assign, len(v))
            n += 1
        reports += len(v)
        path = ART / p / "exports" / (method + ".tsv")
        if path.is_file():
            with path.open() as f:
                rows = list(csv.DictReader(f, delimiter="\t"))
            assert len(rows) == len(v)
            for k, a in zip(np.lexsort((ids, start, file)), rows):
                assert (
                    FILES[file[k]] == a["recording"]
                    and int(a["first_sample"]) == start[k]
                    and int(a["stop_sample"]) == stop[k]
                )
                assert (
                    abs(float(a["start_s"]) * SR - start[k]) < 0.0001
                    and abs(float(a["end_s"]) * SR - stop[k]) < 0.0001
                )
                assert np.array_equal(v[k, 3:5], [float(a["low_hz"]), float(a["high_hz"])])
            ex += len(rows)
    return dict(match_problems=n, reports=reports, local_export_rows=ex)


def verify_calibration(p, q, z):
    d = ART / p / "paired"
    pairs = load(d / "pairs.npz")
    owner = load(d / "owners.npz")["aligned"]
    trigger = load(d / "selected.npz")
    person = load(d / "representatives.npz")
    alternate = pairs["aligned_pair"]
    roots = owner == np.arange(len(owner))
    index = np.flatnonzero(alternate >= 0)
    assert np.array_equal(alternate[alternate[index]], index)
    assert (z["file_index"][index] == z["file_index"][alternate[index]]).all()
    group = GROUPS[z["file_index"]]
    base = load(OLD / "routing" / p / "predictions.npz")
    hi = np.flatnonzero(metadata(p)["member"] == 0)
    decisions = np.zeros_like(roots)
    decisions[hi] = base["R_10"]
    refcuts = read(OLD / "routing" / p / "cuts.json")["cuts"]
    oldcal = load(OLD / "rank" / p / "calibration.npz")
    tested = 0
    for held, cal in zip("ABCD", "BCDA"):
        exposure = (LENS[GROUPS == cal] - FIRST[GROUPS == cal]).sum() / SR / 3600
        weight = np.zeros(len(owner))
        for name, offset in [(p, 0), (q, z["split"])]:
            s = load(ART / name / "fit" / "short512" / held / "full" / "score.npz")
            j = load(ART / name / "acoustic" / "short512.npz", ["root"])["root"][s["index"]] + offset
            assert (np.isin(group[j], [held, cal])).all()
            dist = -np.sort(s["full"][group[j] == cal])[::-1]
            count = np.searchsorted(dist, -s["full"], side="right")
            weight[j] = 1.0 / (10 + count / exposure)
        anchor = decisions.copy()
        cut = refcuts[held]["R_10"]
        anchor[hi[oldcal[held + "_index"]]] = np.where(
            base[held + "_cal"], oldcal[held + "_S"] >= cut["local"], oldcal[held + "_C"] >= cut["context"]
        )
        assert anchor[group == cal].sum() == cut["cal_count"]
        other = np.zeros(len(owner))
        other[index] = weight[alternate[index]]
        for formula, g in (("sum", weight + other), ("either", np.maximum(weight, other))):
            allowed = (group == cal) & roots & ~anchor
            for k in (20, 24, 28):
                slots = int(k * exposure) - int(anchor[group == cal].sum())
                threshold = -np.partition(-g[allowed], slots)[slots]
                pick = (anchor | (roots & (g > threshold))) & (group == held)
                key = f"aligned__{formula}__cut{k}"
                assert np.array_equal(pick, trigger[key] & (group == held))
                switch = pick & ~anchor & (other > weight)
                final = pick.copy()
                final[switch] = False
                final[alternate[switch]] = True
                assert np.array_equal(final, person[key] & (group == held))
                tested += 1
    return tested


def verify_frontiers(p):
    n = 0
    for stage in ("neighbors", "ranked", "paired", "bands"):
        base = ART / p / stage
        if stage == "bands":
            own = load(ART / p / "paired" / "owners.npz")["aligned"]
            bought = load(ART / p / "paired" / "selected.npz")
            rep = load(ART / p / "paired" / "representatives.npz")
            other = POOLS[1 - POOLS.index(p)]
            data = np.vstack([load(ART / v / "bands" / "options.npz")["regions"] for v in (p, other)])
            for row in table("band_limits", p):
                if row["budget"] != "cut28":
                    continue
                key = "aligned__sum__cut28"
                edge = load(base / ("edges_pad.npz" if int(row["padded"]) else "edges.npz"))
                mode = row["options"]
                lines = edge["line"]
                active = (own[lines] >= 0) & bought[key][own[lines]]
                if mode.startswith("lead"):
                    active &= rep[key][lines]
                if not mode.endswith("_all"):
                    active &= data[edge["piece"], 7] == 0
                for m, threshold in (("joint", 0.3), ("strict", 0.5)):
                    x = active & (edge["time_iou"] >= threshold)
                    v, _ = independent_bounds(edge["ref"][x], own[lines[x]], edge["start"][x], edge["end"][x])
                    assert int(row[m + "_total"]) == v[2] and int(row[m + "_t_given751"]) == v[3]
                    n += 1
            continue
        family = load(base / "owners.npz")
        selected = load(base / "selected.npz")
        if stage == "paired":
            edge = load(base / "edges_aligned.npz")
        else:
            edge = load(OUT / p / "edges_real.npz")
        for r in table(stage, p):
            if r["view"] not in ("short512", "aligned") or r["budget"] not in (
                "size28",
                "cut28",
                "size",
                "cut",
            ):
                continue
            if r["method"] not in (
                "sum",
                "either",
                "full_R10",
                "company",
                "density",
                "sound",
                "shift",
                "permute",
            ):
                continue
            key = "__".join(r[k] for k in ("view", "method", "budget"))
            own = family[r["view"]]
            active = (own >= 0) & selected[key][own]
            root = own[edge["line"]]
            booked = active[edge["line"]]
            for m, mask in (("joint", booked), ("strict", booked & (edge["time_iou"] >= 0.5))):
                v, _ = independent_bounds(
                    edge["ref"][mask], root[mask], edge["start"][mask], edge["end"][mask]
                )
                assert v[2] == int(r["max_" + m + "_total"])
                if m == "joint":
                    assert v[4] == int(r["max_at793"]) and int(r["max_gate"]) == int(v[4] >= 228)
                n += 1
    return n


def main():
    verification = {}
    for p, q in (POOLS, POOLS[::-1]):
        data = composite(p, q)
        checks = verify_actual(p, q, data)
        checks["fusion_rotation_checks"] = verify_calibration(p, q, data)
        checks["independent_interval_problems"] = verify_frontiers(p)
        verification[p] = checks
        print(p, checks, flush=True)
    save(SUM / "verification.json", verification)


if __name__ == "__main__":
    main()
