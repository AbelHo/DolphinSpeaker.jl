"""Independent fold, target, predictor and calibration checks, no fit or selection imports."""

from collections import defaultdict
import csv
import numpy as np
from numba import njit
from scipy.special import expit, logit

from corpus import (
    ART,
    SUM,
    POOLS,
    FILES,
    ROLES,
    GROUPS,
    OLD,
    OUT,
    FIRST,
    LENS,
    SR,
    HOURS,
    load,
    read,
    save,
    sha,
)


@njit(cache=True)
def predict(x, offset, base, leaf, feature, threshold, left, right, value):
    """Read compact arrays directly instead of calling sklearn."""
    y = np.empty(len(x))
    for i in range(len(x)):
        a = base[0]
        for root in offset[:-1]:
            k = root
            while not leaf[k]:
                k = root + (left[k] if x[i, feature[k]] <= threshold[k] else right[k])
            a += value[k]
        y[i] = a
    return y


def replay(x, dest, seeds):
    p = []
    for seed in seeds:
        model = load(dest / f"tree_{seed}.npz")
        p.append(expit(predict(x, **model)))
    return logit(np.mean(p, axis=0).clip(1e-8, 1 - 1e-8))


def support(t):
    """Invert the join. Query all measured centers by sample in each recording."""
    with (OLD / "references.tsv").open() as f:
        refs = list(csv.DictReader(f, delimiter="\t"))
    hop = np.choose(t["view"], [256, 64, 128, 256, 256])
    measured = defaultdict(list)
    for i, name in enumerate(FILES):
        q = [r for r in refs if r["recording"] == name]
        if not q:
            continue
        j = np.flatnonzero((t["file_index"] == i) & ~t["null"])
        line = np.repeat(j, np.diff(t["offset"])[j])
        ids = np.concatenate([np.arange(*t["offset"][k : k + 2]) for k in j])
        order = np.argsort(t["clock"][ids])
        y = t["freq"][ids[order]].astype(float)
        x = t["clock"][ids[order]].astype(np.int64)
        line = line[order]
        for r in q:
            a, b = int(r["start_sample"]), int(r["stop_sample"])
            u, v = np.searchsorted(x, [a, b])
            valid = (y[u:v] >= float(r["low"])) & (y[u:v] <= float(r["high"]))
            points = x[u:v][valid]
            which = line[u:v][valid]
            for k, n in zip(*np.unique(which, return_counts=True)):
                if n >= 3:
                    times = points[which == k]
                    w = n * hop[k] - max(0, a - times[0] + hop[k] // 2) - max(0, times[-1] + hop[k] // 2 - b)
                    if 5 * w >= b - a:
                        measured[int(r["ref"])].append((int(k), float(w / (b - a))))
    return measured


def rebuild_mass(d, measured):
    w = np.zeros(len(d["owner"]))
    for evidence in measured.values():
        best = {}
        for j, fraction in evidence:
            k = d["owner"][j]
            if k >= 0:
                best[k] = max(best.get(k, 0.0), fraction)
        if best:
            ix = np.array(list(best))
            q = np.square(list(best.values()))
            w[ix] += q / q.sum()
    return np.minimum(w[d["root"]], 1.0)


def verify(pool):
    lines = load(OUT / pool / "lines.npz")
    evidence = support(lines)
    root = ART / pool
    receipt = read(root / "fit" / "receipt.json")
    max_err = 0.0
    trials = trees = score_rows = fit_rows = 0
    for view in ("short512", "phase64", "long", "old"):
        d = load(root / "acoustic" / (view + ".npz"))
        credit = rebuild_mass(d, evidence)
        category = GROUPS[lines["file_index"][d["root"]]]
        for h, (fit, cal) in ROLES.items():
            assert len(set(fit + cal + h)) == len(fit + cal + h) == 4
            dest = root / "fit" / view / h
            mass = load(dest / "fit_mass.npz")
            train = np.flatnonzero(np.isin(category, list(fit)))
            test = np.setdiff1d(np.arange(len(category)), train)
            assert np.array_equal(train, mass["index"])
            np.testing.assert_allclose(credit[train], mass["weight"], atol=1e-13, rtol=0)
            fit_rows += len(train)
            for m in receipt["models"]:
                if m["case"] != view or m["held"] != h:
                    continue
                assert m["fit"] == fit and m["cal"] == cal
                arm = m["arm"]
                path = dest / arm
                assert sha(path / "score.npz") == m["score_digest"]
                z = load(path / "score.npz")
                assert np.array_equal(z.pop("index"), test)
                trees += len(receipt["seeds"]) * receipt["params"]["max_iter"]
                for mode, q in z.items():
                    cols = [d["lead"]]
                    if mode != "lead":
                        cols.append(d["family"])
                    if mode in ("full", "knockout", "displaced"):
                        cols.append(d["context"] if mode == "full" else d["shifted"])
                    x = np.column_stack(cols)[test]
                    assert np.isfinite(x).all() and x.shape[1] == m["features"]
                    y = replay(x, path, receipt["seeds"])
                    err = np.max(np.abs(y - q))
                    max_err = max(max_err, float(err))
                    assert err < 1e-10, (pool, view, h, mode, err)
                    trials += 1
                    score_rows += len(y)
    assert len(receipt["models"]) == 28 and trials == 44  # 16 full fits also scored with shifted context
    return dict(
        fits=len(receipt["models"]),
        trees=trees,
        score_vectors=trials,
        decisions=score_rows,
        max_abs_error=max_err,
        credit_comparisons=fit_rows,
    )


def selections(p):
    t = load(OUT / p / "lines.npz")
    root = ART / p / "ranked"
    z = load(root / "scores.npz")
    selected = load(root / "selected.npz")
    families = load(root / "owners.npz")
    group = GROUPS[t["file_index"]]
    leads = np.flatnonzero(t["member"] == 0)
    route = load(OLD / "routing" / p / "predictions.npz")
    cuts = read(OLD / "routing" / p / "cuts.json")["cuts"]
    top = load(OLD / "rank" / p / "calibration.npz")
    n = 0
    for name, decisions in read(root / "cuts.json").items():
        case, method = name.split("__")
        arm, protection = method.rsplit("_", 1)
        roots = np.flatnonzero(families[case] == np.arange(len(group)))
        test = z[case + "__" + arm + "__held"]
        cal = z[case + "__" + arm + "__cal"]
        assert np.array_equal(roots, np.flatnonzero(np.isfinite(test)))
        for h, (_, g) in ROLES.items():
            meta = decisions[h]
            hours = (LENS[GROUPS == g] - FIRST[GROUPS == g]).sum() / SR / 3600
            base = np.zeros(len(group), bool)
            if protection == "R10":
                base[leads[group[leads] == h]] = route["R_10"][group[leads] == h]
                spec = cuts[h]["R_10"]
                i = leads[top[h + "_index"]]
                assert (group[i] == g).all()
                base[i] = np.where(
                    route[h + "_cal"], top[h + "_S"] >= spec["local"], top[h + "_C"] >= spec["context"]
                )
            ref = (group == g) & ~base & np.isfinite(cal)
            candidate = (group == h) & ~base & np.isfinite(test)
            train = cal[ref]
            for q, r in meta.items():
                slots = int(hours * int(q)) - (base & (group == g)).sum()
                cut = np.partition(-train, slots)[slots] * -1 if slots < len(train) else -1e30
                assert cut == r["threshold"]
                decision = base | (candidate & (test > cut))
                assert np.array_equal(decision[group == h], selected[name + "__cut" + q][group == h])
                n += 1
                key = name + "__size" + q
                assert selected[key].sum() == int(HOURS * int(q))
    return n


if __name__ == "__main__":
    results = {}
    for p in POOLS:
        results[p] = verify(p)
        results[p]["transfer_checks"] = selections(p)
        print(p, results[p], flush=True)
    save(SUM / "model_checks.json", results)
