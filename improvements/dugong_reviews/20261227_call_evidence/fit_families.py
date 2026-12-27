"""Fit one density ratio per family. The sole positive input is the current fit-date Raven subset."""

from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import argparse
import csv
import numpy as np
from scipy.special import logit
from sklearn.ensemble import HistGradientBoostingClassifier
from threadpoolctl import threadpool_limits

from corpus import ART, OLD, POOLS, ROLES, Tracks, GROUPS, FILES, load, save, arrays, sha
from acoustics import TARGETS

SEEDS = (101, 211, 307)
PARAMS = dict(
    max_iter=180,
    max_leaf_nodes=7,
    min_samples_leaf=24,
    l2_regularization=4,
    learning_rate=0.06,
    max_features=0.65,
    early_stopping=False,
)
ARMS = ("lead", "family", "full", "displaced")


def marks(fit, path=None):
    """Only fields from the designated fit groups are passed to credit calculation."""
    with (path or (OLD / "references.tsv")).open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["group"] not in fit:
                continue
            file = FILES.index(row["recording"])
            assert GROUPS[file] == row["group"]
            yield (
                file,
                int(row["start_sample"]),
                int(row["stop_sample"]),
                float(row["low"]),
                float(row["high"]),
            )


def measured(t, d, rows):
    """At most one unit across families per mark. No grown boxes, interpolation, cuts or interval IoU."""
    root = d["owner"]
    y = np.zeros(len(t))
    n = supported = total_links = 0
    for f, a, b, low, high in rows:
        n += 1
        potential = t.rows[f]
        use = potential[(root[potential] >= 0) & (t.start[potential] < b) & (t.end[potential] > a)]
        w = defaultdict(float)
        for j in use:
            sl = t.slice(j)
            x = t.clock[sl]
            freq = t.freq[sl]
            m = (a <= x) & (x < b) & (freq >= low) & (freq <= high)
            if m.sum() < 3:
                continue
            h = t.hop[j] // 2
            u = x[m]
            fraction = float((np.minimum(b, u + h) - np.maximum(a, u - h)).sum() / (b - a))
            if fraction >= 0.2:
                w[root[j]] = max(w[root[j]], fraction**2)
        if len(w):
            total_links += len(w)
            supported += 1
            mass = sum(w.values())
            for r, value in w.items():
                y[r] += value / mass
    assert np.isclose(y.sum(), supported)
    y = np.minimum(y[d["root"]], 1)
    return y, dict(marks=n, supported=supported, links=total_links, families=int((y > 0).sum()))


def positive_mass(file, credit):
    mass = np.bincount(file, weights=credit)
    w = credit / np.sqrt(mass[file].clip(min=1e-12))
    return w * (4 * credit.sum() / w.sum())


def matrix(d, arm):
    keys = {
        "lead": ["lead"],
        "family": ["lead", "family"],
        "full": ["lead", "family", "context"],
        "displaced": ["lead", "family", "shifted"],
    }[arm]
    return np.concatenate([d[k] for k in keys], axis=1)


def pack(model):
    trees = [tree[0].nodes for tree in model._predictors]
    nodes = np.concatenate(trees)
    assert not np.any(nodes["is_categorical"])
    return dict(
        offset=np.cumsum([0] + [len(x) for x in trees], dtype=np.int32),
        base=np.asarray(model._baseline_prediction).ravel(),
        leaf=nodes["is_leaf"].astype(bool),
        feature=nodes["feature_idx"].astype(np.int16),
        threshold=nodes["num_threshold"],
        left=nodes["left"].astype(np.int16),
        right=nodes["right"].astype(np.int16),
        value=nodes["value"],
    )


def fit_model(x, credit, files, seed):
    """Use the whole observed population in class zero, including every marked example."""
    assert len(credit) == len(x) == len(files)
    pos = credit > 0
    assert pos.sum() > 0
    w = positive_mass(files, credit)
    data = np.concatenate([x, x[pos]])
    side = np.r_[np.zeros(len(x), int), np.ones(pos.sum(), int)]
    weight = np.r_[np.ones(len(x)), w[pos]]
    model = HistGradientBoostingClassifier(random_state=seed, **PARAMS)
    return model.fit(data, side, sample_weight=weight)


def arm_fit(root, group, files, d, credit, case, arm, held, fit, cal):
    dest = root / case / held / arm
    a = np.isin(group, list(fit))
    b = (group == cal) | (group == held)
    assert not (a & b).any() and (a | b).all()
    assert not credit[b].any()
    x = matrix(d, arm)
    z = {"index": np.flatnonzero(b)}
    output = {}
    for seed in SEEDS:
        model = fit_model(x[a], credit[a], files[a], seed)
        packed = pack(model)
        arrays(dest / f"tree_{seed}.npz", **packed)
        for k in ("full", "knockout") if arm == "full" else (arm,):
            v = matrix(d, "displaced")[b] if k == "knockout" else x[b]
            output.setdefault(k, []).append(model.predict_proba(v)[:, 1])
    for k, preds in output.items():
        z[k] = logit(np.mean(preds, axis=0).clip(1e-8, 1 - 1e-8))
    arrays(dest / "score.npz", **z)
    return {
        "case": case,
        "arm": arm,
        "held": held,
        "fit": fit,
        "cal": cal,
        "features": x.shape[1],
        "train": int(a.sum()),
        "cal_rows": int((group == cal).sum()),
        "test": int((group == held).sum()),
        "positive": int((credit > 0).sum()),
        "mass": float(credit.sum()),
        "score_digest": sha(dest / "score.npz"),
    }


def run(pool, jobs):
    t = Tracks(pool)
    dest = ART / pool / "fit"
    receipt = []
    with threadpool_limits(limits=1), ThreadPoolExecutor(max_workers=jobs) as workers:
        for case in TARGETS:
            d = load(ART / pool / "acoustic" / (case + ".npz"))
            roots = d["root"]
            group = t.group[roots]
            tasks = []
            arms = ARMS if case == "short512" else ("full",)
            for h, (fit, cal) in ROLES.items():
                credit, census = measured(t, d, marks(fit))
                index = np.flatnonzero(np.isin(group, list(fit)))
                arrays(dest / case / h / "fit_mass.npz", index=index, weight=credit[index])
                save(dest / case / h / "support.json", census)
                for arm in arms:
                    tasks.append(
                        workers.submit(arm_fit, dest, group, t.file[roots], d, credit, case, arm, h, fit, cal)
                    )
            receipt.extend(w.result() for w in tasks)
            save(dest / "receipt.json", dict(params=PARAMS, seeds=SEEDS, models=receipt))
            print(pool, case, "completed", len(tasks), "fits with", len(SEEDS), "bags", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--jobs", type=int, default=3)
    args = parser.parse_args()
    for p in POOLS:
        run(p, args.jobs)
