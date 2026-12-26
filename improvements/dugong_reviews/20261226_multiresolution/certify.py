"""Independent ceiling checks. No imports from the detector or optimizer.

Build the graph from sample intervals. Optimize assignments with binary collision
constraints, independently of the family reference-subset program.
"""

from collections import defaultdict
from pathlib import Path
import csv
import hashlib
import json
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
OLD = HERE.parent / "20261213_contour_identity/results"
POOLS = ("june_b2", "april_b")


def read(path):
    return json.loads(path.read_text())


def table(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path):
    with np.load(path, allow_pickle=False) as z:
        return {k: z[k] for k in z.files}


def write(path, record):
    path.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")


INVENTORY = read(OLD / "manifest.json")["recordings"]
FILES = read(OUT / "scan_index.json")["files"]
REF = table(OLD / "references.tsv")
KIND = np.array([q["type"] == "trill" for q in REF], int)
TIME = np.array([[int(q["start_sample"]), int(q["stop_sample"])] for q in REF])
FREQ = np.array([[float(q["low"]), float(q["high"])] for q in REF])
RECORD = np.array([FILES.index(q["recording"]) for q in REF])
START = np.array([INVENTORY[f]["trim_seconds"] * 48000 for f in FILES], np.int64)
END = np.array([INVENTORY[f]["frames"] for f in FILES], np.int64)


def times(t):
    hop = 256 // np.array([1, 4, 2, 1, 1])[t["view"]]
    f = t["file_index"]
    x = t["clock"][t["offset"][:-1]].astype(np.int64) - hop // 2
    y = t["clock"][t["offset"][1:] - 1].astype(np.int64) + hop // 2
    return hop, np.maximum(x, START[f]), np.minimum(y, END[f])


def check_edges(folder, t, z, label):
    stored = load(folder / f"edges_{label}.npz")
    hop, a, b = times(t)
    file = t["file_index"]
    delta = np.zeros(len(a), np.int64)
    allowed = t["view"] == 0
    if label == "real":
        allowed[:] = True
    else:
        move = ((t["view"] > 0) & (t["view"] <= 2) & ~t["null"]) if label == "shift" else t["member"] > 0
        allowed |= move
        width = END[file] - START[file]
        room = width - (b - a) + 1
        delta[move] = ((a - START[file] + np.rint(width * 0.37).astype(np.int64)) % room + START[file] - a)[
            move
        ]
    row = z["row"]
    ref = np.repeat(np.arange(len(a)), np.bincount(row, minlength=len(a)))
    assert np.array_equal(row, ref)
    x = np.maximum(a[row], t["clock"][z["first"]] - hop[row] // 2) + delta[row]
    y = np.minimum(b[row], t["clock"][z["last"] - 1] + hop[row] // 2) + delta[row]
    assert (x == z["start"] + delta[row]).all() and (y == z["end"] + delta[row]).all() and np.all(y > x)
    order = np.argsort(file[row], kind="stable")
    cut = np.searchsorted(file[row[order]], np.arange(len(FILES) + 1))
    keys = []
    obs = []
    fractions = []
    for i, (left, right) in enumerate(TIME):
        f = RECORD[i]
        idx = order[cut[f] : cut[f + 1]]
        k = idx[(x[idx] < right) & (y[idx] > left) & allowed[row[idx]]]
        overlap = np.minimum(right, y[k]) - np.maximum(left, x[k])
        ratio = overlap / ((right - left) + (y[k] - x[k]) - overlap)
        loc = np.flatnonzero(ratio >= 0.30)
        which = k[loc]
        low, high = FREQ[i]
        width = np.minimum(high, z["high"][which]) - np.maximum(low, z["low"][which])
        band = width / ((high - low) + (z["high"][which] - z["low"][which]) - width)
        for m in np.flatnonzero(band >= 0.1):
            j = which[m]
            lidx = row[j]
            keys.append((i, j))
            clock = t["clock"][z["first"][j] : z["last"][j]] + delta[lidx]
            freq = t["freq"][z["first"][j] : z["last"][j]]
            good = (clock >= left) & (clock < right) & (freq >= low) & (freq <= high)
            obs.append(good.sum())
            use = clock[good]
            dt = hop[lidx] // 2
            fractions.append(
                np.clip(np.minimum(use + dt, right) - np.maximum(use - dt, left), 0, None).sum()
                / (right - left)
            )
    seq = np.lexsort((stored["piece"], stored["ref"]))
    np.testing.assert_array_equal(np.array(keys), np.c_[stored["ref"][seq], stored["piece"][seq]])
    np.testing.assert_array_equal(stored["observed"][seq], obs)
    np.testing.assert_allclose(stored["fraction"][seq], fractions, atol=1.0e-12)
    np.testing.assert_array_equal(stored["start"], x[stored["piece"]])
    np.testing.assert_array_equal(stored["end"], y[stored["piece"]])
    np.testing.assert_array_equal(stored["line"], row[stored["piece"]])
    return stored


def independent_bounds(refs, roots, left, right):
    # Claim references with an exclusive family first. Their assignments have no
    # opportunity cost. Solve only residual connected conflicts by a different formulation.
    unique = np.unique(refs)
    active = np.ones(len(refs), bool)
    while True:
        all_owners = roots[active]
        labels = refs[active]
        if len(labels) == 0:
            break
        _, j = np.unique(all_owners, return_inverse=True)
        lo = np.full(j.max() + 1, len(REF), int)
        hi = np.full(len(lo), -1, int)
        np.minimum.at(lo, j, labels)
        np.maximum.at(hi, j, labels)
        fixed = lo[lo == hi]
        if not len(fixed):
            break
        active &= ~np.isin(refs, fixed)
    variable = np.unique(refs[active])
    base = np.setdiff1d(unique, variable)
    tr = int(KIND[base].sum())
    ch = len(base) - tr
    if not len(variable):
        return (ch, tr, ch + tr, tr if ch >= 751 else -1, tr if ch >= 793 else -1), 0
    items = sorted(set(zip(roots[active], left[active], right[active], refs[active])))
    n = len(items)
    rows = defaultdict(list)
    for index, (j, a, b, i) in enumerate(items):
        rows["r", i].append(index)
        rows["p", j].append(index)
    constraints = []
    for (kind, key), ix in rows.items():
        if kind == "r":
            constraints.append(ix)
        else:
            for t in {items[k][1] for k in ix}:
                group = [k for k in ix if items[k][1] <= t < items[k][2]]
                if len(group) > 1:
                    constraints.append(group)
    rr = np.repeat(np.arange(len(constraints)), [len(u) for u in constraints])
    cc = np.concatenate(constraints)
    A = csc_matrix((np.ones(len(cc)), (rr, cc)), shape=(len(constraints), n))
    trill = np.array([KIND[e[-1]] for e in items], int)
    chirp = 1 - trill

    def solve(goal, floor=0):
        cons = [LinearConstraint(A, 0, 1)]
        if floor > ch:
            cons.append(LinearConstraint(chirp[None, :], floor - ch, np.inf))
        fit = milp(
            -goal.astype(float),
            integrality=np.ones(n),
            bounds=Bounds(0, 1),
            constraints=cons,
            options={"mip_rel_gap": 0.0},
        )
        assert fit.success and fit.mip_gap == 0
        return int(round(-fit.fun))

    c = ch + solve(chirp)
    z = tr + solve(trill)
    return (
        c,
        z,
        ch + tr + solve(np.ones(n)),
        *[tr + solve(trill, k) if c >= k else -1 for k in (751, 793)],
    ), n


def verify(p):
    root = OUT / p
    t, z = load(root / "lines.npz"), load(root / "pieces.npz")
    edge = {name: check_edges(root, t, z, name) for name in ("real", "shift", "old_shift")}
    whole = (t["offset"][z["row"]] == z["first"]) & (t["offset"][z["row"] + 1] == z["last"])
    groups = load(root / "families.npz")
    masks = load(root / "masks.npz")
    stored = load(root / "assignments.npz")
    count = 0
    peak = 0
    for q in table(OUT / "ceilings.tsv"):
        if q["pool"] != p:
            continue
        case, slot, mode = q["case"], q["queue"], q["metric"]
        name = case + "__" + slot
        owner, mask = groups[case], masks[name]
        e = edge[case if case in ("shift", "old_shift") else "real"]
        take = mask[e["line"]]
        if mode == "strict":
            take &= e["time_iou"] >= 0.5
        if mode in ("observed", "three"):
            take &= e["observed"] >= (1 if mode == "observed" else 3)
        if mode == "half":
            take &= e["fraction"] >= 0.5
        if mode == "whole":
            take &= whole[e["piece"]]
        assigned = stored[name + "__" + mode + "__edge"]
        avail = stored[name + "__" + mode + "__available"]
        assert np.array_equal(np.flatnonzero(avail), np.unique(e["ref"][take]))
        ids = assigned[assigned >= 0]
        assert take[ids].all() and np.array_equal(e["ref"][ids], np.flatnonzero(assigned >= 0))
        sort = ids[np.lexsort((e["start"][ids], owner[e["line"][ids]]))]
        fam = owner[e["line"][sort]]
        assert ((fam[:-1] != fam[1:]) | (e["end"][sort[:-1]] <= e["start"][sort[1:]])).all()
        expected = tuple(
            int(q[k]) for k in ("chirp_max", "trill_max", "total_max", "trill_if_751", "trill_if_793")
        )
        actual, n = independent_bounds(
            e["ref"][take], owner[e["line"][take]], e["start"][take], e["end"][take]
        )
        assert actual == expected, (p, name, mode, actual, expected)
        count += 1
        peak = max(peak, n)
    return dict(
        policy_metrics=count,
        bounds=count * 5,
        raw_links={k: len(e["ref"]) for k, e in edge.items()},
        max_binary_variables_after_reduction=peak,
    )


if __name__ == "__main__":
    result = {p: verify(p) for p in POOLS}
    print(result)
    write(OUT / "certificate.json", result)
