"""What can a new ranking or interval boundary possibly recover? Diagnostic only."""

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

from matches import References
from screen import Signals
from shared import LAB, POOLS, load, read, save, sha, write

DT = 256 / 48000


def ceilings(a, t, mask):
    """Only trills compete. Permit an oracle to shorten to any subinterval of a parent."""
    r, b = t.boxes[t.i], a.boxes[t.j]
    limit = (np.minimum(b[:, 1], r[:, 1]) - np.maximum(b[:, 0], r[:, 0])) / (r[:, 1] - r[:, 0])
    rules = dict(
        time30=t.t >= 0.30,
        time50=t.t >= 0.50,
        time_or_traversal=(t.t >= 0.30) | (t.v >= 20),
        trim30=limit >= 0.30,
        trim50=limit >= 0.50,
        trim30_fixed_band=(limit >= 0.30) & (t.b >= 0.10),
        touch=t.t > 0,
        observed=t.obs >= 20,
    )
    out = {}
    for name, test in rules.items():
        ok = mask[t.j] & t.trill[t.i] & test
        rr, cc = t.i[ok], t.j[ok]
        bounds = {}
        for cap in [1, 2, 3, 4, 6]:
            rows = np.repeat(rr, cap)
            cols = (cc[:, None] * cap + np.arange(cap)).ravel()
            graph = csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(t.refs), len(a.uid) * cap))
            hits = maximum_bipartite_matching(graph, perm_type="column")
            bounds[str(cap)] = int((hits >= 0).sum())
        assert bounds["1"] == int((t.assign(ok) >= 0).sum())
        bounds["unlimited"] = len(np.unique(rr))
        out[name] = bounds
    return out


def projections(pool, a):
    src = LAB / "projection" / f"{pool}.npz"
    assert sha(src) == read(src.with_suffix(".json"))["output"]
    z = load(src, ["pid", "offset", "energy"])
    loc = {k: i for i, k in enumerate(z["pid"])}
    ix = np.array([loc[k] for k in a.uid])
    n = np.diff(z["offset"])[ix]
    assert np.allclose(n * DT, a.boxes[:, 1] - a.boxes[:, 0])
    return [z["energy"][z["offset"][i] : z["offset"][i + 1]] for i in ix]


def inside_rank(x, use):
    """Average level (in dB) against all placements of the same length on the same line."""
    n = use.sum()
    if n == 0 or n == len(x):
        return None
    assert np.ptp(np.flatnonzero(use)) == n - 1
    v = np.r_[0.0, np.cumsum(x, dtype=float)]
    all_starts = (v[n:] - v[:-n]) / n
    column = all_starts[use.argmax()]
    return float(((all_starts < column).sum() + 0.5 * (all_starts == column).sum()) / len(all_starts))


def diagnose(a, t):
    chosen = a.broad
    projected = projections(a.pool, a)
    existing = t.compute(chosen)
    all_mask = np.ones(len(chosen), bool)
    all_hits = t.compute(all_mask)
    summary = dict(
        ceilings={name: ceilings(a, t, mask) for name, mask in [("R28", chosen), ("all", all_mask)]}
    )
    witnesses = []
    per_parent = np.bincount(t.j[(t.v >= 20) & chosen[t.j]], minlength=len(a.uid))
    for target, name in [(t.trill, "trill"), (~t.trill, "chirp")]:
        missing = target & ~existing["matched"]
        through = missing & existing["through"]
        absent = missing & ~existing["through"]
        data = dict(
            total=target.sum(),
            R28_matched=(existing["matched"] & target).sum(),
            missing=missing.sum(),
            through_only=through.sum(),
            not_found=absent.sum(),
            all_matched=(all_hits["matched"] & target).sum(),
            all_found=(all_hits["found"] & target).sum(),
            all_recover_misses=(missing & all_hits["matched"]).sum(),
            any_selected_overlap=(missing & t.hit(chosen[t.j])).sum(),
            through_only_has_valid_time=(through & t.hit(chosen[t.j] & (t.t >= 0.30))).sum(),
            through_only_has_observed=(through & existing["found_observed"]).sum(),
            not_found_touch=(absent & t.hit(chosen[t.j])).sum(),
            not_found_no_parent_anywhere=(absent & ~t.hit(t.t > 0)).sum(),
        )
        ratios, rows = [], []
        for i in np.flatnonzero(through):
            eligible = np.flatnonzero((t.i == i) & chosen[t.j] & (t.v >= 20))
            best = eligible[np.lexsort((t.j[eligible], -t.t[eligible], -t.v[eligible]))[0]]
            j = t.j[best]
            r, b = t.boxes[i], a.boxes[j]
            ratio = (b[1] - b[0]) / (r[1] - r[0])
            ratios.append(ratio)
            e = projected[j]
            clock = b[0] + (np.arange(len(e)) + 0.5) * DT
            use = (clock >= r[0]) & (clock < r[1])
            assert use.any()
            row = dict(
                ref=t.refs[i]["id"],
                type=name,
                uid=a.uid[j],
                rank=a.rank[j],
                recording=a.rec[j],
                ref_start=r[0],
                ref_end=r[1],
                parent_start=b[0],
                parent_end=b[1],
                duration_ratio=ratio,
                traversal=t.v[best],
                observed=t.obs[best],
                time_iou=t.t[best],
                band_iou=t.b[best],
                all_witnesses_long=int(
                    all(np.diff(a.boxes[t.j[eligible], :2]).ravel() > (r[1] - r[0]) / 0.30)
                ),
                marks_on_parent=per_parent[j],
                simultaneous_eligible=len(eligible),
                snr_percentile=inside_rank(e[:, 0], use),
                level_percentile=inside_rank(e[:, 1], use),
                snr_gain_db=float(np.median(e[use, 0]) - np.median(e[~use, 0])) if (~use).any() else None,
                level_gain_db=float(np.median(e[use, 1]) - np.median(e[~use, 1])) if (~use).any() else None,
            )
            witnesses.append(row)
            rows.append(row)
        data.update(
            witness_parents=len({r["uid"] for r in rows}),
            multiple=sum(r["marks_on_parent"] > 1 for r in rows),
            median_duration_ratio=np.median(ratios),
            witness_too_long=int((np.array(ratios) > 1 / 0.3).sum()),
            every_witness_too_long=sum(r["all_witnesses_long"] for r in rows),
        )
        for k in ["snr_gain_db", "level_gain_db", "snr_percentile", "level_percentile"]:
            measured = [r[k] for r in rows if r[k] is not None]
            threshold = 0.5 if "percentile" in k else 0
            data[k] = dict(
                n=len(measured),
                median=np.median(measured),
                above=int((np.array(measured) > threshold).sum()),
            )
        summary[name] = data
    write(a.pool + "/witnesses.tsv", witnesses)
    save(a.pool + "/capacity.json", summary)
    return summary


if __name__ == "__main__":
    for pool in POOLS:
        a = Signals(pool)
        q = diagnose(a, References(a))
        print(pool, q["trill"])
        for label, rules in q["ceilings"].items():
            print(
                label, {k: v for k, v in rules.items() if k in ("trim30", "trim30_fixed_band", "observed")}
            )
