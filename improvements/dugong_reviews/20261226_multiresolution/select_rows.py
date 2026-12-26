"""Construct reference-free queues including numerical transfers and equal-parent controls."""

import numpy as np

from lab import AUDIT, OLD, OUT, POOLS, SR, STUDY, arrays, read, load, save, sha, source_id
from tracks import HOURS, FIRST, LENS, GROUPS, Tracks, tsv
from families import CASES, displacement

ROLES = read(STUDY / "spec.json")["held_fit_cal"]
QUOTA = int(28 * HOURS)
assert QUOTA == 3450


def tail(cal, values):
    return len(cal) - np.searchsorted(np.sort(cal), values, side="left")


def rank2(reference, values):
    ref = np.sort(reference)
    return np.searchsorted(ref, values, side="left") + np.searchsorted(ref, values, side="right")


def exposure(group):
    i = GROUPS == group
    return (LENS[i] - FIRST[i]).sum() / SR / 3600


def anchors(t):
    """Each old row has a held prediction and a different fit's calibration prediction."""
    d = OLD / "rank" / t.pool
    native = load(d / "predictions.npz", ["type_p", "score_S", "score_C", "uid"])
    idx = load(d / "calibration.npz")
    routed = load(OLD / "routing" / t.pool / "predictions.npz")
    original = load(OLD / "tracks" / f"{t.pool}.npz", ["eligible", "x", "pid"])
    ranks = read(OLD / "routing" / t.pool / "cuts.json")["cuts"]
    new = read(AUDIT / "transfer.json")["pools"][t.pool]["cuts"]
    assert np.array_equal(original["pid"][original["eligible"]], native["uid"])
    power = -original["x"][original["eligible"], 11]
    group = t.group[t.lead]
    answer = {key: np.zeros(len(t), bool) for key in ("peak", "R28", "peak_cal", "R28_cal")}
    for h, (_, g) in ROLES.items():
        ci = idx[h + "_index"]
        assert np.array_equal(ci, np.flatnonzero(group == g))
        top = idx[h + "_S"], idx[h + "_C"]

        def old_masks(ix, local, context, kind):
            x = np.where(kind, local, context)
            y = np.where(kind, tail(top[0], local), tail(top[1], context))

            def use(k):
                spec = ranks[h][k]
                return np.where(kind, local >= spec["local"], context >= spec["context"])

            return x, y, use("R_10"), use("R_28")

        xc, yc, head, base = old_masks(ci, *top, routed[h + "_cal"])
        remain = base & ~head
        cv = new[h]["score_peak"]
        u, v, w = cv["first_excluded"]

        def honor(ix, x, y, head, base):
            z = rank2(yc[remain], y) + rank2(power[ci[remain]], power[ix])
            return head | (base & ((z < u) | ((z == u) & ((y < v) | ((y == v) & (x > w))))))

        cp = honor(ci, xc, yc, head, base)
        assert cp.sum() == cv["cal_rows"]
        answer["peak_cal"][t.lead[ci]] = cp
        answer["R28_cal"][t.lead[ci]] = base
        hi = np.flatnonzero(group == h)
        test = old_masks(hi, native["score_S"][hi], native["score_C"][hi], native["type_p"][hi] > 0.5)
        answer["peak"][t.lead[hi]] = honor(hi, *test)
        answer["R28"][t.lead[hi]] = test[-1]
    assert np.array_equal(
        answer["peak"][t.lead], load(AUDIT / t.pool / "transfer.npz", ["score_peak"])["score_peak"]
    )
    assert np.array_equal(answer["R28"][t.lead], routed["R_28"])
    return answer, t.lead[routed["R_order"]]


def family_scores(t, owner, kind, features):
    candidates = np.flatnonzero((owner >= 0) & ~t.old)
    result = []
    for tag in ("held", "cal"):
        x = t.conf if kind == "confidence" else features[tag]
        v = np.full(len(t), -np.inf)
        np.maximum.at(v, owner[candidates], x[candidates])
        result.append(v)
    return result


def addition(t, held, cal, anchor, cal_anchor):
    accepted = anchor.copy()
    rate = np.full(len(t), np.inf)
    cuts = {}
    for h, (_, g) in ROLES.items():
        cohort = t.group == g
        valid = (t.group == h) & ~anchor & np.isfinite(held)
        hours = exposure(g)
        reference = cal[cohort & ~cal_anchor & np.isfinite(cal)]
        used = int((cohort & cal_anchor).sum())
        slots = int(hours * 28) - used
        assert slots >= 0
        # Strictly beat first excluded score. Equal values cross the boundary together.
        cut = float(np.sort(reference)[::-1][slots]) if slots < len(reference) else -1.0e30
        rate[valid] = tail(reference, held[valid]) / hours
        accepted |= valid & (held > cut)
        cuts[h] = dict(
            hours=hours,
            slots=slots,
            protected=used,
            eligible=len(reference),
            cut=cut,
            cal_extra=int((reference > cut).sum()),
            held_extra=int((valid & (held > cut)).sum()),
        )
        assert cuts[h]["cal_extra"] <= slots
    candidates = np.flatnonzero(np.isfinite(rate))
    order = candidates[np.lexsort((candidates, -held[candidates], rate[candidates]))]
    pooled = anchor.copy()
    pooled[order[: max(0, QUOTA - int(anchor.sum()))]] = True
    return accepted, pooled, cuts, rate


def windows(t, include, case):
    moved = displacement(t, case)
    a, b = t.start + moved, t.end + moved
    bounds = []
    for i, idx in enumerate(t.rows):
        use = idx[include[idx]]
        if not len(use):
            bounds.append(np.empty((0, 2), np.int64))
            continue
        q = use[np.argsort(a[use])]
        left = np.maximum(FIRST[i], a[q] - SR)
        right = np.minimum(LENS[i], b[q] + SR)
        begin = np.flatnonzero(left > np.r_[FIRST[i] - 1, np.maximum.accumulate(right)[:-1]])
        bounds.append(np.c_[left[begin], np.maximum.reduceat(right, begin)])
    return bounds


def reachable(t, base, mask, case):
    """No look beyond the union of selected listening windows. Keep all protected original lines."""
    seen = windows(t, base, "old")
    out = base.copy()
    delta = displacement(t, case)
    for r, slots in zip(t.rows, seen):
        if not len(slots):
            continue
        rows = r[mask[r] & ~t.old[r]]
        k = np.searchsorted(slots[:, 0], t.start[rows] + delta[rows], side="right") - 1
        good = (k >= 0) & (t.end[rows] + delta[rows] <= slots[k, 1])
        out[rows[good]] = True
    return out


def listen(t, mask, owner, case):
    roots = owner[mask]
    assert len(roots) and np.all(roots >= 0)
    i = np.unique(roots)
    delta = displacement(t, case)
    a = np.full(len(t), 2**62, np.int64)
    b = np.zeros(len(t), np.int64)
    np.minimum.at(a, roots, t.start[mask] + delta[mask])
    np.maximum.at(b, roots, t.end[mask] + delta[mask])
    lo = np.maximum(a[i] - SR, FIRST[t.file[i]])
    hi = np.minimum(b[i] + SR, LENS[t.file[i]])
    order = np.lexsort((lo, t.file[i]))
    # Offset unrelated files on a virtual clock. One gap separates successive files.
    gap = np.int64(LENS.max() + 1)
    x = lo[order] + gap * t.file[i[order]].astype(np.int64)
    y = hi[order] + gap * t.file[i[order]].astype(np.int64)
    seconds = np.maximum(0, y - np.maximum(x, np.r_[0, np.maximum.accumulate(y)[:-1]])).sum() / SR
    return dict(
        parents=len(i),
        old_parents=int(t.old[i].sum()),
        new_parents=int((~t.old[i]).sum()),
        lines=int(mask.sum()),
        new_lines=int((mask & ~t.old).sum()),
        seconds=float(seconds),
        family_seconds=float((b[i] - a[i]).sum() / SR),
        per_hour=len(i) / HOURS,
    )


def construct(t):
    root = OUT / t.pool
    parents = load(root / "families.npz")
    features = load(root / "frozen_scores.npz")
    locked = read(OUT / "physical.json")[t.pool]
    assert locked["sha"] == sha(root / "frozen_scores.npz")
    anchors_old, original_order = anchors(t)
    masks, receipts, diagnostics = {}, {}, {}
    stats = []

    def record(case, label, mask):
        owner = parents[case]
        assert not (mask & (owner < 0)).any()
        name = case + "__" + label
        masks[name] = mask
        stats.append(dict(pool=t.pool, case=case, queue=label, **listen(t, mask, owner, case)))

    def top(n):
        assert n <= len(original_order)
        sel = np.zeros(len(t), bool)
        sel[original_order[:n]] = True
        return t.old & sel[parents["old"]]

    for case in CASES:
        owner = parents[case]
        live = owner >= 0
        record(case, "all", live)
        if case == "old":
            record(case, "lead_all", t.member == 0)
            record(case, "size", top(QUOTA))
        for anchor in ("peak", "R28"):
            initial = anchors_old[anchor]
            attach = live & initial[owner]
            base = attach & t.old
            record(case, anchor, attach)
            if case == "old":
                record(case, "lead_" + anchor, attach & (t.member == 0))
            if case in ("short", "long", "null", "shift"):
                record(case, anchor + "_local", reachable(t, base, attach, case))
                record(case, anchor + "_neighborhood", reachable(t, base, live, case))
        if case in ("old", "old_shift"):
            continue
        for kind in ("S", "confidence"):
            held, cal = family_scores(t, owner, kind, features)
            for anchor in ("peak", "R28") if kind == "S" else ("peak",):
                selected, pooled, cuts, rate = addition(
                    t, held, cal, anchors_old[anchor], anchors_old[anchor + "_cal"]
                )
                tag = case + "__" + anchor + "_" + kind
                receipts[tag] = cuts
                diagnostics[tag + "__rate"] = rate
                diagnostics[tag + "__held"] = held
                if anchor == "peak":
                    record(case, kind + "_cut", live & selected[owner])
                    record(case, kind + "_size", live & pooled[owner])
                    if kind == "S":
                        record(case, "S_size_leads", (owner == np.arange(len(t))) & pooled)
                        record("old", "cost_" + case, top(int(selected.sum())))
                else:
                    record(case, "R28_size", live & pooled[owner])
    arrays(root / "masks.npz", **masks)
    arrays(root / "promotion.npz", **diagnostics)
    save(root / "cuts.json", receipts)
    return stats


if __name__ == "__main__":
    all_stats = []
    for p in POOLS:
        rows = construct(Tracks(p))
        all_stats.extend(rows)
        for r in rows:
            if r["case"] in ("short", "long", "null", "shift") and r["queue"] in ("all", "S_cut", "S_size"):
                print(p, r["case"], r["queue"], r["parents"], r["new_parents"], int(r["seconds"]))
    tsv(OUT / "workload.tsv", all_stats)
    save(
        OUT / "selection.json",
        dict(
            quota=QUOTA,
            roles=ROLES,
            code=source_id(["select_rows.py", "families.py", "tracks.py", "PROTOCOL.md", "PRINCIPLES.md"]),
            outputs={
                f"{p}/{q}": sha(OUT / p / q)
                for p in POOLS
                for q in (
                    "lines.npz",
                    "families.npz",
                    "frozen_scores.npz",
                    "masks.npz",
                    "promotion.npz",
                    "cuts.json",
                )
            },
        ),
    )
