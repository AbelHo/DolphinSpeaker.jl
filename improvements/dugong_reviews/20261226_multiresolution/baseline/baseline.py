"""April representation audit. All outputs stay in this directory."""

from collections import defaultdict
import csv
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "20261226_owner_audit"))
from matches import References  # noqa: E402
from screen import Signals  # noqa: E402
from shared import BASE, LAB, OUT, POOLS, load, read, sha, table  # noqa: E402
import support  # noqa: E402

THRESHOLDS = {"30": 0.30, "50": 0.50}
LOSSES = ("no_ridge", "gap", "time", "band", "rank")
KEYS = ("pool", "queue", "lines")


def write(name, rows):
    with (HERE / name).open("w", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def metadata(t):
    spec = read(BASE / "spec.json")
    assert spec["events"]["iou"] == list(THRESHOLDS.values())
    assert spec["events"]["joint_band"] == 0.1
    cache = table(HERE / "background.tsv")
    assert [r["id"] for r in cache] == [r["id"] for r in t.refs]
    rows = []
    for i, (ref, bg) in enumerate(zip(t.refs, cache)):
        assert int(ref["ref"]) == i
        start, end = int(ref["start_sample"]), int(ref["stop_sample"])
        pitch = sum(t.boxes[i, 2:]) / 2
        db = float(bg["dbfs"])
        fits = [
            key for key, (fit, _) in spec["held_fit_cal"].items() if ref["group"] in fit
        ]
        assert len(fits) == 2
        rows.append(
            dict(
                **ref,
                duration_ms=round((end - start) / 48, 6),
                midpoint_hz=round(pitch, 4),
                dbfs=bg["dbfs"],
                fit="".join(fits),
                duration=np.digitize(end - start, [3072, 4608, 6144, 9216]),
                pitch=np.digitize(pitch, [3000, 4000, 6000, 8000]),
                noise=np.digitize(db, [-41.25, -40.65, -40.25]),
            )
        )
    return rows


def components(options):
    """Join parents sharing any reference. Separate components optimize independently."""
    by_ref = defaultdict(set)
    for parent, choices in options.items():
        for ref in set().union(*choices):
            by_ref[ref].add(parent)
    remaining = set(options)
    while remaining:
        todo = {min(remaining)}
        parents = set()
        while todo:
            parent = todo.pop()
            parents.add(parent)
            for ref in set().union(*options[parent]):
                todo.update(by_ref[ref] - parents)
        remaining -= parents
        yield sorted(parents)


def optima(options, trill, conflicts=None):
    """Enumerate distinct attainable reference sets, with no identity tie-break."""
    status = {}
    total = 0
    frontier = {(0, 0)}
    for parents in components(options):
        states = {frozenset()}
        for parent in parents:
            states |= {
                s | choice
                for s in states
                for choice in options[parent]
                if s.isdisjoint(choice)
            }
        refs = set().union(*states)
        total += max(map(len, states))
        counts = {
            (len(s) - int(trill[list(s)].sum()), int(trill[list(s)].sum()))
            for s in states
        }
        # Keep only nondominated count pairs for the joint floor calculation.
        pairs = {(a + c, b + d) for a, b in frontier for c, d in counts}
        frontier = set()
        best = -1
        for c, d in sorted(pairs, reverse=True):
            if d > best:
                frontier.add((c, d))
                best = d
        for kind in (False, True):
            wanted = {i for i in refs if trill[i] == kind}
            if not wanted:
                continue
            subsets = {s & wanted for s in states}
            maximum = max(map(len, subsets))
            winners = [s for s in subsets if len(s) == maximum]
            always = frozenset.intersection(*winners)
            possible = frozenset.union(*winners)
            if conflicts is not None and maximum < len(wanted):
                conflicts.append(
                    (parents, sorted(wanted), sorted(map(sorted, winners)))
                )
            for i in wanted:
                status[i] = (
                    "fixed"
                    if i in always
                    else "exchange"
                    if i in possible
                    else "blocked"
                )
    return status, total, frontier


def archive(a, t):
    """Check fragment provenance and count real frame centers for all overlapping lines."""
    track = load(
        LAB / "tracks" / f"{a.pool}.npz",
        ["eligible", "pid", "rec", "parent", "member", "offset", "frame", "freq"],
    )
    path = OUT / a.pool / "fragments.npz"
    source = read(OUT / "support.json")["inputs"][a.pool]
    assert sha(path) == source["digest"]
    z = load(path)
    assert len(z["parent"]) == source["fragments"]
    assert int((z["member"] == 0).sum()) == source["leading"]
    role = np.cumsum(track["eligible"]) - 1
    by_rec = defaultdict(list)
    samples = {}
    cursor = 0
    for line, j in enumerate(track["parent"]):
        lo, hi = track["offset"][line : line + 2]
        frames = track["frame"][lo:hi]
        freq = track["freq"][lo:hi].astype(float)
        assert np.all(np.diff(frames) > 0)
        uid = track["pid"][j]
        rec = track["rec"][j]
        parent = int(role[j]) if track["eligible"][j] else -1
        member = int(track["member"][line])
        if parent >= 0:
            assert a.uid[parent] == uid and a.rec[parent] == rec
            samples[parent, member] = (frames * 256, freq)
            spans = support.spans(frames)
            section = slice(cursor, cursor + len(spans))
            cursor = section.stop
            assert np.all(z["parent"][section] == parent)
            assert np.all(z["member"][section] == member)
            assert np.array_equal(
                z["frames"][section], [(frames[x], frames[y - 1] + 1) for x, y in spans]
            )
        by_rec[rec].append((parent, member, frames, freq))
    assert cursor == len(z["parent"])
    edges = support.collect(a, t, z)
    assert len(edges) == source["joint_edges"]
    coords = (z["frames"] * 256 - 128) / 48000.0
    observations = []
    for i, (_, _, bottom, top) in enumerate(t.boxes):
        start, stop = (int(t.refs[i][k]) for k in ("start_sample", "stop_sample"))
        lines = []
        for parent, member, frames, freq in by_rec[t.rec[i]]:
            if frames[0] * 256 >= stop or frames[-1] * 256 < start:
                continue
            lo, hi = np.searchsorted(frames * 256, [start, stop])
            if hi > lo:
                count = np.count_nonzero((freq[lo:hi] >= bottom) & (freq[lo:hi] <= top))
                lines.append((parent, member, hi - lo, count))
        observations.append(lines)
    return z, coords, edges, observations, samples


def iou(start, stop, spans):
    return (np.minimum(stop, spans[:, 1]) - np.maximum(start, spans[:, 0])) / (
        np.maximum(stop, spans[:, 1]) - np.minimum(start, spans[:, 0])
    )


def geometry(t, a, z, coords, mask, allow, observations, samples):
    """Retain the strongest fragment witnesses even for failures."""
    use = mask[z["parent"]] & (allow | (z["member"] == 0))
    recs = a.rec[z["parent"]]
    index = {rec: np.flatnonzero(use & (recs == rec)) for rec in set(t.rec)}
    rows = []
    for i, (left, right, bottom, top) in enumerate(t.boxes):
        lines = observations[i]
        start, stop = (int(t.refs[i][k]) for k in ("start_sample", "stop_sample"))
        visible = [
            (n, b) for j, k, n, b in lines if j >= 0 and mask[j] and (allow or not k)
        ]
        ids = index[t.rec[i]]
        ids = ids[(coords[ids, 0] < right) & (coords[ids, 1] > left)]
        time = iou(left, right, coords[ids])
        band = iou(bottom, top, z["bands"][ids])
        obs = max((n for n, b in visible), default=0)
        in_band = max((b for n, b in visible), default=0)
        raw = max((n for j, k, n, b in lines if allow or not k), default=0)
        row = dict(
            ref=i,
            raw_max=raw,
            lines_seen=len(visible),
            obs_max=obs,
            in_band_max=in_band,
            touching=len(ids),
            time_max=round(max(time, default=0), 8),
            time_if_band=round(max(time[band >= 0.1], default=0), 8),
        )
        for label, threshold in THRESHOLDS.items():
            timed = time >= threshold
            good = timed & (band >= 0.1)
            candidates = ids[good]
            parents = z["parent"][candidates]
            best = int(candidates[np.argmax(time[good])]) if good.any() else -1
            actual = 0
            for k in candidates:
                centers, freq = samples[z["parent"][k], z["member"][k]]
                first, last = z["frames"][k] * 256
                inside = (centers >= max(start, first)) & (centers < min(stop, last))
                actual = max(
                    actual, np.count_nonzero(inside & (freq >= bottom) & (freq <= top))
                )
            row.update(
                {
                    f"band_if_time{label}": round(
                        max(0, max(band[timed], default=0)), 8
                    ),
                    f"edges{label}": len(candidates),
                    f"parents{label}": len(np.unique(parents)),
                    f"edge_in_band{label}": actual,
                    f"witness{label}": best if best >= 0 else "",
                    f"lead{label}": int(np.any(z["member"][candidates] == 0)),
                }
            )
            if good.any():
                row[f"loss{label}"] = ""
            elif not obs:
                row[f"loss{label}"] = "gap" if len(ids) else "no_ridge"
            elif not timed.any():
                row[f"loss{label}"] = "time"
            else:
                row[f"loss{label}"] = "band"
        rows.append(row)
    return rows


def validate(status, frontier, prior, t, mask):
    assert int(prior["parents"]) == mask.sum()
    for kind, subtype in enumerate(("chirp", "trill")):
        ids = [i for i in status if t.trill[i] == kind]
        assert len(ids) == int(prior["any_" + subtype])
        assert max(p[kind] for p in frontier) == int(prior[subtype + "_max"])
    conditional = max((r for c, r in frontier if c >= 751), default=None)
    assert prior["trill_if_751"] == (
        str(conditional) if conditional is not None else ""
    )
    assert prior["possible"] == str(conditional is not None and conditional >= 217)


def original(t, mask):
    """Before fragmentation, one original lead box can serve just one reference."""
    actual = t.compute(mask)
    rows = [
        dict(
            found=int(actual["found"][i]),
            found_observed=int(actual["found_observed"][i]),
            matched=int(actual["matched"][i]),
            parent_joint=int(actual["joint"][i]),
        )
        for i in range(len(t.refs))
    ]
    for label, threshold in THRESHOLDS.items():
        good = mask[t.j] & (t.t >= threshold) & (t.b >= 0.1)
        options = defaultdict(set)
        for i, j in zip(t.i[good], t.j[good]):
            options[j].add(frozenset([i]))
        status, total, _ = optima(options, t.trill)
        assert (t.assign(good) >= 0).sum() == total
        for i, row in enumerate(rows):
            row[f"box_status{label}"] = status.get(i, "none")
    return rows


def audit(a, t, published):
    z, coords, edges, obs, samples = archive(a, t)
    masks = dict(
        all=np.ones(len(a.uid), bool),
        R28=a.broad,
        score_peak=load(OUT / a.pool / "transfer.npz", ["score_peak"])["score_peak"],
    )
    assert np.all(~masks["score_peak"] | a.broad)
    assert set(a.uid[masks["score_peak"]]) == {
        r["uid"] for r in table(OUT / a.pool / "score_peak.tsv")
    }
    boxes = {q: original(t, mask) for q, mask in masks.items()}
    results = []
    bounds = []
    conflicts = []
    for lines in ("lead", "members"):
        allow = lines == "members"
        for queue, mask in masks.items():
            key = dict(pool=a.pool, queue=queue, lines=lines)
            rows = geometry(t, a, z, coords, mask, allow, obs, samples)
            if queue == "all":
                full = rows
            for i, row in enumerate(rows):
                row.update(key, **boxes[queue][i])
            for metric in support.METRICS:
                sets = support.options(edges, np.arange(len(mask)), allow, metric)
                competing = []
                status, total, frontier = optima(
                    {j: s for j, s in sets.items() if mask[j]}, t.trill, competing
                )
                prior = published[(*key.values(), metric)]
                validate(status, frontier, prior, t, mask)
                bounds.append(dict(**prior, total_max=total))
                if metric == "typed_joint":
                    continue
                label = "30" if metric == "joint" else "50"
                for parents, refs, winners in competing:
                    conflicts.append(
                        dict(
                            **key,
                            time_iou=label,
                            type=t.refs[refs[0]]["type"],
                            parent_rows=",".join(map(str, parents)),
                            refs=",".join(map(str, refs)),
                            maximum=len(winners[0]),
                            alternatives="|".join(
                                ",".join(map(str, s)) for s in winners
                            ),
                        )
                    )
                edge_counts = np.bincount(
                    [
                        e[4]
                        for e in edges
                        if mask[e[0]]
                        and (allow or not e[1])
                        and (label == "30" or e[5])
                    ],
                    minlength=len(rows),
                )
                for i, row in enumerate(rows):
                    assert row[f"edges{label}"] == edge_counts[i]
                    assert (i in status) == bool(edge_counts[i])
                    row[f"status{label}"] = status.get(i, "none")
                    if not edge_counts[i]:
                        row[f"loss{label}"] = full[i][f"loss{label}"] or "rank"
            results.extend(rows)
    return results, bounds, conflicts


def strata(refs):
    yield "all", "all", list(range(len(refs)))
    for col in ("day", "group", "duration", "pitch", "noise", "iso10", "faint"):
        for value in sorted(set(r[col] for r in refs)):
            yield col, value, [i for i, r in enumerate(refs) if r[col] == value]
    for held in "ABCD":
        yield "fit", held, [i for i, r in enumerate(refs) if held in r["fit"]]


def summarize(refs, ledger):
    rows = []
    groups = defaultdict(list)
    for row in ledger:
        groups[tuple(row[k] for k in KEYS)].append(row)
    for key, block in groups.items():
        for axis, value, indices in strata(refs):
            for kind in ("chirp", "trill"):
                subset = [block[i] for i in indices if refs[i]["type"] == kind]
                if not subset:
                    continue
                for label in THRESHOLDS:
                    counts = dict(
                        n=len(subset),
                        observed=sum(r["obs_max"] > 0 for r in subset),
                        in_band=sum(r["in_band_max"] > 0 for r in subset),
                        in_band20=sum(r["in_band_max"] >= 20 for r in subset),
                        any=sum(r[f"edges{label}"] > 0 for r in subset),
                        edge_in_band=sum(r[f"edge_in_band{label}"] > 0 for r in subset),
                        box_any=sum(r[f"box_status{label}"] != "none" for r in subset),
                        found=sum(r["found"] for r in subset),
                        parent_joint=sum(r["parent_joint"] for r in subset),
                    )
                    for loss in LOSSES:
                        counts[loss] = sum(r[f"loss{label}"] == loss for r in subset)
                    for state in ("fixed", "exchange", "blocked"):
                        counts[state] = sum(
                            r[f"status{label}"] == state for r in subset
                        )
                    assert sum(counts[k] for k in LOSSES) + counts["any"] == len(subset)
                    assert (
                        counts["fixed"] + counts["exchange"] + counts["blocked"]
                        == counts["any"]
                    )
                    rows.append(
                        dict(
                            zip(KEYS, key),
                            axis=axis,
                            value=value,
                            type=kind,
                            time_iou=label,
                            **counts,
                        )
                    )
    return rows


def main():
    prior = {
        tuple(r[k] for k in (*KEYS, "metric")): r
        for r in table(OUT / "support.tsv")
        if r["pool"] in POOLS
    }
    ledger, bounds, conflicts = [], [], []
    for pool in POOLS:
        a = Signals(pool)
        t = References(a)
        refs = metadata(t)
        rows, checks, competition = audit(a, t, prior)
        conflicts.extend(competition)
        ledger.extend(rows)
        bounds.extend(checks)
    assert len(ledger) == 12888 and len(bounds) == len(prior) == 36
    write("references.tsv", refs)
    write("ledger.tsv", ledger)
    write("bounds.tsv", bounds)
    write("conflicts.tsv", conflicts)
    write("summary.tsv", summarize(refs, ledger))


if __name__ == "__main__":
    main()
