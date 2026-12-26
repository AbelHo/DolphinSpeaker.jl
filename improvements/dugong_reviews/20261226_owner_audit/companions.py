"""Measure which archived marks have directly observed evidence on a grouped secondary line."""

from collections import defaultdict
import numpy as np

from matches import References
from screen import Signals
from shared import LAB, OUT, POOLS, load, save, write
from support import collect

STEP = 256 / 48000


def traces(a):
    z = load(
        LAB / "tracks" / f"{a.pool}.npz", ["eligible", "parent", "member", "offset", "frame", "freq", "id"]
    )
    ids = np.cumsum(z["eligible"]) - 1
    lines = defaultdict(dict)
    for k, row in enumerate(z["parent"]):
        if not z["eligible"][row]:
            continue
        s, e = z["offset"][k : k + 2]
        f = z["frame"][s:e]
        v = z["freq"][s:e]
        clock = np.arange(f[0], f[-1] + 1)
        pitch = np.interp(clock, f, v)
        if len(clock) >= 5:
            pitch = np.convolve(
                np.pad(pitch, 2, mode="edge"), np.array([1.0, 2.0, 3.0, 2.0, 1.0]) / 9.0, mode="valid"
            )
        j = ids[row]
        lines[j][int(z["member"][k])] = dict(
            frame=f,
            freq=pitch,
            line_id=int(z["id"][k]),
            lo=float(v.min()),
            hi=float(v.max()),
            median=float(np.median(v)),
            t=clock * STEP,
        )
    return lines


def evidence(a, t, lines):
    modes = ["lead", "observed", "constant", "reverse", "strict_parent", "centered", "context"]
    edges = {k: [] for k in modes}
    marks = defaultdict(list)
    for i, file in enumerate(t.rec):
        marks[file].append(i)
    for j, group in lines.items():
        start, end = a.boxes[j, :2]
        mid = (start + end) / 2
        half = max(0.12, (end - start) * 0.7)
        for k, line in group.items():
            x = line["t"]
            y = line["freq"]
            for i in marks[a.rec[j]]:
                left, right, lo, hi = t.boxes[i]
                if left > x[-1] or right < x[0]:
                    continue
                clock = np.linspace(left, right, 40)
                sampled = np.isin(np.rint(clock / STEP), line["frame"])

                def obs(pitch):
                    v = np.interp(clock, x, pitch, left=-1.0, right=-1.0)
                    return sampled & (v > lo - 150.0) & (v < hi + 150.0)

                seen = obs(y)
                if not k:
                    if seen.sum() >= 20:
                        edges["lead"].append((i, j, k, int(seen.sum())))
                    continue
                tests = dict(
                    observed=seen,
                    constant=obs(np.full_like(y, line["median"])),
                    reverse=obs(y[::-1]),
                    strict_parent=seen & (clock >= start) & (clock <= end),
                    centered=seen & (np.abs(clock - mid) <= half),
                    context=seen & (np.abs(clock - mid) <= half + 1),
                )
                for name, which in tests.items():
                    if which.sum() >= 20:
                        edges[name].append((i, j, k, int(which.sum())))
    return edges


def inspect(p):
    a = Signals(p)
    t = References(a)
    lines = traces(a)
    peak = load(OUT / p / "transfer.npz")["score_peak"]
    data = evidence(a, t, lines)
    # The exact diagnostic changes no primary mask or metric.
    extra = load(OUT / p / "fragments.npz")
    geometric = collect(a, t, extra)
    detail = {}
    full = a.boxes.copy()
    rows = []
    for j, group in lines.items():
        for k, line in group.items():
            if not k:
                continue
            begin, end = line["t"][0] - STEP / 2, line["t"][-1] + STEP / 2
            full[j, 0] = min(full[j, 0], begin)
            full[j, 1] = max(full[j, 1], end)
            if a.broad[j]:
                rows.append(
                    dict(
                        uid=a.uid[j],
                        member=k,
                        line_id=line["line_id"],
                        recording=a.rec[j],
                        start_s=begin,
                        end_s=end,
                        minimum_hz=line["lo"],
                        maximum_hz=line["hi"],
                        median_hz=line["median"],
                        lead_hz=group[0]["median"],
                        ratio=line["median"] / group[0]["median"],
                        score_peak=int(peak[j]),
                    )
                )
    write(p + "/companions.tsv", rows)
    details = []
    for name, mask in [("score_peak", peak), ("R28", a.broad)]:
        found = t.compute(mask)
        counts = {}
        selected = {}
        for metric, options in data.items():
            chosen = {}
            for i, j, k, n in sorted(options, key=lambda v: v[-1], reverse=True):
                if mask[j]:
                    chosen.setdefault(i, (j, k, n))
            selected[metric] = chosen
            flags = np.isin(np.arange(len(t.refs)), list(chosen))
            if metric == "lead":
                assert np.array_equal(flags | found["matched"], found["found_observed"])
            counts[metric] = dict(
                total=t.counts(flags),
                extra=t.counts(flags & ~found["found"]),
                absent_from_lead=t.counts(flags & ~found["through"]),
                also_time_matched=t.counts(flags & ~found["through"] & found["matched"]),
            )
        add = {i for i in selected["observed"] if not found["found"][i]}
        for i in sorted(add):
            j, k, n = selected["observed"][i]
            details.append(
                dict(
                    policy=name,
                    reference=t.refs[i]["id"],
                    type=t.refs[i]["type"],
                    uid=a.uid[j],
                    member=k,
                    samples=n,
                    median=lines[j][k]["median"],
                    lead=lines[j][0]["median"],
                    **{
                        q: int(i in selected[q])
                        for q in ["strict_parent", "centered", "context", "constant", "reverse"]
                    },
                )
            )
        lead = {i for j, k, _, _, i, *_ in geometric if mask[j] and not k}
        other = {i for j, k, _, _, i, *_ in geometric if mask[j] and k} - lead
        lower, upper = set(), set()
        for i in other:
            if i in selected["observed"]:
                j, k, n = selected["observed"][i]
                (lower if lines[j][k]["median"] < lines[j][0]["median"] else upper).add(i)
        seconds = t.workload(mask)
        original = a.boxes
        a.boxes = full
        extended = t.workload(mask)
        a.boxes = original
        detail[name] = dict(
            counts=counts,
            parents_with_companions=sum(len(lines[j]) > 1 for j in np.flatnonzero(mask)),
            secondary_lines=sum(len(lines[j]) - 1 for j in np.flatnonzero(mask)),
            possible_joint_only_on_secondary=len(other),
            also_observed_on_secondary=len(other & set(selected["observed"])),
            lower=len(lower),
            higher=len(upper),
            seconds=seconds,
            expanded_seconds=extended,
        )
        print(
            p,
            name,
            {k: v["extra"] for k, v in counts.items()},
            "extra seconds",
            round(extended - seconds, 2),
        )
    write(p + "/secondary_evidence.tsv", details)
    save(p + "/companions.json", detail)


if __name__ == "__main__":
    for pool in POOLS:
        inspect(pool)
