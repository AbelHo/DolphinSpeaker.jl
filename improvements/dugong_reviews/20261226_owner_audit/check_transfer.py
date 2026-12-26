"""Assess independently calibrated lists without changing their cutoffs."""

import numpy as np

from estimates import Survey
from matches import References
from screen import Signals
from shared import LAB, OUT, POOLS, load, read, save, sha, write
from transfer import METHODS


def compare(pool):
    a = Signals(pool)
    truth = References(a)
    survey = Survey(a)
    spec = read(OUT / "transfer.json")["pools"][pool]
    root = OUT / pool
    assert spec["digest"] == sha(root / "transfer.npz")
    keep = load(root / "transfer.npz")
    c = read(LAB / "routing" / pool / "summary.json")
    hits = {k: truth.compute(v) for k, v in keep.items()}
    rows = []
    daily = []
    detail = {}
    for k, m in keep.items():
        q = truth.summary(m, hits[k])
        targets = bool(np.all(np.array(q["found"]) >= [751, 217]))
        budget = q["n"] <= 0.9 * c["C_28"]["alerts"]
        isolated = q["isolated"] >= c["C_24"]["isolated10"]
        info = survey.domain(m)
        entry = dict(
            pool=pool,
            method=k,
            rows=q["n"],
            seconds=round(q["seconds"], 2),
            isolated=q["isolated"],
            faint=q["faint"],
            savings=1 - q["n"] / c["C_28"]["alerts"],
            **{
                x + "_" + label: y
                for x in ("found", "matched", "joint", "time50", "typed")
                for label, y in zip(("chirp", "trill"), q[x])
            },
            clear=info["estimate"]["rate"],
            sd=info["estimate"]["sd"],
            passes=int(budget and targets and isolated),
        )
        controls = {}
        for name in ["matched_" + k, "score", "score_other_shift"] if k in METHODS else ["score"]:
            base = keep[name]
            control = dict(
                n_removed=int((base & ~m).sum()),
                n_added=int((m & ~base).sum()),
                clear_change=survey.result(m, base),
                added=survey.domain(m & ~base),
                dropped=survey.domain(base & ~m),
            )
            for metric in ("found", "matched", "joint", "time50"):
                u, v = hits[k][metric], hits[name][metric]
                control[metric] = dict(
                    gained=truth.counts(u & ~v), lost=truth.counts(v & ~u), delta_without_day={}
                )
                for day in np.unique(truth.date):
                    use = truth.date != day
                    control[metric]["delta_without_day"][str(day)] = np.subtract(
                        truth.counts(u & use), truth.counts(v & use)
                    )
            controls[name] = control
        for day in np.unique(truth.date):
            mask = truth.date == day
            files = np.array([int(r.split("/")[-1][6:8]) == day for r in a.rec])
            daily.append(
                dict(
                    method=k,
                    day=day,
                    n=int((files & m).sum()),
                    **{
                        x + "_" + label: y
                        for x in ("found", "matched", "joint")
                        for label, y in zip(("chirp", "trill"), truth.counts(mask & hits[k][x]))
                    },
                )
            )
        detail[k] = dict(stats=q, review=info, compared=controls)
        print(
            pool,
            k,
            q["n"],
            q["found"],
            q["matched"],
            q["joint"],
            q["isolated"],
            round(q["seconds"]),
            round(entry["clear"] * 100, 1),
            "*" if entry["passes"] else "",
        )
        rows.append(entry)
    write(pool + "/transfer_days.tsv", daily)
    save(pool + "/transfer.json", detail)
    np.savez_compressed(
        root / "transfer_hits.npz", **{k + "__" + x: y for k, v in hits.items() for x, y in v.items()}
    )
    return rows


if __name__ == "__main__":
    write("transfer.tsv", [row for pool in POOLS for row in compare(pool)])
