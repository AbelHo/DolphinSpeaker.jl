"""Compare fixed review screens with frozen references and a separate survey overlay."""

import numpy as np

from estimates import Survey
from matches import References
from screen import Signals
from shared import LAB, OUT, POOLS, load, read, save, sha, write


def evaluate(pool):
    a = Signals(pool)
    truth = References(a)
    survey = Survey(a)
    qfile = OUT / pool / "queues.npz"
    lock = read(OUT / "selection.json")
    assert lock["pools"][pool]["sha256"] == sha(qfile)
    for name, h in lock["sources"].items():
        assert sha(LAB / name) == h
    masks = load(qfile)
    original = read(LAB / "routing" / pool / "summary.json")
    base = original["C_28"]
    scores = {}
    hits = {}
    daily = []
    print(pool, "n   found   matched   owner % [sd]  vs score pp [sd]  iso   seconds")
    for method, mask in masks.items():
        outcome = truth.compute(mask)
        hits[method] = outcome
        stats = truth.summary(mask, outcome)
        if method.startswith("R"):
            old = original["R_" + method[1:]]
            assert all(stats[v] == old[v] for v in outcome)
            assert np.isclose(stats["seconds"], old["listening_seconds"])
            assert stats["n"] == old["alerts"] and stats["isolated"] == old["isolated10"]
        delta = survey.result(mask, masks["score"])
        broad = survey.result(mask, a.broad)
        keep = survey.domain(mask)
        vote = keep["estimate"]
        assert abs(vote["rate"] - survey.result(a.broad)["rate"] - broad["rate"]) < 1e-10
        checks = dict(
            cost=stats["n"] <= 0.9 * base["alerts"],
            coverage=bool(np.all(np.array(stats["found"]) >= [751, 217])),
            isolation=stats["isolated"] >= original["C_24"]["isolated10"],
        )
        pct = 1 - stats["n"] / base["alerts"]
        scores[method] = dict(
            reference=stats,
            gates=checks,
            passes=all(checks.values()),
            saved_vs_context=pct,
            saved_vs_switch=1 - stats["n"] / a.broad.sum(),
            retained=keep,
            removed=survey.domain(a.broad & ~mask),
            vs_score=delta,
            vs_broad=broad,
        )
        print(
            f"{method:18s} {stats['n']} {stats['found']} {stats['matched']} "
            f"{100 * vote['rate']:.1f} ({100 * vote['sd']:.1f}) {100 * delta['rate']:+.1f} ({100 * delta['sd']:.1f}) "
            f"{stats['isolated']} {stats['seconds']:.0f}",
            "*" if all(checks.values()) else "",
        )
    for method, mask in masks.items():
        for day in np.unique(truth.date):
            d = truth.date == day
            f = np.array([int(k.split("/")[-1][6:8]) == day for k in a.rec])
            row = dict(method=method, day=day, rows=int((mask & f).sum()))
            for metric in ("found", "matched", "joint"):
                for label, compare in [("total", None), ("score", "score"), ("broad", "R28")]:
                    hit = hits[method][metric]
                    counts = truth.counts(d & hit)
                    ref = truth.counts(d & hits[compare][metric]) if compare else [0, 0]
                    for k, n, r in zip(["chirp", "trill"], counts, ref):
                        row[f"{metric}_{label}_{k}"] = n - r
            daily.append(row)
        diff = {}
        for label in ("score", "R28"):
            change = {}
            for metric in ("found", "matched", "joint"):
                x, y = hits[method][metric], hits[label][metric]
                by = [
                    int((x & (truth.date != day)).sum() - (y & (truth.date != day)).sum())
                    for day in np.unique(truth.date)
                ]
                change[metric] = dict(
                    gained=truth.counts(x & ~y),
                    lost=truth.counts(y & ~x),
                    leave_one_day_out_range=[min(by), max(by)],
                )
            diff[label] = change
        scores[method]["changes"] = diff
    save(f"{pool}/subsets.json", scores)
    save(f"{pool}/domains.json", survey.descriptives())
    write(f"{pool}/days.tsv", daily)
    np.savez_compressed(
        OUT / pool / "hits.npz", **{k + "__" + v: x for k, row in hits.items() for v, x in row.items()}
    )
    rows = []
    for i, j in enumerate(survey.j):
        rows.append(
            dict(
                panel=survey.panels[i],
                uid=a.uid[j],
                vote=survey.codes[i],
                weight=survey.w[i],
                near=int(survey.proximity[i]),
                predicted="trill" if a.trill[j] else "chirp",
                rank=a.rank[j],
                mean_db=a.x[j, 12],
                peak_db=a.x[j, 11],
                **{"keep_" + m: int(q[j]) for m, q in masks.items()},
            )
        )
    write(f"{pool}/reviewed.tsv", rows)
    return scores


def main():
    values = {p: evaluate(p) for p in POOLS}
    accepted = [m for m in values[POOLS[0]] if all(v[m]["passes"] for v in values.values())]
    print("Workload + coverage + isolation on both:", accepted)
    rows = []
    for p, results in values.items():
        for m, v in results.items():
            t, e, d = v["reference"], v["retained"]["estimate"], v["vs_score"]
            rows.append(
                dict(
                    pool=p,
                    rule=m,
                    rows=t["n"],
                    seconds=round(t["seconds"], 3),
                    **{
                        x + "_" + k: n
                        for x in ("found", "matched", "joint", "typed", "time50")
                        for k, n in zip(["chirp", "trill"], t[x])
                    },
                    isolated=t["isolated"],
                    faint=t["faint"],
                    clear=e["rate"],
                    sampling_sd=e["sd"],
                    delta_clear_vs_score=d["rate"],
                    sd_delta=d["sd"],
                    saves_vs_C28=v["saved_vs_context"],
                    gate=int(v["passes"]),
                    gate_both=int(m in accepted),
                )
            )
    write("screen.tsv", rows)


if __name__ == "__main__":
    main()
