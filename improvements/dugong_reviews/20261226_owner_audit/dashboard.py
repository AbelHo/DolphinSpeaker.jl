"""Build an offline companion to the frozen comparison. No browser state or images are read."""

import json
from shared import CODES, HERE, LAB, OUT, POOLS, read, table


def content():
    review = read(OUT / "review.json")
    modes = ("C", "CP")
    direct = {}
    policies = {}
    labels = dict(
        R1233="Switch · 1,233",
        R28="Switch · 28/h",
        score="Reduced score only",
        score_peak="Score + peak strength",
        score_other="Score + replication",
    )
    for p in POOLS:
        direct[p] = {}
        for name in ("short", "broad"):
            source = review["comparisons"][p + "_" + name]
            direct[p][name] = {
                arm: {k: source[arm]["estimates"][k] for k in modes}
                for arm in ("switch", "context", "change")
            }
        policies[p] = []
        old = read(LAB / "routing" / p / "summary.json")
        current = read(OUT / p / "transfer.json")
        sensitivity = read(OUT / "sensitivity.json")[p]["policies"]
        for k, label in labels.items():
            if k.startswith("R"):
                q = old["R_" + k[1:]]
                count, sec = q["alerts"], q["listening_seconds"]
            else:
                q = current[k]["stats"]
                count, sec = q["n"], q["seconds"]
            if k == "R1233":
                ratings = {key: direct[p]["short"]["switch"][key]["rate"] for key in modes}
            else:
                ratings = {key: sensitivity[k]["ratings"][key]["combined"] for key in modes}
            policies[p].append(
                dict(
                    label=label,
                    n=count,
                    sec=sec,
                    rates=ratings,
                    **{v: q[v] for v in ("found", "matched", "joint")},
                )
            )
        fusion = read(OUT / "fusion.json")["fused"]
        z = fusion["summary"]
        policies[p].append(
            dict(
                label="Both detectors · paired",
                n=z["n"],
                sec=z["seconds"],
                rates=dict(C=fusion["vote"]["rate"], CP=fusion["vote"]["plus_possible"]),
                **{v: z[v] for v in ("found", "matched", "joint")},
            )
        )
    rows = table(OUT / "panels.tsv")
    for p in POOLS:
        for row in table(OUT / p / "reviewed.tsv"):
            item = rows[int(row["panel"])]
            item["switch"] = "Head" if row["keep_R1233"] == "1" else "Extra"
            item["predicted"] = row["predicted"]
    return dict(panels=rows, codes=CODES, direct=direct, policies=policies)


if __name__ == "__main__":
    template = (HERE / "dashboard.html.in").read_text()
    data = json.dumps(content(), ensure_ascii=False, separators=(",", ":"), allow_nan=False)
    (OUT / "index.html").write_text(template.replace("REVIEW_DATA", data.replace("<", "\\u003c")))
