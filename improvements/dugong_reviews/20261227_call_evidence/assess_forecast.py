"""Evaluate the two-sided predictor with known gap boundaries. Keep diagnostic sites distinct."""

import numpy as np
from corpus import ART, SUM, OLD, POOLS, load, tsv, read
from assess_gaps import auc, competition
from forecast import MEASURES
from look_across import VIEWS, PATHS, TREAT


def trials():
    z = load(ART / "forecast_synthetic.npz")
    meta = read(OLD / "injections" / "stimuli.json")
    v = z["raw"]
    assert v.shape == (400, 3, 5, 5, 4)
    level = np.array([r["energy_db_per_hann"] for r in meta])
    duration = np.array([r["gap"] for r in meta])
    masks = {
        "all": np.ones(400, bool),
        "weak": level < 9.5,
        "strong": level >= 9.5,
        "brief": duration < 0.12,
        "long": duration >= 0.12,
    }
    out = []
    for i, width in enumerate(VIEWS):
        for j, path in enumerate(PATHS):
            for k, stat in enumerate(MEASURES):
                for ref in ("stop", "fixed_stop", "inversion", "hole"):
                    if ref != "stop" and (
                        path not in ("periodic", "oracle") or stat not in ("block", "coherent")
                    ):
                        continue
                    for key, sel in (
                        masks.items() if ref == "stop" and width == "guard" else [("all", masks["all"])]
                    ):
                        a = v[sel, i, 0, j, k]
                        b = v[sel, i, TREAT.index(ref), j, k]
                        diff = a - b
                        out.append(
                            dict(
                                width=width,
                                path=path,
                                measure=stat,
                                comparison=ref,
                                condition=key,
                                n=len(a),
                                wins=int((diff > 0).sum()),
                                ties=int((diff == 0).sum()),
                                paired=round(float(np.mean(diff > 0) + 0.5 * np.mean(diff == 0)), 5),
                                auc=round(float(auc(a, b)), 5),
                                median_difference=round(float(np.median(diff)), 5),
                                median_hz_error=round(float(np.median(z["pitch_error"][sel, 0, j])), 3),
                            )
                        )
    return out


def field():
    z = load(ART / "forecast_natural.npz")
    x = z["raw"]
    left, right, file, start, stop, hz = z["ids"].T
    assert (left != right).sum() == 43 and (left == right).sum() == 114
    condition = dict(gap=left != right, mark=left == right)
    for p in POOLS:
        import csv

        with (ART / p / "gaps.tsv").open() as f:
            joined = {(int(r["left"]), int(r["right"])) for r in csv.DictReader(f, delimiter="\t")}
        linked = np.array([(i, j) in joined for i, j in zip(left, right)])
        condition[p] = linked
        condition["rest_" + p] = (left != right) & ~linked
    rows = []
    for i, width in enumerate(VIEWS):
        for j, path in enumerate(PATHS[:-1]):
            for k, measure in enumerate(MEASURES):
                score = x[:, i, :100, j, k]
                ranks = competition(score)
                for case, subset in condition.items():
                    if case not in ("gap", "mark") and (path != "periodic" or width != "guard"):
                        continue
                    high = (ranks <= 5) & subset
                    rows.append(
                        dict(
                            width=width,
                            path=path,
                            measure=measure,
                            condition=case,
                            n=int(subset.sum()),
                            high=int(high.sum()),
                            files_high=len(np.unique(file[high])),
                            median_rank=float(np.median(ranks[subset])),
                            median_score=round(float(np.median(score[subset, 0])), 5),
                        )
                    )
    return rows


if __name__ == "__main__":
    a, b = trials(), field()
    tsv(SUM / "prediction_controls.tsv", a)
    tsv(SUM / "prediction_natural.tsv", b)
    for r in a:
        if (
            r["condition"] == "all"
            and r["comparison"] == "stop"
            and r["measure"] in ("block", "coherent")
            and r["width"] == "guard"
        ):
            print(r["measure"], r["path"], r["median_hz_error"], r["wins"], r["auc"])
    for r in b:
        if r["width"] == "guard" and r["measure"] == "block":
            print(r["path"], r["condition"], r["high"], "/", r["n"], r["median_rank"])
