"""Read fixed masked prediction scores and evaluate paired probes and natural panels separately."""

import numpy as np
from scipy.stats import rankdata

from coherence import auc_ordering
from estimates import Survey
from screen import Signals
from shared import HERE, LAB, OUT, POOLS, ci, load, read, save, sha, write

CUES = ("moving", "constant", "displaced", "peak", "band")


def auc(x, y):
    n, m = len(x), len(y)
    ranks = rankdata(np.r_[x, y])[:n]
    return float((ranks.sum() - n * (n + 1) / 2) / (n * m))


def paired(scores, width):
    meta = read(LAB / "injections/stimuli.json")
    pair = np.array(
        [[[scores[f"pair_{i:03}_{j}"][name] for name in CUES] for j in range(3)] for i in range(len(meta))]
    )
    strata = dict(
        all=np.ones(len(meta), bool),
        deep_fade=np.array([r["fade_db"] >= 20 for r in meta]),
        low_level=np.array([r["energy_db_per_hann"] < 9.5 for r in meta]),
    )
    for bed in sorted({r["bed"] for r in meta}):
        strata[bed] = np.array([r["bed"] == bed for r in meta])
    out = []
    for s, mask in strata.items():
        z = pair[mask]
        # Same pair resampling for all cues and arms.
        boot = np.random.default_rng(21546).integers(0, len(z), size=(5000, len(z)))
        for label, i, j, fn in [
            ("fade_stop", 0, 1, np.min),
            ("fade_bed", 0, 2, np.mean),
            ("stop_bed", 1, 2, np.mean),
        ]:
            a = fn(z[:, i], axis=-1)
            b = fn(z[:, j], axis=-1)
            good = (a > b) + 0.5 * (a == b)
            for k, method in enumerate(CUES):
                lo, hi = ci(good[:, k][boot].mean(1))
                out.append(
                    dict(
                        ms=width,
                        group=s,
                        contrast=label,
                        n=len(z),
                        cue=method,
                        auc=auc(a[:, k], b[:, k]),
                        paired=good[:, k].mean(),
                        paired_lower=lo,
                        paired_upper=hi,
                    )
                )
    return out


def natural(scores, width, model):
    survey = Survey(model)
    indices = survey.j
    files, ix = np.unique(model.rec[indices], return_inverse=True)
    boot = np.random.default_rng(341200).multinomial(
        len(files), np.full(len(files), 1 / len(files)), size=5000
    )
    extra = model.extra[indices]
    trill = extra & model.trill[indices]
    groups = dict(
        extra=extra,
        trill=trill,
        trill_away=trill & ~survey.proximity,
        chirp=extra & ~trill,
        head=model.head[indices],
    )
    out = []
    for key, mask in groups.items():
        y, w = survey.y[mask], survey.w[mask]
        for agg in ["mean", "center"]:
            aucs, reps = {}, {}
            for name in CUES:
                value = np.stack([scores[f"panel_{panel:04}"][name] for panel in survey.panels[mask]])
                x = value.mean(axis=1) if agg == "mean" else value[:, value.shape[1] // 2]
                aucs[name], reps[name] = auc_ordering(y, w, x, boot[:, ix[mask]])
            entry = dict(
                pool=model.pool, ms=width, group=key, aggregate=agg, n=len(y), clear=y.sum(), **aucs
            )
            for other in ("peak", "constant", "displaced"):
                delta = reps["moving"] - reps[other]
                keep = np.isfinite(delta)
                lo, hi = ci(delta[keep])
                entry[other + "_delta"] = aucs["moving"] - aucs[other]
                entry[other + "_lower"] = lo
                entry[other + "_upper"] = hi
                entry[other + "_draws"] = keep.sum()
            out.append(entry)
    return out


def main(tag):
    design = "MASKED_TEST.md" if tag == "masked" else "BACKGROUND.md"
    path = OUT / (tag + "_scores.npz")
    receipt = read(OUT / (tag + "_receipt.json"))
    assert sha(path) == receipt["scores"] and sha(HERE / design) == receipt["design"]
    z = load(path)
    assert len(set(z["keys"])) == 2085
    cases, real = [], []
    models = [Signals(p) for p in POOLS]
    for ms, values in zip(z["width_ms"], z["measures"]):
        scores = {k: dict(zip(z["channels"], v.T)) for k, v in zip(z["keys"], values)}
        cases.extend(paired(scores, ms))
        for m in models:
            real.extend(natural(scores, ms, m))
    write(tag + "_pairs.tsv", cases)
    write(tag + "_natural.tsv", real)
    primary = {
        m.pool: next(
            row
            for row in real
            if row["pool"] == m.pool
            and row["group"] == "trill"
            and row["ms"] == 32
            and row["aggregate"] == "mean"
        )
        for m in models
    }
    save(
        tag + ".json",
        dict(
            primary=primary,
            passes_point_comparison=all(
                v["moving"] > max(v["peak"], v["constant"]) for v in primary.values()
            ),
        ),
    )
    for r in cases:
        if r["ms"] == 32 and r["group"] == "all" and r["contrast"] != "stop_bed":
            print(r["contrast"], r["cue"], round(r["auc"], 3), round(r["paired"], 3))
    for r in real:
        if r["group"] in ("trill", "trill_away", "extra") and r["aggregate"] == "mean":
            print(r["pool"], r["ms"], r["group"], np.round([r[k] for k in CUES], 3))


if __name__ == "__main__":
    for tag in ["masked", "corrected"]:
        print(tag)
        main(tag)
