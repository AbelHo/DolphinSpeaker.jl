"""Local phase curvature and exact amplitude controls on archived demodulated signals."""

import numpy as np

from capacity import projections
from estimates import Survey
from screen import Signals
from shared import OUT, POOLS, ci, load, save, write


def triple(phase, power, lag):
    if len(phase) <= 2 * lag:
        return (0.0, 0.0, 0.0)
    phi = phase[: -2 * lag] + phase[2 * lag :] - 2 * phase[lag:-lag]
    mass = np.cbrt(power[: -2 * lag] * power[2 * lag :] * power[lag:-lag])
    coh = np.cos(phi)
    return (float(coh.mean()), float((mass * coh).mean()), float(mass.mean()))


def scalar(energy, rng):
    snr, _, fraction, phase = energy.astype(float).T
    power = np.minimum(100.0, 10 ** (snr / 10) * fraction)
    random = rng.uniform(-np.pi, np.pi, len(phase))
    # Check offset invariance on each path, including a severe half-bin error.
    drift = 0.39 + 2 * np.pi * 23.4375 * np.arange(len(phase)) * 256 / 48000
    plain, weighted, mass = triple(phase, power, 4)
    assert np.allclose(triple(phase + drift, power, 4), (plain, weighted, mass), atol=1e-10, rtol=1e-10)
    shuffle, shuf_weight, _ = triple(random, power, 4)
    long, long_w, long_m = triple(phase, power, 8)
    return dict(
        phase=plain,
        phase_power=weighted,
        mass=mass,
        random_phase=shuffle,
        random_power=shuf_weight,
        lag8=long,
        lag8_power=long_w,
        lag8_mass=long_m,
        mean_snr=snr.mean(),
        fraction=fraction.mean(),
    )


def auc_ordering(y, w, x, boot):
    """Case-control weighted AUC. Same resampled recordings and labels across scores."""
    pos, neg = x[y], x[~y]
    if not len(pos) or not len(neg):
        return np.nan, np.full(len(boot), np.nan)
    wins = (pos[:, None] > neg) + 0.5 * (pos[:, None] == neg)
    a, b = w[y], w[~y]
    aw, bw = boot[:, y] * a, boot[:, ~y] * b
    numerator = ((aw @ wins) * bw).sum(1)
    denominator = aw.sum(1) * bw.sum(1)
    reps = np.divide(numerator, denominator, out=np.full(len(boot), np.nan), where=denominator > 0)
    return float((a @ wins @ b) / (a.sum() * b.sum())), reps


def audit(a):
    rng = np.random.default_rng(26122026)
    energy = projections(a.pool, a)
    fixed = load(OUT / a.pool / "cues.npz")
    # Compute the scoring functions for every extra parent before loading judgments.
    rows = []
    for j in np.flatnonzero(a.extra):
        rows.append(
            dict(
                j=j,
                frames=len(energy[j]),
                score=-int(a.rank[j]),
                mean_db=a.x[j, 12],
                peak_db=a.x[j, 11],
                replication=-min(fixed["other"][j], 1e6),
                steady=a.x[j, 22],
                **scalar(energy[j], rng),
            )
        )
    write(a.pool + "/coherence.tsv", rows)
    scores = {k: np.zeros(len(a.uid)) for k in rows[0] if k not in ("j", "frames")}
    for row in rows:
        for k in scores:
            scores[k][row["j"]] = row[k]
    data = Survey(a)
    selected = data.j
    source = a.rec[selected]
    recordings = np.unique(source[a.extra[selected]])
    group = {s: i for i, s in enumerate(recordings)}
    block = np.array([group.get(s, 0) for s in source])
    boot = np.random.default_rng(341200).multinomial(
        len(recordings), np.full(len(recordings), 1 / len(recordings)), size=5000
    )
    measures = {}
    for key, mask in [
        ("extra", a.extra[selected]),
        ("trill", a.extra[selected] & a.trill[selected]),
        ("chirp", a.extra[selected] & ~a.trill[selected]),
        ("away", a.extra[selected] & ~data.proximity),
        ("trill_away", a.extra[selected] & a.trill[selected] & ~data.proximity),
        ("weaker_away", a.extra[selected] & ~data.proximity & (a.x[selected, 12] < 10)),
    ]:
        for contrast in ["all", "C_N"]:
            use = mask if contrast == "all" else mask & np.isin(data.codes, ["C", "N"])
            y = data.y[use]
            w = data.w[use]
            if not y.any() or y.all():
                continue
            point, reps = {}, {}
            for k, values in scores.items():
                point[k], reps[k] = auc_ordering(y, w, values[selected[use]], boot[:, block[use]])
            comparison = {}
            for left, right in [
                ("phase_power", "mass"),
                ("lag8_power", "lag8_mass"),
                ("phase", "random_phase"),
                ("phase_power", "random_power"),
                ("mass", "mean_db"),
                ("phase_power", "score"),
            ]:
                diff = reps[left] - reps[right]
                complete = np.isfinite(diff)
                comparison[left + "_vs_" + right] = dict(
                    delta=point[left] - point[right],
                    recording90=ci(diff[complete]),
                    complete_draws=complete.sum(),
                )
            measures[key + "_" + contrast] = dict(
                n=int(use.sum()),
                clear=int(y.sum()),
                recordings=len(set(source[use])),
                short=int(sum(len(energy[j]) <= 8 for j in selected[use])),
                auc=point,
                changes=comparison,
            )
            if contrast == "all":
                print(
                    a.pool,
                    key,
                    len(y),
                    int(y.sum()),
                    np.round(
                        [
                            point[k]
                            for k in (
                                "score",
                                "mean_db",
                                "peak_db",
                                "mass",
                                "phase",
                                "phase_power",
                                "random_phase",
                                "steady",
                            )
                        ],
                        3,
                    ),
                    np.round(comparison["phase_power_vs_mass"]["recording90"], 3),
                )
    save(a.pool + "/coherence.json", measures)


if __name__ == "__main__":
    for pool in POOLS:
        audit(Signals(pool))
