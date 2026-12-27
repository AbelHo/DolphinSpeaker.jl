"""Paired comparisons, timing controls and private exports. These diagnostics do not feed back into selection."""

import csv
import numpy as np

from corpus import ART, SUM, POOLS, SR, FILES, Corpus, load, arrays, tsv, save, OUT
from graph import DATE, KIND, REF, counts, FAINT, SOLO
from band_metrics import paired, input_data
from count_regions import assessment, burden
from regions import box


def full(t, j):
    n = (int(t.clock[t.offset[j + 1] - 1]) - int(t.clock[t.offset[j]])) // t.hop[j] + 1
    return box(t, int(j), 0, int(n), "whole", False)


def stats(a, b, previous, boot):
    left, right = a >= 0, b >= 0
    pos = left & ~right
    neg = right & ~left
    x = left.astype(int) - right
    days = np.bincount(DATE, weights=x, minlength=16)[8:16]
    drop = x.sum() - days
    lo, hi = np.quantile(boot @ days, [0.05, 0.95])
    return dict(
        gain_c=counts(pos)[0],
        gain_t=counts(pos)[1],
        loss_c=counts(neg)[0],
        loss_t=counts(neg)[1],
        delta=int(x.sum()),
        new_beyond_old_found=int((pos & ~previous).sum()),
        old_found_losses=int((neg & previous).sum()),
        faint_delta=int(x[FAINT].sum()),
        isolated_delta=int(x[SOLO].sum()),
        positive_dates=int((days > 0).sum()),
        negative_dates=int((days < 0).sum()),
        drop_min=int(drop.min()),
        drop_max=int(drop.max()),
        resample_p05=round(float(lo), 2),
        resample_p95=round(float(hi), 2),
    )


def emit(t, policy, regions, roots, folder):
    """Local-only hypotheses. No labels, detector word column or human judgments in these exports."""
    p = regions[:, 0].astype(int)
    group = roots[p]
    assert np.all(group >= 0)
    total = np.bincount(group)
    a = np.lexsort((p, regions[:, 1], t.file[p]))
    rows = []
    for n, k in enumerate(a):
        rows.append(
            dict(
                row=n + 1,
                recording=FILES[t.file[p[k]]],
                family=t.key(group[k]),
                track=t.key(p[k]),
                in_family=int(total[group[k]]),
                first_sample=int(regions[k, 1]),
                stop_sample=int(regions[k, 2]),
                start_s=round(regions[k, 1] / SR, 9),
                end_s=round(regions[k, 2] / SR, 9),
                low_hz=regions[k, 3],
                high_hz=regions[k, 4],
            )
        )
    tsv(folder / (policy + ".tsv"), rows)


def compare(p, q, boot):
    d = ART / p
    c = Corpus(p, with_physical=False)
    t, z = paired(input_data(p), input_data(q))
    own = load(d / "paired" / "owners.npz", ["aligned"])["aligned"]
    selected = load(d / "bands" / "selected.npz")
    olds = load(d / "regions" / "outputs.npz")
    fusion = load(d / "regions" / "order.npz")["representative"]
    old_found = load(OUT / p / "concrete.npz", ["old__R28__found"])["old__R28__found"] >= 0
    rows = []
    contrasts = []
    outcome = {}
    for label in ("switch28", "pair24", "pair28"):
        for method in ("whole", "pad", "partition", "islands", "uniform", "mirror", "trough", "trough_equal"):
            outcome[label + "_" + method] = olds[label + "__" + method]
    for method in ("combine", "strong", "same"):
        outcome[method] = z[selected["cut28__" + method], :7]
    # Also show the old detector and the fused whole-line order at precisely the same row count.
    for policy in ("pair28_islands", "combine", "pair28_partition", "pair24_islands", "switch28_islands"):
        n = len(outcome[policy])
        for method, order in (("old", c.order), ("fused", fusion)):
            key = method + "_" + str(n)
            if key not in outcome:
                outcome[key] = np.array([full(t, j) for j in np.sort(order[:n])])
    # Family mapping for reports. Different paired members of a family are still charged.
    hits = {}
    for name, v in outcome.items():
        stats_now, result = assessment(t, v)
        cost = burden(t, v)
        tracks = v[:, 0].astype(int)
        same_ear = name.startswith(("old_", "switch"))
        groups = tracks if same_ear else own[tracks]
        assert np.all(groups >= 0)
        cost["reporting_lines"] = cost.pop("parents")
        cost["parents"] = len(np.unique(groups))
        if name in ("switch28_islands", "pair28_islands", "combine", "pair28_partition"):
            emit(t, name, v, np.arange(len(t)) if same_ear else own, d / "exports")
        rows.append(dict(pool=p, policy=name, **cost, **stats_now))
        hits.update({name + "__" + k: u for k, u in result.items()})
    comparisons = []
    for method in ("combine", "pair28_islands", "pair28_partition", "pair24_islands", "switch28_islands"):
        n = len(outcome[method])
        controls = ["old_" + str(n), "fused_" + str(n), "switch28_whole", "switch28_trough"]
        if method.startswith("pair28") or method == "combine":
            controls += ["pair28_whole", "pair28_pad", "pair28_uniform", "pair28_trough"]
        if method == "combine":
            controls += ["pair28_islands", "strong", "same"]
        elif method == "pair24_islands":
            controls += ["pair24_whole", "pair24_uniform", "pair24_trough"]
        elif method == "switch28_islands":
            controls += ["switch28_uniform"]
        for old in controls:
            for mode in ("joint", "strict", "three", "half"):
                a, b = hits[method + "__" + mode], hits[old + "__" + mode]
                changes = stats(a, b, old_found, boot)
                contrasts.append(
                    dict(
                        pool=p,
                        policy=method,
                        baseline=old,
                        metric=mode,
                        delta_rows=len(outcome[method]) - len(outcome[old]),
                        **changes,
                    )
                )
                for r in np.flatnonzero((a >= 0) != (b >= 0)):
                    comparisons.append(
                        dict(
                            policy=method,
                            baseline=old,
                            metric=mode,
                            ref=int(r),
                            type=REF[r]["type"],
                            direction="added" if a[r] >= 0 else "lost",
                            previously_found=int(old_found[r]),
                            new_index=a[r],
                            old_index=b[r],
                        )
                    )
    dest = d / "comparisons"
    tsv(dest / "changes.tsv", comparisons)
    arrays(dest / "intervals.npz", **outcome)
    arrays(dest / "hits.npz", **hits)
    return rows, contrasts


def common():
    a, b = (load(ART / p / "comparisons" / "hits.npz") for p in POOLS)
    rows = []
    for method in ("combine", "pair28_islands", "switch28_whole", "switch28_islands"):
        for metric in ("joint", "strict", "three", "half"):
            key = method + "__" + metric
            x = a[key] >= 0
            y = b[key] >= 0
            for kind, m in (("chirp", ~KIND), ("trill", KIND)):
                rows.append(
                    dict(
                        policy=method,
                        metric=metric,
                        category=kind,
                        both=int((x & y & m).sum()),
                        only_main=int((x & ~y & m).sum()),
                        only_repeat=int((~x & y & m).sum()),
                        neither=int((~x & ~y & m).sum()),
                    )
                )
    return rows


def decision():
    gates = {}
    for name in ("neighbors", "allocation", "ranked", "paired"):
        with (SUM / (name + ".tsv")).open() as f:
            data = list(csv.DictReader(f, delimiter="\t"))
        met = [
            dict(pool=r["pool"], view=r["view"], method=r["method"], budget=r["budget"])
            for r in data
            if int(r["limit"]) and int(r["max_gate"])
        ]
        gates[name] = dict(rows=len(data), opportunity_margin=met)
    save(
        SUM / "decision.json",
        dict(
            tests=gates,
            learned_interval_model=False,
            independent_field_precision_measured=False,
            reach=dict(chirps=793, trills=228, parents=3450),
            event_minimum=dict(chirps=751, trills=217),
            development_archive="April",
        ),
    )


if __name__ == "__main__":
    boot = np.random.default_rng(20261227).multinomial(8, [0.125] * 8, size=5000)
    a, b = compare(*POOLS, boot), compare(*POOLS[::-1], boot)
    tsv(SUM / "actual.tsv", a[0] + b[0])
    tsv(SUM / "changes.tsv", a[1] + b[1])
    tsv(SUM / "overlap.tsv", common())
    decision()
