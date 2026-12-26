"""Effects on shared blind spots, same-date changes, masks and candidate attrition."""

import numpy as np

from graph import REF, FAINT, DURATION, FREQ, SOLO, KIND, DATE, GROUP, counts, scope
from tracks import FILES, Tracks, tsv, read_table, file_path
from lab import HERE, OUT, POOLS, read, save, load

SIGNALS = (
    "old__all",
    "old__size",
    "old__peak",
    "old__R28",
    "old_shift__all",
    "short__all",
    "short512__all",
    "short256__all",
    "long__all",
    "null__all",
    "shift__all",
    "short__S_cut",
    "short__S_size",
    "short__R28_size",
    "short__R28",
    "short__R28_neighborhood",
    "short512__R28_size",
    "short256__R28_size",
    "long__R28_size",
    "long__S_cut",
)
PAIRS = [
    ("short__all", "old__all"),
    ("short__all", "long__all"),
    ("short__all", "short512__all"),
    ("short__R28_size", "old__size"),
    ("short__R28_size", "long__R28_size"),
    ("short__S_cut", "old__cost_short"),
    ("short__S_cut", "long__S_cut"),
    ("short512__R28_size", "old__size"),
    ("short__R28", "old__R28"),
]


def no_center():
    loss = read_table(HERE / "baseline/ledger.tsv")
    keys = [
        {
            int(v["ref"])
            for v in loss
            if v["pool"] == p
            and v["queue"] == "all"
            and v["lines"] == "members"
            and v["loss30"] == "no_ridge"
            and not KIND[int(v["ref"])]
        }
        for p in POOLS
    ]
    common = np.isin(np.arange(len(REF)), sorted(keys[0] & keys[1]))
    assert int(common.sum()) == 28
    return common


def strata():
    sub = read_table(HERE / "baseline/references.tsv")
    assert [r["id"] for r in sub] == [r["id"] for r in REF]
    conditions = dict(
        all=np.ones(len(REF), bool),
        shared28=no_center(),
        faint=FAINT,
        not_faint=~FAINT,
        isolated=SOLO,
        above8k=FREQ.mean(1) >= 8000,
        below96ms=DURATION < 0.096,
        shortest=DURATION < 0.048,
    )
    for key in ("duration", "pitch", "noise"):
        v = np.array([r[key] for r in sub])
        for level in sorted(set(v)):
            conditions[key + "_" + level] = v == level
    for d in np.unique(DATE):
        conditions["day_" + str(d)] = DATE == d
    for h in sorted(set(GROUP)):
        conditions["held_" + h] = GROUP == h
    return conditions


def stats(p):
    root = OUT / p
    a = load(root / "assignments.npz")
    t = Tracks(p)
    es = {k: load(root / f"edges_{k}.npz") for k in ("real", "shift", "old_shift")}
    masks = load(root / "masks.npz")
    families = load(root / "families.npz")
    group = strata()
    details = []
    long = []
    summary = {}
    for key in SIGNALS:
        case, label = key.split("__")
        e = es[scope(case)]
        total = a[key + "__joint__available"]
        old = a["old__all__joint__available"]
        best = a[key + "__joint__edge"]
        added = total & ~old
        summary[key] = dict(
            available=counts(total),
            new=counts(added),
            shared28=int((total & group["shared28"]).sum()),
            shared28_strict=int((a[key + "__strict__available"] & group["shared28"]).sum()),
            new_three=counts(added & a[key + "__three__available"]),
            new_half=counts(added & a[key + "__half__available"]),
        )
        for name, stratum in group.items():
            for kind, where in [("chirp", ~KIND), ("trill", KIND)]:
                f = stratum & where
                if not f.any():
                    continue
                detail = dict(
                    pool=p,
                    case=case,
                    queue=label,
                    stratum=name,
                    type=kind,
                    n=int(f.sum()),
                    new_available_over_all_old=int((added & f).sum()),
                )
                for metric in ("joint", "strict", "observed", "three", "half", "whole"):
                    stem = key + "__" + metric
                    if stem + "__available" in a:
                        detail[metric + "_available"] = int((f & a[stem + "__available"]).sum())
                        detail[metric + "_assigned"] = int((f & (a[stem + "__edge"] >= 0)).sum())
                long.append(detail)
        if key not in (
            "short__all",
            "short512__all",
            "short256__all",
            "long__all",
            "null__all",
            "shift__all",
        ):
            continue
        ok = masks[key][e["line"]]
        # Record a geometric witness for every new edge (whether selected at assignment or not).
        for r in np.flatnonzero(~old):
            choices = np.flatnonzero(ok & (e["ref"] == r))
            k = -1
            if len(choices):
                k = max(choices, key=lambda x: (e["fraction"][x], e["time_iou"][x], e["band_iou"][x]))
            j = e["line"][k] if k >= 0 else -1
            owner = families[case][j] if k >= 0 else -1
            row = dict(
                pool=p,
                ref=r,
                reference=REF[r]["id"],
                type=REF[r]["type"],
                case=case,
                shared28=int(group["shared28"][r]),
                duration_ms=round(DURATION[r] * 1000, 2),
                faint=int(FAINT[r]),
                isolated=int(SOLO[r]),
                possible=int(total[r]),
                assigned=int(best[r] >= 0),
                compatible_fragments=len(choices),
                line=t.key(j) if j >= 0 else "-",
                family=t.key(owner) if owner >= 0 else "-",
                witness_piece=e["piece"][k] if k >= 0 else -1,
                time_iou=e["time_iou"][k] if k >= 0 else 0.0,
                band_iou=e["band_iou"][k] if k >= 0 else 0.0,
                centers=e["observed"][k] if k >= 0 else 0,
                observed_share=e["fraction"][k] if k >= 0 else 0.0,
                passes_transfer=int(a[case + "__S_cut__joint__available"][r]),
                retained_R28_size=int(a[case + "__R28_size__joint__available"][r]),
            )
            details.append(row)
    save(root / "recovery.json", summary)
    tsv(root / "new_support.tsv", details)
    tsv(root / "strata.tsv", long)
    return a


def contrasts(p, a):
    rng = np.random.default_rng(261226)
    days = np.arange(8, 16)
    draw = rng.multinomial(8, np.ones(8) / 8, 5000)
    out = []
    changes = []
    fixed = load(OUT / p / "concrete.npz")
    for system, data in [("opportunity", a), ("emitted", fixed)]:
        for first, second in PAIRS:
            if system == "emitted" and second == "old__cost_short":
                second = "cost__short_S_cut"
            for metric in ("joint", "strict"):
                left = first + "__" + metric + ("__edge" if system == "opportunity" else "")
                right = second + "__" + metric + ("__edge" if system == "opportunity" else "")
                if left not in data or right not in data:
                    continue
                x, y = data[left] >= 0, data[right] >= 0
                # Full-list assignments are held fixed. These are count differences per resampled 8 days.
                for name, select in [("both", np.ones(len(REF), bool)), ("chirp", ~KIND), ("trill", KIND)]:
                    delta = (x & select).astype(int) - (y & select).astype(int)
                    byday = np.array([int(delta[DATE == d].sum()) for d in days])
                    lo, hi = np.quantile(draw @ byday, [0.05, 0.95])
                    out.append(
                        dict(
                            pool=p,
                            measure=system,
                            new=first,
                            old=second,
                            metric=metric,
                            type=name,
                            gained=int((delta == 1).sum()),
                            lost=int((delta == -1).sum()),
                            net=int(delta.sum()),
                            without_day_min=int(delta.sum() - byday.max()),
                            without_day_max=int(delta.sum() - byday.min()),
                            day90_low=lo,
                            day90_high=hi,
                            **{f"day{d}": v for d, v in zip(days, byday)},
                        )
                    )
                for i in np.flatnonzero(x ^ y):
                    changes.append(
                        dict(
                            pool=p,
                            measure=system,
                            new=first,
                            old=second,
                            metric=metric,
                            ref=i,
                            id=REF[i]["id"],
                            type=REF[i]["type"],
                            direction="added" if x[i] else "removed",
                        )
                    )
    tsv(OUT / p / "exchanges.tsv", changes)
    return out


def timing():
    runs = [read(file_path(i).with_suffix(".json")) for i in range(len(FILES))]
    stats = []
    for cond in ("real", "null"):
        for mode in ("short256", "short512", "long64", "long192"):
            entries = [r["measures"][cond + "_" + mode] for r in runs]
            for p in POOLS:
                stats.append(
                    dict(
                        pool=p,
                        condition=cond,
                        view=mode,
                        files=len(entries),
                        cnn_cells=sum(v["cnn_cells_per_ear"] for v in entries),
                        seconds_both_models=sum(v["seconds"] for v in entries),
                        **{
                            k: sum(v[p][k] for v in entries) for k in ("events", "retained", "observations")
                        },
                    )
                )
    assert len({r["cnn_cells"] for r in stats}) == 1
    tsv(OUT / "time.tsv", stats)


if __name__ == "__main__":
    timing()
    results = {p: stats(p) for p in POOLS}
    tsv(OUT / "changes.tsv", [row for p in POOLS for row in contrasts(p, results[p])])
    rows = []
    for i in np.flatnonzero(no_center()):
        r = dict(ref=i, id=REF[i]["id"], duration_ms=round(DURATION[i] * 1000, 3), faint=int(FAINT[i]))
        for p in POOLS:
            for name in (
                "short__all",
                "short256__all",
                "short512__all",
                "long__all",
                "null__all",
                "shift__all",
                "short__S_cut",
                "short__R28_neighborhood",
                "short__R28_size",
            ):
                r[p + "__" + name] = int(results[p][name + "__joint__available"][i])
        rows.append(r)
    tsv(OUT / "shared28.tsv", rows)
