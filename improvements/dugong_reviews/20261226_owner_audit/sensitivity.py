"""Rating assumptions, sampling-frame overlap and historical clarity safeguard."""

from collections import Counter

import numpy as np

from estimates import Survey
from screen import Signals
from shared import AUD, LAB, OUT, POOLS, ci, counts, inventory, load, owner, read, save, table, write


def describe():
    h, notes = owner()
    rows = table(OUT / "panels.tsv")
    groups = {}
    for start, stop in [(0, 250), (250, 500), (500, 750), (750, 1009)]:
        r = rows[start:stop]
        groups[f"{start}-{stop - 1}"] = {
            k: counts(h[[int(v["panel"]) for v in r if v["role"] == k]])
            for k in ("sample", "marked", "scrambled")
        }
    return dict(
        blocks=groups,
        clicks=[i for i, n in enumerate(notes) if "click" in n.lower()],
        note_codes=dict(Counter(str(h[i]) for i, n in enumerate(notes) if n)),
    )


def analyze(p):
    a = Signals(p)
    data = Survey(a)
    masks = load(OUT / p / "transfer.npz")
    h, notes = owner()
    key = read(AUD / "private/key.json")
    sample = [r for r in key if r["name"] == p + "_broad" and r["source"] == "sample"]
    j = np.array([r["j"] for r in sample])
    panel = np.array([r["number"] for r in sample])
    w = np.array([1.0 / r["pi"] for r in sample])
    c = load(LAB / "rank" / p / "predictions.npz", ["keep_C_28"])["keep_C_28"]
    assert np.array_equal(c[j], [r["side"] != "new" for r in sample])
    assert np.array_equal(a.broad[j], [r["side"] != "lost" for r in sample])
    modes = {
        "C": h == "C",
        "CP": np.isin(h, ["C", "P"]),
        "CPU": np.isin(h, ["C", "P", "U"]),
        "C_notes": (h == "C") | np.array([n.strip().lower() in ("chirp", "trill") for n in notes]),
    }
    for name, sub in [("Codex", ""), ("Muse", "muse")]:
        original = read(AUD / sub / "judgments.json")["answers"]
        modes[name] = np.array([original[str(i)] == "C" for i in range(len(h))])
    vals = np.stack(list(modes.values()), axis=1).astype(float)
    files = sorted(inventory())
    seed = 942741 + sorted(read(AUD / "freeze.json")["comparisons"]).index(p + "_broad")
    rng = np.random.default_rng(seed)
    boot = rng.multinomial(len(files), np.full(len(files), 1 / len(files)), size=5000)
    mult = boot[:, np.searchsorted(files, a.rec[j])]
    r = read(OUT / "review.json")["comparisons"][p + "_broad"]
    raw_total = r["switch"]["estimates"]["C"]["rate"] * a.broad.sum()
    info = dict(
        direct_R28_clear_total=raw_total,
        perfect_retained_limit_at_80pct=raw_total / 0.80,
        needed_drops_perfect=a.broad.sum() - raw_total / 0.80,
        policies={},
    )
    direct = {}
    combined = {}
    for label, mask in dict(C28=c, R28=a.broad, R24=a.medium, **masks).items():
        use = mask[j]
        ww = w * use
        ratios = ww @ vals[panel] / ww.sum()
        draws = mult * ww
        reps = draws @ vals[panel] / draws.sum(1, keepdims=True)
        direct[label] = (ratios, reps)
        if label != "C28":
            assert np.all(mask <= a.broad)
            loc = mask[data.j]
            combined[label] = 0.5 + (data.w * loc) @ (vals[data.panels] - 0.5) / mask.sum()
        stats = dict(
            rows=mask.sum(),
            broad_draw_n=use.sum(),
            broad_weight=ww.sum(),
            perfect_clear_ceiling=min(1.0, raw_total / mask.sum()) if label != "C28" else None,
            ratings={},
        )
        for i, method in enumerate(modes):
            p0, bs = direct["C28"]
            stats["ratings"][method] = dict(
                direct_ratio=ratios[i],
                vs_context=ratios[i] - p0[i],
                interval=ci(reps[:, i]),
                change_90=ci(reps[:, i] - bs[:, i]),
                combined=None if label == "C28" else combined[label][i],
            )
        if label in ("C28", "R28"):
            orig = r["context" if label == "C28" else "switch"]["estimates"]["C"]
            assert np.isclose(orig["rate"], ratios[0])
            np.testing.assert_allclose(orig["recording90"], ci(reps[:, 0]))
        if label in masks:
            old = read(OUT / p / "transfer.json")[label]["review"]["estimate"]["rate"]
            assert np.isclose(combined[label][0], old)
        info["policies"][label] = stats
    for label, stats in info["policies"].items():
        new, bs = direct[label]
        for base in ("R28", "matched_" + label):
            if base not in direct:
                continue
            old, other = direct[base]
            stats["vs_" + base] = dict(ratio_change=new[0] - old[0], change_90=ci(bs[:, 0] - other[:, 0]))
    return info


if __name__ == "__main__":
    log = describe()
    rows = []
    for p in POOLS:
        log[p] = analyze(p)
        print(p, "point-estimate clear rows", round(log[p]["direct_R28_clear_total"], 1))
        for policy, q in log[p]["policies"].items():
            r = q["ratings"]
            row = dict(
                pool=p,
                policy=policy,
                n=q["rows"],
                broad_sample=q["broad_draw_n"],
                clear_direct=r["C"]["direct_ratio"],
                vs_C28=r["C"]["vs_context"],
                lower=r["C"]["change_90"][0],
                upper=r["C"]["change_90"][1],
                clear_combined=r["C"]["combined"],
                with_possible=r["CP"]["combined"],
                with_possible_unresolved=r["CPU"]["combined"],
                note_sensitivity=r["C_notes"]["combined"],
                codex_combined=r["Codex"]["combined"],
                muse_combined=r["Muse"]["combined"],
                best_if_only_nonclear_dropped=q["perfect_clear_ceiling"],
            )
            rows.append({k: "NA" if v is None else v for k, v in row.items()})
            if policy in ("score_other", "score_peak", "score", "R28"):
                print(
                    policy,
                    np.round(
                        [
                            100 * row[k]
                            for k in (
                                "clear_direct",
                                "vs_C28",
                                "lower",
                                "upper",
                                "clear_combined",
                                "with_possible",
                                "note_sensitivity",
                                "best_if_only_nonclear_dropped",
                            )
                        ],
                        2,
                    ),
                )
    write("sensitivity.tsv", rows)
    save("sensitivity.json", log)
