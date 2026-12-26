"""Validate and analyze the completed overlay without changing the original viewer or votes."""

from collections import Counter, defaultdict

import numpy as np

from shared import (
    AUD,
    BASE,
    CODES,
    HASH,
    SHEETS,
    ci,
    counts,
    inventory,
    load,
    owner,
    read,
    save,
    sha,
    table,
    write,
)


def frozen():
    sheets = read(AUD / "sheets.json")
    assert sha(AUD / "sheets.json") == SHEETS and len(sheets["images"]) == 41
    for name, h in sheets["images"].items():
        assert sha(AUD / name) == h
    assert sha(AUD / "draw.json") == sheets["draw"]
    draw = read(AUD / "draw.json")
    assert draw["unique_panels"] == 1009 and draw["panel_appearances"] == 1040
    for k, name in dict(
        freeze="freeze.json",
        key="private/key.json",
        panels="private/panels.json",
        frame="private/frame.tsv.gz",
    ).items():
        assert sha(AUD / name) == draw[k]
    spec = read(AUD / "freeze.json")
    assert sha(AUD / "members.npz") == spec["members"]
    for name, h in spec["sources"].items():
        assert sha(BASE / name) == h
    prior = []
    for rel in ("", "muse"):
        j = read(AUD / rel / "judgments.json")
        assert j["sheets"] == SHEETS and j["raw"] == sha(AUD / rel / "reading.txt")
        prior.append(np.array([j["answers"][str(i)] for i in range(1009)]))
    key = read(AUD / "private/key.json")
    frame = table(AUD / "private/frame.tsv.gz")
    members = load(AUD / "members.npz")
    for name, sizes in spec["comparisons"].items():
        pop = [r for r in frame if r["name"] == name]
        taken = [r for r in key if r["name"] == name]
        assert len({r["number"] for r in taken}) == 260
        assert Counter(r["source"] for r in taken) == dict(sample=200, marked=25, scrambled=35)
        for label, skip, diff in [("candidate", "lost", "added"), ("incumbent", "new", "removed")]:
            uids = {r["uid"] for r in pop if r["side"] != skip}
            assert uids == set(members[name + "_" + label]) and len(uids) == sizes["shared"] + sizes[diff]
        selected = {r["uid"]: r for r in pop if int(r["selected"])}
        assert len(selected) == 200
        for item in taken:
            if item["source"] == "sample":
                assert all(
                    selected[item["uid"]][k] == str(v)
                    for k, v in item.items()
                    if k in selected[item["uid"]]
                )
    return prior, key, spec["comparisons"]


def by_vote(codes, a, b, ids):
    y, x, z = codes[ids], a[ids], b[ids]
    groups = {
        "all": np.ones(len(ids), bool),
        "two_clear": (x == "C") & (z == "C"),
        "one_clear": (x == "C") ^ (z == "C"),
        "neither_clear": (x != "C") & (z != "C"),
        "both_possible": (x == "P") & (z == "P"),
        "both_no": (x == "N") & (z == "N"),
    }
    result = {k: counts(y[v]) for k, v in groups.items()}
    result["by_pair"] = {u + v: counts(y[(x == u) & (z == v)]) for u, v in sorted(set(zip(x, z)))}
    for name, reader in [("codex", x), ("muse", z)]:
        result[name] = {c: counts(y[reader == c]) for c in CODES}
    return result


def sampling_sd(items, values, coeff):
    """Design-based SD for contrasts with known queue sizes. No replacement in each cell."""
    cells = defaultdict(list)
    for i, v in enumerate(items):
        cells[v["stratum"]].append(i)
    var = upper = 0.0
    singletons = 0
    for ix in cells.values():
        r = items[ix[0]]
        N, n = r["N"], r["n"]
        assert n == len(ix) and r["pi"] == n / N and np.all(coeff[ix] == coeff[ix[0]])
        if N == n or coeff[ix[0]] == 0:
            continue
        # Exact maximum binary finite-population variance, denominator N-1.
        high = (N // 2) * ((N + 1) // 2) / (N * (N - 1))
        mult = coeff[ix[0]] ** 2 * N**2 * (1 - n / N) / n
        upper += mult * high
        var += mult * (values[ix].var(ddof=1) if n > 1 else high)
        singletons += int(n == 1)
    return dict(sd=np.sqrt(var), worst_sd=np.sqrt(upper), noncensus_singletons=singletons)


def compare(items, spec, seed, codes, conflicts):
    ids = np.array([r["number"] for r in items])
    arm = np.array([r["side"] for r in items])
    w = np.array([1 / r["pi"] for r in items])
    files = sorted(inventory())
    assert len(files) == 150
    draws = np.random.default_rng(seed).multinomial(
        len(files), np.full(len(files), 1 / len(files)), size=5000
    )
    mult = draws[:, np.searchsorted(files, [v["recording"] for v in items])]
    y = codes[ids]
    views = {k: (y == k) for k in CODES}
    views.update(
        CP=np.isin(y, list("CP")), CPU=np.isin(y, list("CPU")), C_notes=(y == "C") | np.isin(ids, conflicts)
    )
    measures = np.stack(list(views.values()), axis=1).astype(float)
    result = {}
    coefs, boot = {}, {}
    for label, excluded, diff in [("switch", "lost", "added"), ("context", "new", "removed")]:
        size = spec["shared"] + spec[diff]
        use = arm != excluded
        coefs[label] = use / size
        ww = w * use
        assert np.isclose(ww.sum(), size)
        b = mult * ww
        boot[label] = b @ measures / b.sum(1, keepdims=True)
        result[label] = dict(
            population=size,
            read=use.sum(),
            kish=size**2 / (ww @ ww),
            files=len(set(r["recording"] for r in items if r["side"] != excluded)),
        )
    coefs["change"] = coefs["switch"] - coefs["context"]
    boot["change"] = boot["switch"] - boot["context"]
    result["change"] = {}
    for label, coeff in coefs.items():
        result[label]["estimates"] = {
            k: dict(
                rate=(w * coeff) @ v,
                recording90=ci(boot[label][:, j]),
                sampling=sampling_sd(items, v, coeff),
            )
            for j, (k, v) in enumerate(views.items())
        }
    for k in ("new", "lost", "shared"):
        m = arm == k
        result[k] = dict(
            population=round(w[m].sum()),
            read=int(m.sum()),
            counts=counts(y[m]),
            rates={z: np.average(v[m], weights=w[m]) for z, v in views.items()},
        )
    result["net_clear_rows"] = (
        result["new"]["rates"]["C"] * spec["added"] - result["lost"]["rates"]["C"] * spec["removed"]
    )
    return result


def main():
    h, notes = owner()
    (a, b), key, spec = frozen()
    panels = table(AUD / "comparison/panels.tsv")
    assert (
        sha(AUD / "comparison/panels.tsv")
        == "c8ab5fab2428dd21d1a953439c3659a903b93409c122c7721d6fbe76555185d9"
    )
    used = defaultdict(list)
    for row in key:
        used[row["number"]].append(row)
    assert sorted(used) == list(range(len(h)))
    categories = []
    rows = []
    changed = []
    conflicts = [i for i, n in enumerate(notes) if h[i] == "N" and n.lower().strip() in ("chirp", "trill")]
    for i, r in enumerate(panels):
        assert int(r["Panel"]) == i
        (src,) = set(m["source"] for m in used[i])
        categories.append(src)
        if (
            src == "sample"
            and (a[i] == "C") ^ (b[i] == "C")
            and any(m["side"] != "shared" for m in used[i])
        ):
            changed.append(i)
        rows.append(
            dict(
                panel=i,
                role=src,
                owner=h[i],
                codex=a[i],
                muse=b[i],
                note=notes[i].strip(),
                code_note_check=int(i in conflicts),
                changed_split=int(i in changed),
                recording=r["Recording"],
                start=r["Start (s)"],
                end=r["End (s)"],
                hz=r["Median Hz"],
                previous_bout_note=r["Later human note"],
                membership=r["List membership"],
                inclusion=r["Inclusion probabilities"],
            )
        )
    assert len(changed) == 90 and len(rows) == 1009
    write("panels.tsv", rows)
    write("changed90.tsv", [rows[i] for i in changed])
    idx = {k: np.flatnonzero(np.array(categories) == k) for k in ("sample", "marked", "scrambled")}
    idx.update(
        total=np.arange(len(h)),
        changed_split=np.array(changed),
        previous_bout=np.array([i for i, v in enumerate(rows) if v["previous_bout_note"] != "-"]),
    )
    results = dict(
        export_sha256=HASH,
        sheets=SHEETS,
        note_count=sum(bool(n) for n in notes),
        conflicting=conflicts,
        membership_count=len(key),
        groups={k: by_vote(h, a, b, ii) for k, ii in idx.items()},
        comparisons={},
    )
    for j, name in enumerate(sorted(spec)):
        sample = [v for v in key if v["name"] == name and v["source"] == "sample"]
        q = compare(sample, spec[name], 940741 + 2000 + j, h, conflicts)
        results["comparisons"][name] = q
        c = [q[k]["estimates"]["C"] for k in ("switch", "context", "change")]
        print(
            name,
            "clear",
            np.round([m["rate"] * 100 for m in c], 2),
            "delta90 pp",
            np.round(np.array(c[2]["recording90"]) * 100, 2),
            "R90",
            np.round(np.array(c[0]["recording90"]) * 100, 2),
            "design sd pp",
            np.round([m["sampling"]["sd"] * 100 for m in c], 2),
        )
    print("Earlier bout", results["groups"]["previous_bout"]["all"])
    save("review.json", results)


if __name__ == "__main__":
    main()
