#!/usr/bin/env python3
"""Parse Eszter's labels (spec section 5) into a mapping table and a segment table.

    python3 -I eszter.py mapping    # rules -> data/eszter_label_mapping.csv (for lead1 to approve; refuses to overwrite)
    python3 -I eszter.py segments   # approved mapping + labels -> data/eszter_segments.csv
    python3 -I eszter.py evaluate   # gauge (stage 2) -> data/eszter_eval.csv, data/eszter_cross_animal.csv

The mapping table has one row per distinct raw label (exact string, whitespace kept) and is the only source the
segment step uses, so hand edits made during approval are honoured. A label missing from the mapping is an error.

Input: D/manual/manual_eszter_251006.txt_edited.txt (Audacity spectral labels: a "start end label" line followed by
a "\\ low_hz high_hz" line; -1 = no frequency). It is already on the audio time base (+5.298 s).
"""
import csv, os, re, sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (ESZTER_CERTAINTY, ESZTER_RECALL_TYPES, ESZTER_SPLIT_TYPES, data_path,  # noqa: E402
                    device_group, device_subgroup, load_config, ordered_runs, out_dir, paths, read_detection_times)

EVAL_DEFAULTS = {"margins_s": [0.25, 0.5, 1.0], "min_clicks": 3}

MAP_COLS = ["raw_label", "count", "animal", "type", "subtype", "certainty", "device", "overlay_marked", "is_note",
            "note"]
SEG_COLS = ["seg_id", "start", "end", "dur", "low_hz", "high_hz", "raw_label", "animal", "type", "subtype",
            "certainty", "device", "overlay_marked", "is_note"]

NOTE_LABELS = {"acoustic in", "adjusting the acoustic device - dolphins are out of view", "device in", "recall",
               "recall for the dolphins", "toys in"}


def read_labels(path):
    """Return [(start, end, raw_label, low_hz, high_hz)] in file order."""
    out = []
    with open(path, newline="") as f:
        lines = [l.rstrip("\r\n") for l in f]
    i = 0
    while i < len(lines):
        parts = lines[i].split("\t")
        if not lines[i].strip():
            i += 1
            continue
        if parts[0] == "\\":
            raise ValueError(f"line {i + 1}: frequency line without a label line")
        start, end, label = float(parts[0]), float(parts[1]), "\t".join(parts[2:])
        lo = hi = ""
        if i + 1 < len(lines) and lines[i + 1].startswith("\\"):
            fp = lines[i + 1].split("\t")
            lo, hi = float(fp[1]), float(fp[2])
            lo = "" if lo < 0 else lo
            hi = "" if hi < 0 else hi
            i += 1
        out.append((start, end, label, lo, hi))
        i += 1
    return out


def classify(raw):
    """Rule-based mapping of one raw label. Returns a dict of MAP_COLS minus raw_label/count."""
    s = raw.strip()
    low = s.lower()
    notes = []
    if low in NOTE_LABELS:
        return dict(animal="unknown", type="none", subtype="", certainty="normal", device="", overlay_marked="",
                    is_note="True", note="")

    # animal
    has_ginger = bool(re.search(r"\bgin(g)?er'?s?\b", low))  # Ginger, Gingers, Giner (typo)
    has_ginsan = "ginsan" in low
    if low.startswith("both") or "burst both" in low:
        animal = "Both"
    elif re.match(r"^gin(g)?er\?", low) or re.match(r"^ginsan\?", low):
        animal = "unknown"
        notes.append("animal marked '?': set to unknown so it never counts as a single-animal segment")
    elif low.startswith("ginger head above the water"):
        animal = "Both"
        notes.append("guess: Ginger vocalising with occasional Ginsan responses -> Both")
    elif "ginsan clicks and ginger burst" in low:
        animal = "Both"
    elif low.startswith("ginger") or low.startswith("gingers"):
        animal = "Ginger"
    elif low.startswith("ginsan"):
        animal = "Ginsan"
    elif "probably ginsan" in low:
        animal = "unknown"
        notes.append("'probably Ginsan': kept as unknown (not a firm ID)")
    elif "giner's head is out of the water, ginsan - down" in low:
        animal = "Ginsan"
        notes.append("guess: Ginger's head out of the water and 'Ginsan - down' -> Ginsan's down burst")
    else:
        animal = "unknown"
    if "?id" in low:
        notes.append("'?ID' = animal unknown; the call itself is not doubted")

    # type
    is_burst = "burst" in low
    is_click = bool(re.search(r"\bcli(c)?ks?\b", low)) or "click train" in low
    is_whistle = "whistle" in low
    n = is_burst + is_click + is_whistle
    if n > 1:
        typ = "mixed"
    elif is_burst:
        typ = "burst"
    elif is_click:
        typ = "clicks"
    elif is_whistle:
        typ = "whistle"
    else:
        typ = "none"
    if low.startswith("ginger head above the water"):
        notes.append("call type not named ('vocalising') -> none")
    if typ == "none" and low in ("not marked", "uncertain"):
        notes.append("no call type named -> none")
    subtype = ";".join(w for w in ("train", "mouthing", "down", "up") if re.search(rf"\b{w}\b", low))

    # certainty: (medium) -> medium; uncertain / unreliable / a '?' on the call -> low
    if "medium" in low:
        certainty = "medium"
    elif re.search(r"uncertain|unrel+iable", low):
        certainty = "low"
    elif re.search(r"(burst|clicks?|whistle)\s*\?(?!id)", low):
        certainty = "low"
    else:
        certainty = "normal"
    if typ == "mixed" and certainty == "low":
        notes.append("'?' on the clicks part only; whole segment set to low")
    if "iti unclear" in low:
        notes.append("'ITI unclear' kept in raw label only")

    # device
    nd, od = bool(re.search(r"\bnd\b", low)), bool(re.search(r"\bod\b", low))
    device = "both" if nd and od else "ND" if nd else "OD" if od else ""
    if "from 58" in low:
        notes.append("'from 58' not understood; device OD kept")

    # overlay
    overlay = "no" if re.search(r"\bno(t)? mark(ed)?\b", low) else ""
    if "not well marked" in low:
        overlay = ""
        notes.append("'not well marked': overlay did mark it (poorly); kept as ND, overlay_marked blank")
    if overlay == "no" and device:
        notes.append(f"both a device code ({device}) and 'not marked'")

    return dict(animal=animal, type=typ, subtype=subtype, certainty=certainty, device=device,
                overlay_marked=overlay, is_note="False", note="; ".join(notes))


def write_csv(path, cols, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)


def train_clicks_by_subject(d):
    """{subject: DataFrame(t, train)} for the five runs and the consensus, from lead1's tables."""
    import pandas as pd
    tc = pd.read_csv(os.path.join(d, "train_clicks.csv"))
    out = {r: g[["t", "train"]].sort_values("t").reset_index(drop=True) for r, g in tc.groupby("run")}
    if "consensus" not in out:
        ev = pd.read_csv(os.path.join(d, "events.csv"), keep_default_na=False)
        ev = ev[ev["consensus_train"].astype(str) != ""]
        t = read_detection_times()
        out["consensus"] = pd.DataFrame({"t": t[ev["rep_idx"].to_numpy(int) - 1],  # idx is 1-based
                                         "train": ev["consensus_train"].astype(str).to_numpy()}
                                        ).sort_values("t").reset_index(drop=True)
    return {r: out[r] for r in ordered_runs(out)}


def evaluate():
    """Spec 5 gauge with lead1's rules (2026-12-10): pool = clicks, burst and mixed (clicks+burst) segments of
    normal or medium certainty; type split = clicks vs burst only; groups heard_here (ND + not marked + both),
    OD, uncoded (no code). Only her positives are used."""
    import numpy as np
    import pandas as pd
    cfg = dict(EVAL_DEFAULTS)
    cfg.update(load_config().get("eszter", {}))
    d = out_dir("data")
    seg = pd.read_csv(os.path.join(d, "eszter_segments.csv"), keep_default_na=False)
    pool = seg[(seg["is_note"].astype(str) == "False") & seg["type"].isin(ESZTER_RECALL_TYPES)
               & seg["certainty"].isin(ESZTER_CERTAINTY)].copy()
    pool["device_group"] = [device_group(a, b) for a, b in zip(pool["device"], pool["overlay_marked"])]
    pool["device_subgroup"] = [device_subgroup(a, b) for a, b in zip(pool["device"], pool["overlay_marked"])]
    pool["in_type_split"] = pool["type"].isin(ESZTER_SPLIT_TYPES)
    subjects = train_clicks_by_subject(d)
    rows, cross = [], []
    for subj, tc in subjects.items():
        t, tr = tc["t"].to_numpy(), tc["train"].astype(str).to_numpy()
        for m in cfg["margins_s"]:
            trains_in = {"Ginger": set(), "Ginsan": set()}
            for s_ in pool.itertuples():
                lo, hi = np.searchsorted(t, [float(s_.start) - m, float(s_.end) + m], side="left")
                tt, rr = t[lo:hi], tr[lo:hi]
                gaps = []
                for name in np.unique(rr):
                    x = tt[rr == name]
                    gaps.extend(np.diff(x) * 1e3)
                if s_.animal in trains_in:
                    trains_in[s_.animal].update(np.unique(rr))
                rows.append(dict(subject=subj, seg_id=s_.seg_id, margin_s=m, start=s_.start, end=s_.end,
                                 type=s_.type, animal=s_.animal, device_group=s_.device_group,
                                 device_subgroup=s_.device_subgroup, in_type_split=s_.in_type_split,
                                 n_train_clicks=len(tt), n_trains=len(np.unique(rr)),
                                 hit=len(tt) >= cfg["min_clicks"],
                                 median_interval_ms=float(np.median(gaps)) if gaps else np.nan))
            both = sorted(trains_in["Ginger"] & trains_in["Ginsan"])
            cross.append(dict(subject=subj, margin_s=m, trains_in_ginger_only=len(trains_in["Ginger"]),
                              trains_in_ginsan_only=len(trains_in["Ginsan"]), cross_animal_trains=len(both),
                              trains=";".join(both)))
    ev = pd.DataFrame(rows)
    ev.to_csv(os.path.join(d, "eszter_eval.csv"), index=False, float_format="%.6g")
    pd.DataFrame(cross).to_csv(os.path.join(d, "eszter_cross_animal.csv"), index=False)
    main_m = 0.5 if 0.5 in cfg["margins_s"] else cfg["margins_s"][0]
    s = ev[ev["margin_s"] == main_m].groupby(["subject", "device_group"], sort=False)["hit"].mean().unstack()
    print(f"{len(pool)} pool segments; eszter_eval.csv {len(ev)} rows; segment recall at +-{main_m} s:")
    print(s.round(3).to_string())


def main(argv):
    if len(argv) != 2 or argv[1] not in ("mapping", "segments", "evaluate"):
        sys.exit(__doc__)
    if argv[1] == "evaluate":
        return evaluate()
    labels = read_labels(data_path(paths()["eszter"]))
    map_path = os.path.join(out_dir("data"), "eszter_label_mapping.csv")
    if argv[1] == "mapping":
        if os.path.exists(map_path):
            sys.exit(f"{map_path} exists (it may hold approved hand edits); delete it by hand to regenerate")
        counts = Counter(l[2] for l in labels)
        rows = [dict(raw_label=raw, count=c, **classify(raw))
                for raw, c in sorted(counts.items(), key=lambda kv: kv[0].strip().lower())]
        write_csv(map_path, MAP_COLS, rows)
        print(f"{len(labels)} labels, {len(rows)} distinct -> {map_path}")
        return
    with open(map_path, newline="") as f:
        mapping = {r["raw_label"]: r for r in csv.DictReader(f)}
    missing = sorted({l[2] for l in labels} - set(mapping))
    if missing:
        sys.exit(f"labels missing from {map_path}: {missing}")
    rows = []
    for k, (start, end, raw, lo, hi) in enumerate(sorted(labels, key=lambda l: (l[0], l[1]))):
        m = mapping[raw]
        rows.append(dict(seg_id=f"Z{k + 1:03d}", start=f"{start:.6f}", end=f"{end:.6f}", dur=f"{end - start:.6f}",
                         low_hz=lo, high_hz=hi, raw_label=raw,
                         **{c: m[c] for c in ("animal", "type", "subtype", "certainty", "device", "overlay_marked",
                                              "is_note")}))
    seg_path = os.path.join(out_dir("data"), "eszter_segments.csv")
    write_csv(seg_path, SEG_COLS, rows)
    print(f"{len(rows)} segments -> {seg_path}")


if __name__ == "__main__":
    main(sys.argv)
