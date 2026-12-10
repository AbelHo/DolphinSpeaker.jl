"""Make an alternative reading of the labels in its own folder (the default labels in out_dir stay as they are).

  --copies-as-trains     every close copy in review/01_close_copies.csv (a regular sequence at a locked 0.3-1.5 ms
                         lag from a train, labelled echo/multipath by the method) becomes a train of its own.
                         Use when the requester treats such copies as a second animal rather than an echo.
  --bursts-as-false      trains whose median interval is below --burst-max-ici-ms (default species.interval_classes_ms[0]) become
                         `false burst`. Use when the requester does not count burst pulses as click trains.

Trains are renumbered by start time, both label files are written to <out_dir>/reading_<name>/ and validated, and a
README.md there says what changed. Run review.py first (it writes review/01_close_copies.csv).

Run:  python3 make_reading.py --params <out_dir>/params.toml --copies-as-trains [--bursts-as-false]
      python3 make_reading.py --params <out_dir>/params.toml --from-decisions
`--from-decisions` (what run_pipeline.sh does) reads the parameter file: decisions.close_copies "train" or "both" adds
--copies-as-trains, decisions.bursts_are_trains false adds --bursts-as-false; with neither it does nothing.
"""
import os, sys
sys.dont_write_bytecode = True   # keep the skill folder free of __pycache__
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import load_params, parser, read_labels
from validate import validate
import numpy as np
import pandas as pd


def main():
    ap = parser(__doc__)
    ap.add_argument("--copies-as-trains", action="store_true")
    ap.add_argument("--bursts-as-false", action="store_true")
    ap.add_argument("--burst-max-ici-ms", type=float, default=None,
                    help="default: the first value of species.interval_classes_ms")
    ap.add_argument("--from-decisions", action="store_true", help="choose the options from the config's decisions")
    args = ap.parse_args()
    cfg = load_params(args.params)
    if args.burst_max_ici_ms is None:
        args.burst_max_ici_ms = float(cfg["species"]["interval_classes_ms"][0])
    if args.from_decisions:
        dec = cfg["decisions"]
        args.copies_as_trains = args.copies_as_trains or str(dec.get("close_copies", "both")) in ("train", "both")
        args.bursts_as_false = args.bursts_as_false or not bool(dec.get("bursts_are_trains", True))
        if not (args.copies_as_trains or args.bursts_as_false):
            print("no alternative reading requested by the decisions (close_copies 'echo', bursts are trains)")
            return
    if not (args.copies_as_trains or args.bursts_as_false):
        sys.exit("choose at least one of --copies-as-trains, --bursts-as-false (or --from-decisions)")
    min_n = int(cfg["species"]["min_train_clicks"])
    lab = read_labels(cfg)
    rel = pd.read_csv(os.path.join(cfg["inputs"]["out_dir"], "impulses_relabeled__audacity.txt"), sep="\t", header=None,
                      names=["a", "b", "c"], dtype=str, keep_default_na=False, quoting=3)
    if len(rel) != len(lab):
        sys.exit("the relabelled file and the label file differ in length: run the pipeline first")
    t = lab.a.astype(float).values
    c = rel.c.values.copy()
    group = np.array([x if x.startswith("train_") else "" for x in c], dtype=object)   # current train or ""
    notes, name = [], []

    if args.copies_as_trains:
        p = os.path.join(cfg["review_dir"], "01_close_copies.csv")
        if not os.path.isfile(p):
            sys.exit(f"{p} is missing: run review.py first")
        cc = pd.read_csv(p) if os.path.getsize(p) > 1 else pd.DataFrame(columns=["train", "side", "idx"])   # no copy
        added = clicks = 0
        sides = {"after": 0, "before": 0}
        skipped = []
        for r in cc.itertuples():
            idx = np.array([int(x) - 1 for x in str(r.idx).split()])
            idx = idx[group[idx] == ""]                    # only detections not already in a train or another copy
            if len(idx) < min_n:
                skipped.append(f"train_{int(r.train):03d} ({r.side})")
                continue
            group[idx] = f"copy_of_train_{int(r.train):03d}_{r.side}"
            added += 1; clicks += len(idx)
            sides[r.side] = sides.get(r.side, 0) + 1
        notes.append(f"- {added} of the {len(cc)} close copies in review/01_close_copies.csv ({clicks} detections the "
                     f"method labelled echo/multipath) are trains of their own: {sides.get('after', 0)} follow their "
                     f"train, {sides.get('before', 0)} run ahead of it (column `side`).")
        if skipped:
            notes.append(f"- {len(skipped)} close copies stay echo: fewer than {min_n} of their detections were still "
                         f"free (the rest already belong to a train or to another copy): copies of "
                         + ", ".join(skipped) + ".")
        name.append("copies_as_trains")

    if args.bursts_as_false:
        tr = {}
        for i, g in enumerate(group):
            if g:
                tr.setdefault(g, []).append(i)
        dropped = clicks = 0
        for g, idx in tr.items():
            idx = np.array(idx)
            if np.median(np.diff(np.sort(t[idx]))) * 1e3 < args.burst_max_ici_ms:
                group[idx] = ""
                c[idx] = "false burst"
                dropped += 1; clicks += len(idx)
        notes.append(f"- {dropped} trains with a median interval under {args.burst_max_ici_ms:g} ms ({clicks} clicks) "
                     f"are `false burst` (burst pulses not counted as click trains).")
        name.append("bursts_as_false")

    # renumber by start time
    tr = {}
    for i in np.argsort(t, kind="stable"):
        if group[i]:
            tr.setdefault(group[i], []).append(i)
    order = sorted(tr, key=lambda g: t[tr[g][0]])
    out = os.path.join(cfg["inputs"]["out_dir"], "reading_" + "+".join(name))
    os.makedirs(out, exist_ok=True)
    final = np.array(c, dtype=object)
    with open(os.path.join(out, "clicktrains__audacity.txt"), "w") as f:
        for k, g in enumerate(order, 1):
            idx = tr[g]
            final[idx] = f"train_{k:03d}"
            f.write(f"{lab.a.values[idx[0]]}\t{lab.a.values[idx[-1]]}\ttrain_{k:03d} n={len(idx)}\n")
    with open(os.path.join(out, "impulses_relabeled__audacity.txt"), "w") as f:
        for i in range(len(lab)):
            f.write(f"{lab.a.values[i]}\t{lab.b.values[i]}\t{final[i]}\n")
    ok, msg, counts = validate(cfg["inputs"]["labels_txt"], out, min_n)
    with open(os.path.join(out, "README.md"), "w") as f:
        f.write(f"# Reading: {' + '.join(name)}\n\nSame detections and method as the default labels one folder up, "
                f"with these changes:\n\n" + "\n".join(notes) + f"\n\nTrains renumbered by start time: {len(order)} "
                f"trains, {counts.get('clicks_in_trains', 0)} clicks in trains.\n\nValidation: "
                f"{'OK: ' + msg if ok else 'FAILED: ' + msg}\n")
    print("\n".join(notes))
    print(("VALIDATION OK: " if ok else "VALIDATION FAILED: ") + msg)
    print("->", out)
    if not ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
