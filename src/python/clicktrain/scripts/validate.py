"""Check a pair of output label files against the detection label file.

Checks (the same as the "light" run's validate.py):
  - impulses_relabeled__audacity.txt has exactly as many lines as the detection label file;
  - its columns 1-2 are byte-identical to the label file's;
  - column 3 is `train_NNN` or `false` / `false <tag>`;
  - every train in it appears in clicktrains__audacity.txt with the right n, start and end;
  - trains are numbered by start time and have at least min_train_clicks clicks.

Run:  python3 validate.py --params <out_dir>/params.toml [--dir <folder with the two label files>]
Prints "VALIDATION OK ..." and exits 0, or "VALIDATION FAILED: <reason>" and exits 1.
"""
import os, re, sys
sys.dont_write_bytecode = True   # keep the skill folder free of __pycache__
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import load_params, parser


def read_lines(path):
    with open(path) as f:
        lines = f.read().split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    return lines


def validate(labels_txt, folder, min_n):
    """Returns (ok, message, counts)."""
    rel_p = os.path.join(folder, "impulses_relabeled__audacity.txt")
    tr_p = os.path.join(folder, "clicktrains__audacity.txt")
    for p in (rel_p, tr_p):
        if not os.path.isfile(p):
            return False, f"missing {p}", {}
    orig, rel = read_lines(labels_txt), read_lines(rel_p)
    if len(orig) != len(rel):
        return False, f"{len(rel)} lines in the relabelled file, {len(orig)} in the label file", {}
    count, first, last, tags = {}, {}, {}, {}
    for k, (o, r) in enumerate(zip(orig, rel)):
        fo, fr = o.split("\t"), r.split("\t")
        if len(fr) != 3:
            return False, f"line {k + 1}: expected 3 tab-separated columns: {r!r}", {}
        if fo[0] != fr[0] or (len(fo) > 1 and fo[1] != fr[1]):
            return False, f"line {k + 1}: columns 1-2 differ from the label file ({o!r} vs {r!r})", {}
        lab = fr[2]
        if lab.startswith("train_"):
            if not re.fullmatch(r"train_\d{3,}", lab):
                return False, f"line {k + 1}: bad train label {lab!r}", {}
            count[lab] = count.get(lab, 0) + 1
            first.setdefault(lab, fr[0])
            last[lab] = fr[0]
        elif lab == "false" or lab.startswith("false "):
            tags[lab] = tags.get(lab, 0) + 1
        else:
            return False, f"line {k + 1}: label must be train_NNN or false[ tag], got {lab!r}", {}
    trains = [l.split("\t") for l in read_lines(tr_p) if l]
    if len(trains) != len(count):
        return False, f"{len(trains)} trains in clicktrains__audacity.txt, {len(count)} in the relabelled file", {}
    prev = -1.0
    for k, row in enumerate(trains, 1):
        if len(row) != 3:
            return False, f"clicktrains line {k}: expected 3 columns: {row!r}", {}
        s, e, lab = row
        m = re.fullmatch(r"(train_\d{3,}) n=(\d+)", lab)
        if not m:
            return False, f"clicktrains line {k}: label must be 'train_NNN n=K', got {lab!r}", {}
        name, n = m.group(1), int(m.group(2))
        if name != f"train_{k:03d}":
            return False, f"clicktrains line {k}: expected train_{k:03d}, got {name} (number trains by start time)", {}
        if count.get(name) != n:
            return False, f"{name}: n={n} in clicktrains, {count.get(name)} clicks in the relabelled file", {}
        if n < min_n:
            return False, f"{name}: only {n} clicks (minimum {min_n})", {}
        if first[name] != s or last[name] != e:
            return False, f"{name}: start/end {s}-{e} do not match its first/last click {first[name]}-{last[name]}", {}
        if float(s) < prev or float(e) < float(s):
            return False, f"{name}: not in start-time order", {}
        prev = float(s)
    counts = dict(lines=len(rel), trains=len(trains), clicks_in_trains=sum(count.values()), false_by_tag=tags)
    msg = (f"{len(rel)} lines, columns 1-2 identical to the label file; {len(trains)} trains, "
           f"{sum(count.values())} clicks in trains; numbered by start time; every n matches and n >= {min_n}")
    return True, msg, counts


def main():
    ap = parser(__doc__)
    ap.add_argument("--dir", help="folder holding the two label files (default: out_dir)")
    args = ap.parse_args()
    cfg = load_params(args.params)
    ok, msg, counts = validate(cfg["inputs"]["labels_txt"], args.dir or cfg["inputs"]["out_dir"], int(cfg["species"]["min_train_clicks"]))
    if not ok:
        print("VALIDATION FAILED:", msg)
        sys.exit(1)
    print("VALIDATION OK:", msg)
    print("false by tag:", dict(sorted(counts["false_by_tag"].items(), key=lambda x: -x[1])),
          " total false:", sum(counts["false_by_tag"].values()))


if __name__ == "__main__":
    main()
