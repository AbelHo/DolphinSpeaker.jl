#!/usr/bin/env python3
"""Turn decisions.txt into the output files and check them (mechanical: it applies your decisions, it decides nothing).

usage: python3 -I tools/manual_build_outputs.py            write clicktrains__audacity.txt and impulses_relabeled__audacity.txt
       python3 -I tools/manual_build_outputs.py --status   only report how far decisions.txt goes and the counts

decisions.txt, one decision per line (blank lines and '#' comments are ignored):
  train <name> <idx list>      e.g.  train A 1204,1206-1208,1215      (a name may be used on many lines; they are merged)
  false <tag> <idx list>       e.g.  false echo 1205,1209             (tag = one word, e.g. echo / noise / isolated)
Any row in your range that is not listed is `false`. A detection may appear on only one line. Trains are numbered
train_001, train_002, ... by their first detection. A train with fewer than 5 detections is demoted to `false isolated`
(and listed on screen). Rows outside your range are written as `unreviewed`.
"""
import collections, json, os, re, sys

W = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
cfg = json.load(open(os.path.join(W, "config.json")))
lo, hi = cfg["idx_from"], cfg["idx_to"]


def parse_idx(s, lineno):
    out = []
    for part in re.split(r"[,\s]+", s.strip()):
        if not part:
            continue
        m = re.fullmatch(r"(\d+)(?:-(\d+))?", part)
        if not m:
            sys.exit(f"decisions.txt line {lineno}: cannot read '{part}' in the index list")
        a, b = int(m.group(1)), int(m.group(2) or m.group(1))
        if b < a:
            sys.exit(f"decisions.txt line {lineno}: range {part} is backwards")
        out.extend(range(a, b + 1))
    return out


trains = collections.OrderedDict()
tags = {}
seen = {}
path = os.path.join(W, "decisions.txt")
lines = open(path).read().splitlines() if os.path.exists(path) else []
for n, line in enumerate(lines, 1):
    line = line.split("#", 1)[0].strip()
    if not line:
        continue
    kind, _, rest = line.partition(" ")
    name, _, idxs = rest.strip().partition(" ")
    if kind not in ("train", "false") or not name or not idxs.strip():
        sys.exit(f"decisions.txt line {n}: expected 'train <name> <idx list>' or 'false <tag> <idx list>'")
    for i in parse_idx(idxs, n):
        if not lo <= i <= hi:
            sys.exit(f"decisions.txt line {n}: idx {i} is outside your range {lo}..{hi}")
        if i in seen:
            sys.exit(f"decisions.txt line {n}: idx {i} is already decided on line {seen[i]}")
        seen[i] = n
        if kind == "train":
            trains.setdefault(name, []).append(i)
        else:
            tags[i] = name

print(f"decided rows: {len(seen)}; highest idx listed: {max(seen) if seen else 'none'}; your range {lo}..{hi}")
big = {k: sorted(v) for k, v in trains.items() if len(v) >= 5}
small = {k: sorted(v) for k, v in trains.items() if len(v) < 5}
print(f"trains >= 5 detections: {len(big)} ({sum(map(len, big.values()))} detections); smaller groups demoted: {len(small)}")
if "--status" in sys.argv:
    sys.exit(0)

for k, v in small.items():
    print(f"  demoted '{k}' (n={len(v)}): {v}")
    for i in v:
        tags[i] = "isolated"
order = sorted(big, key=lambda k: big[k][0])
train_of = {}
for num, k in enumerate(order, 1):
    for i in big[k]:
        train_of[i] = f"train_{num:03d}" if len(order) < 1000 else f"train_{num:04d}"

src = open(cfg["labels"]).read().splitlines()
if len(src) != cfg["n_rows"]:
    sys.exit(f"label file has {len(src)} lines, expected {cfg['n_rows']}")
out = []
for i, line in enumerate(src, 1):
    cols = line.split("\t")
    if i < lo or i > hi:
        lab = "unreviewed"
    elif i in train_of:
        lab = train_of[i]
    else:
        lab = "false" + (f" {tags[i]}" if i in tags else "")
    out.append(f"{cols[0]}\t{cols[1]}\t{lab}")
with open(os.path.join(W, "impulses_relabeled__audacity.txt"), "w") as fh:
    fh.write("\n".join(out) + "\n")

tl = []
for num, k in enumerate(order, 1):
    ids = big[k]
    t0, t1 = src[ids[0] - 1].split("\t")[0], src[ids[-1] - 1].split("\t")[0]
    tl.append(f"{t0}\t{t1}\t{train_of[ids[0]]} n={len(ids)}")
with open(os.path.join(W, "clicktrains__audacity.txt"), "w") as fh:
    fh.write("\n".join(tl) + ("\n" if tl else ""))

fcount = collections.Counter(lab.split(" ", 1)[1] if " " in lab else "(no tag)" for lab in (o.split("\t")[2] for o in out) if lab.startswith("false"))
print(f"wrote {len(order)} trains, {sum(map(len, big.values()))} detections in trains; false by tag: {dict(fcount)}; "
      f"unreviewed: {sum(1 for o in out if o.endswith(chr(9) + 'unreviewed'))}")
# checks
re_lines = open(os.path.join(W, "impulses_relabeled__audacity.txt")).read().splitlines()
assert len(re_lines) == len(src) and all(a.split("\t")[:2] == b.split("\t")[:2] for a, b in zip(src, re_lines)), "columns 1-2 differ"
cnt = collections.Counter(l.split("\t")[2] for l in re_lines)
for l in tl:
    name, n = re.match(r"(train_\d+) n=(\d+)", l.split("\t")[2]).groups()
    assert cnt[name] == int(n), f"{name}: n mismatch"
print("checks passed: line count, columns 1-2 identical to the label file, every train's n matches")
