#!/usr/bin/env python3
"""Check a click-train agent's delivered label files against the input label file (read only).

usage: python3 -I check_outputs.py WORK_FOLDER [LABEL_FILE] [--json]
       LABEL_FILE defaults to <parent of WORK_FOLDER>/combined_impulse__audacity.txt

Checks: the relabeled file has the same number of lines as the label file with columns 1-2 byte-identical;
every train_* in it appears in clicktrains__audacity.txt with the same n=; trains are numbered by start time.
Also reports counts (trains, detections in trains, false by tag), md5 and modification time of the delivered files,
and whether repro_check/ (if present) holds byte-identical copies.
"""
import collections, datetime, hashlib, json, os, re, sys

FILES = ["clicktrains__audacity.txt", "impulses_relabeled__audacity.txt", "clicktrain_assignments.csv", "notes.md"]


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if not args:
        sys.exit(__doc__)
    W = os.path.abspath(args[0])
    labels = args[1] if len(args) > 1 else os.path.join(os.path.dirname(W), "combined_impulse__audacity.txt")
    r = {"folder": os.path.basename(W), "files": {}}
    for f in FILES:
        p = os.path.join(W, f)
        if os.path.isfile(p):
            entry = {"md5": md5(p), "bytes": os.path.getsize(p),
                     "modified": datetime.datetime.fromtimestamp(os.path.getmtime(p)).strftime("%Y-%m-%d %H:%M")}
            q = os.path.join(W, "repro_check", f)
            if os.path.isfile(q):
                entry["repro_check_identical"] = md5(q) == entry["md5"]
            r["files"][f] = entry
    rel_p, tr_p = os.path.join(W, FILES[1]), os.path.join(W, FILES[0])
    if not (os.path.isfile(rel_p) and os.path.isfile(tr_p)):
        r["status"] = "no label outputs"
    else:
        src = open(labels).read().splitlines()
        rel = open(rel_p).read().splitlines()
        cols3 = [l.split("\t")[2] if l.count("\t") >= 2 else "" for l in rel]
        prim = [c.split(" ")[0] for c in cols3]
        cnt = collections.Counter(p for p in prim if p.startswith("train_"))
        tags = collections.Counter((c.split(" ", 1)[1] if " " in c else "(no tag)") for c in cols3 if c.startswith("false"))
        tr = [l for l in open(tr_p).read().splitlines() if l.strip()]
        tn, starts = {}, []
        for l in tr:
            f = l.split("\t")
            m = re.search(r"n=(\d+)", f[2])
            tn[f[2].split(" ")[0]] = int(m.group(1)) if m else None
            starts.append(float(f[0]))
        n_train = sum(cnt.values())
        r.update({
            "label_lines": len(src), "relabeled_lines": len(rel),
            "time_mismatches": sum(1 for a, b in zip(src, rel) if a.split("\t")[:2] != b.split("\t")[:2]),
            "trains": len(tn), "trains_in_relabeled": len(cnt),
            "n_mismatches": sum(1 for k, v in cnt.items() if tn.get(k) != v),
            "trains_missing_from_list": sorted(set(cnt) - set(tn))[:5],
            "sorted_by_start": starts == sorted(starts),
            "min_train_n": min(cnt.values()) if cnt else None,
            "detections_in_trains": n_train, "pct_in_trains": round(100.0 * n_train / len(src), 1),
            "false_total": sum(tags.values()), "false_by_tag": dict(tags.most_common()),
            "other_labels": sum(1 for c in cols3 if not c.startswith(("train_", "false"))),
        })
        r["status"] = "pass" if (len(rel) == len(src) and r["time_mismatches"] == 0 and r["n_mismatches"] == 0
                                 and not r["trains_missing_from_list"] and r["sorted_by_start"]) else "FAIL"
    if "--json" in sys.argv:
        print(json.dumps(r))
    else:
        for k, v in r.items():
            print(f"{k}: {v}")


if __name__ == "__main__":
    main()
