#!/usr/bin/env python3
"""md5 bookkeeping for the click-train comparison (spec section 3).

Records the md5 and mtime of the two label files of each compared run, so we can show the comparison never wrote
into a run folder.

    python3 -I md5_bookkeeping.py before   # once, before any comparison output exists (refuses to overwrite)
    python3 -I md5_bookkeeping.py after    # any time later; fills the 'after' columns and the 'unchanged' flag

Output: <out_dir>/data/md5_before_after.csv with columns
    run, folder, file, md5_before, mtime_before, recorded_before, md5_after, mtime_after, recorded_after, unchanged
Exit status 1 in 'after' mode if any file changed.
"""
import csv, datetime, hashlib, os, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import out_dir, paths  # noqa: E402

FILES = ("impulses_relabeled__audacity.txt", "clicktrains__audacity.txt")
COLS = ["run", "folder", "file", "md5_before", "mtime_before", "recorded_before",
        "md5_after", "mtime_after", "recorded_after", "unchanged"]


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def stamp(path):
    return datetime.datetime.fromtimestamp(os.path.getmtime(path)).isoformat(timespec="seconds")


def now():
    return datetime.datetime.now().isoformat(timespec="seconds")


def main(argv):
    if len(argv) != 2 or argv[1] not in ("before", "after"):
        sys.exit(__doc__)
    phase = argv[1]
    cfg = paths()
    out = os.path.join(out_dir("data"), "md5_before_after.csv")
    if phase == "before":
        if os.path.exists(out):
            sys.exit(f"{out} exists; 'before' is recorded once only (delete it by hand to redo)")
        rows = []
        for run, folder in cfg["runs"].items():
            for name in FILES:
                p = os.path.join(cfg["data_folder"], folder, name)
                rows.append(dict(run=run, folder=folder, file=name, md5_before=md5(p), mtime_before=stamp(p),
                                 recorded_before=now(), md5_after="", mtime_after="", recorded_after="",
                                 unchanged=""))
    else:
        with open(out, newline="") as f:
            rows = list(csv.DictReader(f))
        for r in rows:
            p = os.path.join(cfg["data_folder"], r["folder"], r["file"])
            r.update(md5_after=md5(p), mtime_after=stamp(p), recorded_after=now())
            r["unchanged"] = str(r["md5_after"] == r["md5_before"] and r["mtime_after"] == r["mtime_before"])
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLS)
        w.writeheader()
        w.writerows(rows)
    print(f"{phase}: {len(rows)} files -> {out}")
    for r in rows:
        print(f"  {r['run']:6s} {r['file']:36s} {r['md5_before']}"
              + (f"  after {'same' if r['unchanged'] == 'True' else 'CHANGED'}" if phase == "after" else ""))
    if phase == "after" and not all(r["unchanged"] == "True" for r in rows):
        sys.exit(1)


if __name__ == "__main__":
    main(sys.argv)
