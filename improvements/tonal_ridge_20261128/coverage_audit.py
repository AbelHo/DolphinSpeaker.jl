"""Supplement the interval scoring manifest with Raven timing and coverage detail."""
import argparse
from collections import Counter, defaultdict
import csv
from pathlib import Path, PureWindowsPath

import numpy as np

from fit import write_json
from labels import load, classify, TARGETS, TABLES
from batch import ROOT
from pilot_audit import paired_audit


def coverage_details(folder, cache):
    headers, dispositions, coverage = load(folder)
    with (ROOT/folder/TABLES[folder]).open(encoding="utf-8-sig",newline="") as stream:
        source = list(csv.DictReader(stream,delimiter="\t"))
    origins = defaultdict(list)
    markers = []
    note_policy = {}
    for row in source:
        file = PureWindowsPath(row["Begin File"]).name
        t_start,t_end = float(row["Begin Time (s)"]),float(row["End Time (s)"])
        offset = float(row["File Offset (s)"])
        kind,faint = classify(row["Notes"])
        note_policy[row["Notes"]] = dict(kind=kind,faint=faint)
        if file not in headers:
            continue
        origins[file].append(t_start-offset)
        if t_end == t_start and 0 <= offset <= headers[file]["seconds"]:
            markers.append(dict(file=file,selection=row["Selection"],offset=offset,
                                kind=kind,note=row["Notes"]))
    counts = Counter(a.kind for values in dispositions.values() for a in values)
    coverage.update(drawn_interval_counts=counts, interval_positive_events=sum(counts[k] for k in TARGETS),
                    point_markers=markers, point_count_by_type=dict(Counter(a["kind"] for a in markers)),
                    note_mapping=note_policy, files_without_rows_count=len(coverage["files_without_rows"]),
                    usable_raven_files=len(headers)-len(coverage["files_without_rows"]),
                    distinct_begin_files=len({a["Begin File"] for a in source}),
                    empty_audio_files=[f for f,h in headers.items() if not h["frames"]],
                    implied_origins_s={f:float(np.median(s)) for f,s in origins.items()})
    if cache:
        per_file = {}
        for file, h in headers.items():
            truth = [v for v in dispositions[file] if v.kind in TARGETS]
            if not truth:
                continue
            row = np.load(cache/folder/(file+".npz"),allow_pickle=False)["rows"]
            if not len(row):
                per_file[file] = dict(target_rows=len(truth),proposals=0,checks=[])
                continue
            diagnostic = [paired_audit(truth,row,tiou,0,h["seconds"]) for tiou in (.3,.5)]
            per_file[file] = dict(target_rows=len(truth),proposals=len(row),checks=diagnostic)
        coverage["proposal_ceiling"] = per_file
    return coverage


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder")
    parser.add_argument("output",type=Path)
    parser.add_argument("--cache",type=Path)
    args = parser.parse_args()
    write_json(args.output,coverage_details(args.folder,args.cache))


if __name__=="__main__":
    main()
