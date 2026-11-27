"""Score the four saved legacy setting combinations with the common Raven matcher."""
import argparse
from collections import Counter
import csv
from itertools import product
from pathlib import Path

import numpy as np
from event import evaluate
from fit import PRIMARY, SECONDARY, breakdown, sum_counts, timing_summary, write_json
from labels import load


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder")
    parser.add_argument("baseline",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    headers, labels, coverage = load(args.folder)
    grouped = {}
    grouped_keys = list(product(("balanced","high_recall"),("legacy","corrected")))
    summary = {}
    for file in headers:
        with (args.baseline/(Path(file).stem+".csv")).open() as stream:
            table = list(csv.DictReader(stream))
        for p,c in grouped_keys:
            predictions = np.array([[float(row["start_s"]),float(row["end_s"])] for row in table
                                    if row["profile"]==p and row["combiner"]==c]).reshape(-1,2)
            for threshold in (PRIMARY, SECONDARY):
                index = (p,c,threshold)
                metrics, groups, timing, _, extra = evaluate(predictions, labels[file],headers[file]["seconds"],threshold)
                grouped.setdefault(index,[]).append((file,metrics,groups,timing,extra))
    for (p,c,threshold),rows in grouped.items():
        groups = Counter()
        for _,_,g,_,_ in rows:
            groups.update(g)
        within = dict(sum_counts([row[1] for row in rows],coverage["total_hours"]),
                      unmatched_with_no_raven_rows=sum(m["fp"] for f,m,*_ in rows if f in coverage["files_without_rows"]),
                      by_type=breakdown(groups),
                      timing=timing_summary([t for row in rows for t in row[3]]),
                      by_file={f:m for f,m,*_ in rows})
        summary.setdefault(f"{p}/{c}",{})[str(threshold)] = within
    write_json(args.output,dict(folder=args.folder,frequency_band_hz=[1200,10500],
                               files=len(headers),raw_hours=coverage["total_hours"],results=summary))
    print({k:[v[str(PRIMARY)][c] for c in ("tp","fp","fn","unmatched_per_hour")] for k,v in summary.items()})


if __name__ == "__main__":
    main()
