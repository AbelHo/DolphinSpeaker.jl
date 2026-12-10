"""Agreement of two click-train labellings of the same detections (e.g. auto vs preset, a permuted array, or a
method change), scored with score_truth.py by taking the first labelling as the truth: every detection it puts in a
train is a `first` arrival of its own emitted click, everything else `unmatched`.

    python3 -I -B compare_labels.py REF_impulses_relabeled.txt OTHER_impulses_relabeled.txt [--json OUT]

Prints click recall (= right share), click precision, click F1, pair precision / recall / F1, and the number of trains
on each side. Exit code 0 always (it reports, the caller decides).
"""
import argparse, json, math, os, sys
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "clicktrain-annotation", "scripts"))
import pandas as pd
from score_truth import read_labels, parse_label, score


def pseudo_truth(labels):
    rows = []
    trains = {}
    for i, lab in enumerate(labels):
        p = parse_label(str(lab))
        if p is None:
            rows.append(dict(idx=i + 1, t=0.0, kind="unmatched", src=0, train=0, click=0, order=0, lag_ms=0.0))
        else:
            tr = trains.setdefault(p, len(trains) + 1)
            rows.append(dict(idx=i + 1, t=0.0, kind="first", src=1, train=tr, click=i + 1, order=0, lag_ms=0.0))
    return pd.DataFrame(rows)


def compare(ref_labels, other_labels):
    s = score(other_labels, pseudo_truth(ref_labels))
    r, p = s["right"], s["click_precision"]
    f1 = 2 * p * r / (p + r) if (p + r) > 0 else math.nan
    return dict(click_recall=r, click_precision=p, click_f1=f1, pair_precision=s["pair_precision"],
                pair_recall=s["pair_recall"], pair_f1=s["pair_f1"],
                trains_ref=len({parse_label(str(x)) for x in ref_labels} - {None}),
                trains_other=len({parse_label(str(x)) for x in other_labels} - {None}),
                fragmentation=s["fragmentation"])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ref"); ap.add_argument("other"); ap.add_argument("--json")
    a = ap.parse_args()
    res = compare(read_labels(a.ref), read_labels(a.other))
    for k, v in res.items():
        print(f"  {k}: {v:.4f}" if isinstance(v, float) else f"  {k}: {v}")
    if a.json:
        json.dump(res, open(a.json, "w"), indent=1)


if __name__ == "__main__":
    main()
