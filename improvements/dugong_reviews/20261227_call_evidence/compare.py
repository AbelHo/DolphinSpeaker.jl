"""Score queued families under the common evaluation contract."""

import sys
from corpus import ART, SUM, POOLS, load, tsv
from accounting import evaluate


def run(p, name):
    dest = ART / p / name
    return evaluate(
        p, dest, load(dest / "owners.npz"), load(dest / "selected.npz"), primary=("company_R24", "full_R10")
    )


if __name__ == "__main__":
    stage = sys.argv[1]
    tsv(SUM / (stage + ".tsv"), [r for p in POOLS for r in run(p, stage)])
