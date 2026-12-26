"""Inspect the selected parent IDs, timing and routing without any review votes."""

import numpy as np

from screen import Signals
from shared import LAB, OUT, POOLS, inventory, load, write


def export(pool):
    model = Signals(pool)
    inv = inventory()
    keep = load(OUT / pool / "transfer.npz")
    current = load(LAB / "routing" / pool / "predictions.npz", ["R", "R_10"])
    rows = []
    for j in np.flatnonzero(model.broad):
        rec = model.rec[j]
        start, end, low, high = model.boxes[j]
        rows.append(
            dict(
                uid=model.uid[j],
                recording=rec,
                held_group=inv[rec]["group"],
                start_s=start,
                end_s=min(end, inv[rec]["seconds"]),
                low_hz=low,
                high_hz=high,
                predicted="trill" if model.trill[j] else "chirp",
                original_rank=int(model.rank[j]),
                calibration_rate=current["R"][j, 0],
                score=current["R"][j, 1],
                peak_db=model.x[j, 11],
                protected_R10=int(current["R_10"][j]),
                score_only=int(keep["score"][j]),
                score_peak=int(keep["score_peak"][j]),
                score_replication=int(keep["score_other"][j]),
            )
        )
    rows.sort(key=lambda r: (r["recording"], r["start_s"], r["uid"]))
    write(pool + "/broad_decisions.tsv", rows)
    write(pool + "/score_peak.tsv", [v for v in rows if v["score_peak"]])


if __name__ == "__main__":
    for p in POOLS:
        export(p)
