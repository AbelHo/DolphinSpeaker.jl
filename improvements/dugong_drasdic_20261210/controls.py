"""Read and re-rank complete archived event pools on an identical set of recording hours."""
from functools import lru_cache
import sys

from drasdic_metrics import budget_masks, scored
from qualification import CONTOUR, CONFIG, GROUPS

ARCHIVE_METHODS = ("archive_extent", "selected_geometry")


def group_for(record):
    day = int(record.path.stem[6:8])
    return next(group for group in GROUPS if day in CONFIG["groups"][group])


@lru_cache(maxsize=4)
def saved_cuts(rotation):
    from inputs import OUT, read
    return read(OUT / "calibration" / rotation / "cuts.json")["profiles"]


def archived(record, rotation=None, methods=ARCHIVE_METHODS):
    base = CONTOUR / "nuisance_rank_20261210"
    for path in (base, CONTOUR / "assembly_20261210"):
        if str(path) not in sys.path:
            sys.path.insert(0, str(path))
    from inputs import OUT, TAGS, Role, digest
    from check import archived_ranks
    from replay_rank import assembly, events

    group = group_for(record)
    rotation = rotation or group
    if group not in (rotation, CONFIG["rotations"][rotation]["calibration"]):
        raise ValueError(f"Archived score for {record.key} has no independent rotation {rotation}")
    role = Role(CONFIG["rotations"][rotation]["fit"], group, record.key)
    candidate, ranks, chosen = archived_ranks(OUT, role)
    geometry = assembly(role, digest(role.path))
    fixed = saved_cuts(rotation)
    output = {}
    for method in methods:
        if method == "archive_extent":
            values = events(record, candidate, candidate.previous[TAGS[0]], "extent", geometry)
            cut = fixed[method]["saved_f2"]
        elif method == "selected_geometry":
            values = events(record, candidate, ranks[chosen], "geometry", geometry)
            cut = fixed[method]["calibrated_f2"]["cutoff"]
        else:
            raise ValueError(f"Unknown prior control {method}")
        output[method] = (scored(record, values.rows[values.ids], values.scores[values.ids]), cut, values.ordering)
    return output


def archived_exposure(records, rotation=None, methods=ARCHIVE_METHODS):
    output = {name: [] for name in methods}
    for record in records:
        for name, item in archived(record, rotation, methods).items():
            output[name].append(item)
    return output


def fixed_prior(exposure):
    result = []
    for file, cut, _ in exposure:
        kept = file.scores >= cut
        result.append(scored(file.recording, file.boxes[kept], file.scores[kept]))
    return result


def budget_prior(exposure, rate):
    masks, budget = budget_masks([ordering for _, _, ordering in exposure], rate)
    result = []
    for item, _, _ in exposure:
        mask = masks[item.recording.key]
        result.append(scored(item.recording, item.boxes[mask], item.scores[mask]))
    return result, budget
