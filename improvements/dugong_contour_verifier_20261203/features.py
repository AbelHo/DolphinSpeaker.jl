"""Exact published acoustic measurements on the current proposal identities."""
from hashlib import sha256
import time

import joblib
import numpy as np
from threadpoolctl import threadpool_limits

from common import ARTIFACTS, HERE, OLD, SR, atomic_npz, digest, dump, verify_or_write
from data import AudioFile, META, april_files, metadata, rows, source_path
from evidence import FEATURES, compute
from export_raven import ARTIFACTS as OLD_SCORES, load_scores

TABULAR = META + FEATURES


def extract(record, region, boxes):
    box_input = boxes.copy()
    if len(box_input):
        box_input[:, 6] = np.minimum(box_input[:, 6], max(0, region.end - 1) / SR)
    empty = box_input[:0]
    measurements = compute(AudioFile(record, region), [box_input, empty, empty, empty])["fold0"]
    return np.column_stack((metadata(boxes), measurements))


def cached(path, record, region, boxes, proposal_sha, frame_identity, floor):
    verify_or_write(path.with_suffix(".receipt.json"), dict(
        admission_floor=floor, proposal_sha256=proposal_sha, source_recording=frame_identity,
        rows_sha256=sha256(boxes.tobytes()).hexdigest(),
        columns=list(TABULAR), feature_code_sha256=digest(HERE / "features.py"),
        acoustic_code_sha256=digest(OLD / "precision_followup/evidence.py")))
    if path.exists():
        with np.load(path, allow_pickle=False) as stored:
            x = stored["features"]
        if x.shape != (len(boxes), len(TABULAR)):
            raise ValueError(f"Wrong dimensions: {path}")
        return x
    x = extract(record, region, boxes)
    atomic_npz(path, features=x)
    return x


def predict(classifier, matrix):
    if not len(matrix):
        return np.empty(0, dtype=np.float64)
    with threadpool_limits(limits=2):
        return classifier.predict_proba(matrix)[:, 1]


def archive_replay(output):
    """Replay frozen rankers at floor .05 and verify exactly the .075 overlap."""
    from metrics import Scored, calibrate

    archived = {f.key: f for f in load_scores(OLD_SCORES / "scores/acoustic")}
    models = [OLD_SCORES / f"models/acoustic/fold{i}.joblib" for i in range(1, 5)]
    classifiers, fits = [], []
    for model in models:
        payload = joblib.load(model)
        classifiers.append(payload["model"])
        fits.append(digest(model))
    files = {floor: [] for floor in (.075, .05)}
    for item in april_files():
        started = time.monotonic()
        source = source_path(item, item.fold, "base")
        with np.load(source, allow_pickle=False) as stored:
            raw, all_reduced = stored["raw"], stored["reduced"]
        box = rows(item, item.fold, floor=.05)
        r = archived[item.key]
        overlap = box[:, 4] >= .075
        if not np.array_equal(box[overlap], r.boxes):
            raise ValueError(f"Archived score identities changed for {item.key}")
        reduced = all_reduced[all_reduced[:, 4] >= .05]
        cache = output / "replay" / f"{item.key}.npz"
        verify_or_write(cache.with_suffix(".receipt.json"),
                        dict(archive_sha256=digest(source), model_sha256=fits[item.fold],
                             feature_sha256=digest(HERE / "features.py"), floor=.05))
        if not cache.exists():
            features = extract(item.recording, item.region, box[~overlap])
            scores = np.empty(len(box), dtype=np.float64)
            scores[overlap] = r.scores
            scores[~overlap] = predict(classifiers[item.fold], features)
            atomic_npz(cache, scores=scores)
            print(f"archive replay {item.key}: {len(scores)} proposals, {time.monotonic()-started:.2f}s", flush=True)
        with np.load(cache, allow_pickle=False) as stored:
            scores = stored["scores"]
        files[.075].append(Scored(item.recording, raw, reduced, r.boxes, r.scores))
        files[.05].append(Scored(item.recording, raw, reduced, box, scores))
    result = {str(floor): calibrate(cohort) for floor, cohort in files.items()}
    return result, fits
