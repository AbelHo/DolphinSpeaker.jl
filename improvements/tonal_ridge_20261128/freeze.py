"""Pin the score, audio-only extractor, matching policy and operating settings."""
import argparse
import copy
import hashlib
import json
from pathlib import Path
import platform

import numpy as np
import numba
import scipy
import sklearn
import soundfile as sf

from fit import executable_sources, fit_model, load_features, samples, write_json
from labels import load


PROFILES = {
    "train_v1": ("cache", "features"),
    "train_common": ("cache_common", "features_common"),
    "train_chirp": ("cache_chirp", "features_chirp"),
    "train_combined": ("cache_common", "features_common"),
}
REPLAY_SOURCES = ("batch.py","run_job.py","freeze.py","replay_frozen.py","coverage_audit.py")


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def f2(m):
    r,p = m["recall"] or 0,m["precision"] or 0
    return 5*r*p/(r+4*p) if r+p else 0


def rank(candidates):
    both = [c for c in candidates if c[1]["all"]["primary"]["recall"] > .9
            and (c[1]["all"]["primary"]["precision"] or 0) > .8]
    recall = [c for c in candidates if c[1]["all"]["primary"]["recall"] > .9]
    best_f2 = max(candidates,key=lambda c:(f2(c[1]["all"]["primary"]),c[1]["all"]["primary"]["recall"]))
    if both:
        target = max(both,key=lambda c:(c[1]["all"]["primary"]["precision"],c[1]["all"]["primary"]["recall"]))
        return dict(primary=target, review=best_f2)
    if recall:
        target = max(recall,key=lambda c:(c[1]["all"]["primary"]["precision"],c[1]["all"]["primary"]["recall"]))
        return dict(primary=target, review=best_f2)
    return dict(primary=max(candidates,key=lambda c:(c[1]["all"]["primary"]["recall"],
                                                     c[1]["all"]["primary"]["precision"] or 0)), review=best_f2)


def refit(root, row, cache, feat):
    selected = json.loads((root/"candidate_model.json").read_text())
    variant = selected.get("variant",selected["mode"])
    if variant != row["mode"]:
        training = []
        for folder in selected["train_folders"]:
            headers, labels, _ = load(folder)
            for file in headers:
                raw, features = load_features(cache/folder/(file+".npz"),feat/folder/(file+".npy"))
                seed = int.from_bytes(hashlib.sha256(file.encode()).digest()[:4],"little")
                training.append(samples(raw,features,labels[file],seed))
        fitted = fit_model(row["mode"],training)
        for key in ("mode","variant","n_features","intercept","trees","mean","std","coefficients"):
            selected.pop(key,None)
        selected.update(fitted)
    selected.update(nms_iou=row["nms"],threshold=row["threshold"],
                    cv_operating_point={k:v for k,v in row.items() if k not in ("mode","threshold","nms")})
    return selected


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    p.add_argument("fits",type=Path,nargs="+")
    args = p.parse_args()
    settings = [(fit, c) for fit in args.fits for c in json.loads((fit/"cv_curve.json").read_text())]
    versions = dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
                    numba=numba.__version__,sklearn=sklearn.__version__,soundfile=sf.__version__,
                    libsndfile=sf.__libsndfile_version__)
    picked = rank(settings)
    receipt = dict(selection_rule={
        "primary": "Highest held-file precision among points with recall >0.90. Maximize recall if no point meets that recall.",
        "review": "Maximum held-file F2, retained as a review-burden alternative.",
    }, runtime=versions, models={})
    for key,(root,row) in picked.items():
        cache, feats = PROFILES[root.name]
        model = refit(root,row,Path(cache),Path(feats))
        model["source_sha256"] = executable_sources()
        model["extractor"] = "ridge_plus_templates" if root.name == "train_chirp" else "ridge"
        extra = list(REPLAY_SOURCES)
        if model["extractor"] == "ridge_plus_templates":
            extra.append("chirp.py")
            model["template_config"] = json.loads((Path(cache)/"chirp_config.json").read_text())
        model["support_sha256"] = {p:sha(p) for p in extra}
        model["operating_point"] = key
        model["fit_profile"] = root.name
        write_json(args.output/(key+".json"),model)
        receipt["models"][key] = dict(fit=str(root), cache=cache, features=feats, file=key+".json",
                                      sha256=sha(args.output/(key+".json")), operating_point=row)
    write_json(args.output/"manifest.json",receipt)
    print(json.dumps(receipt["models"]),flush=True)


if __name__ == "__main__":
    main()
