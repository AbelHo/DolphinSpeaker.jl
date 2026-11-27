"""Compare whole-file held predictions at matched recall and unmatched load."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from audio_compat import install
import fit as ridge_fit
import fit_patch
from freeze_april import APRIL_FOLDERS
from fit_seeded import TRAINING_SEED


def p(row):
    return row["all"]["primary"]


def compact(metrics):
    return {folder:dict(files=row["files"],results=row["results"]) for folder,row in metrics.items()}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    install()
    ridge_fit.HIST_PARAMS["random_state"]=TRAINING_SEED
    old=Path("train_combined")
    new=Path("train_patch")
    patch_points=json.loads((new/"cv_curve.json").read_text())
    baseline_points=json.loads((old/"cv_curve.json").read_text())
    patch_runs=[row for row in patch_points if row["mode"]!="shortlisted_ridge"]
    patch_point=fit_patch.pick_review(patch_runs)
    patch_m=p(patch_point)
    load_point=max((row for row in baseline_points if p(row)["fp"]<=patch_m["fp"]),
                   key=lambda row:(p(row)["recall"],-(p(row)["fp"])),default=None)
    recall_point=min((row for row in baseline_points if p(row)["recall"]>=patch_m["recall"]),
                     key=lambda row:(p(row)["fp"],-p(row)["recall"]),default=None)
    targets={name:point for name,point in (("ridge_at_patch_load",load_point),
                                          ("ridge_at_patch_recall",recall_point)) if point is not None}
    settings=dict(patch=patch_point,**targets)
    ridge_fit.write_json(args.output/"matched_points.json",settings)
    data=ridge_fit.load_data(APRIL_FOLDERS,args.output)
    folds=ridge_fit.split_groups(data,4)
    fold_map={key:i for i,keys in enumerate(folds) for key in keys}
    equal_split=json.loads((new/"splits.json").read_text())=={str(i):[list(k) for k in keys] for i,keys in enumerate(folds)}
    if not equal_split:
        raise ValueError("Whole-file comparisons require the same blocked folds")
    train={}
    cache=Path("cache_common")
    features=Path("features_common")
    for (folder,file),(_,labels) in data.items():
        raw,x=ridge_fit.load_features(cache/folder/(file+".npz"),features/folder/(file+".npy"))
        seed=int.from_bytes(sha256(file.encode()).digest()[:4],"little")
        train[folder,file]=ridge_fit.samples(raw,x,labels,seed)
    all_comparisons={}
    same_top=json.loads((new/"candidate_model.json").read_text())["variant"]==patch_point["mode"]
    if same_top:
        model=json.loads((new/"candidate_model.json").read_text())
        same_top=model["threshold"]==patch_point["threshold"] and model["nms_iou"]==patch_point["nms"]
    if same_top:
        all_comparisons["patch"]=compact(json.loads((new/"out_of_fold"/"metrics.json").read_text()))
    else:
        args.cache,args.features=Path("cache_patch"),Path("features_patch")
        patch_models=json.loads((new/"fold_models.json").read_text())
        models=[m[patch_point["mode"]] for m in patch_models]
        for model in models:
            model.update(threshold=patch_point["threshold"],nms_iou=patch_point["nms"])
        all_comparisons["patch"]=compact(fit_patch.score_output(args,data,lambda k:models[fold_map[k]],args.output/"patch"))
    unique={row["mode"] for row in targets.values()}
    baseline_models={mode:[ridge_fit.fit_model(mode,[s for key,s in train.items() if fold_map[key]!=i]) for i in range(len(folds))] for mode in sorted(unique)}
    for name,setting in targets.items():
        models=baseline_models[setting["mode"]]
        for model in models:
            model.update(threshold=setting["threshold"],nms_iou=setting["nms"])
        metrics=ridge_fit.score_predictions(data,lambda key:models[fold_map[key]],cache,features,args.output/name)
        all_comparisons[name]=compact(metrics)
    ridge_fit.write_json(args.output/"comparison.json",all_comparisons)
    print({k:p(row) for k,row in settings.items()},flush=True)


if __name__=="__main__":
    main()
