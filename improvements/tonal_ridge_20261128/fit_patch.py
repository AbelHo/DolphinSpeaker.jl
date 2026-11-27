"""Fit compact local acoustic rankers and replay with the original event scorer."""
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
from unittest.mock import patch as replace_attribute

import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier

import fit as common
from event import counts, intervals
from fit_seeded import TRAINING_SEED
from labels import POLICY_VERSION,TARGETS
from patch import PATCH_FEATURES
from rank import FEATURES,FIRST_CONTEXT,feature_matrix,predict
from run_job import log_error


ALL_FEATURES = FEATURES + PATCH_FEATURES
FOLD_MODES = ("shortlisted_ridge", "path_only", "ridge_plus_path", "context_plus_path")
THRESHOLDS = np.arange(-9.0,7.01,.25)
PATH_START = len(FEATURES)
NMS_VALUES = common.NMS_VALUES
TREE_PARAMS = dict(common.HIST_PARAMS, max_iter=96, min_samples_leaf=30, random_state=TRAINING_SEED)


def load_patch_features(raw_path, features_path):
    """Cache the ranking matrix in time order alongside canonical proposals."""
    if features_path.exists():
        cached = np.load(features_path,mmap_mode="r")
        split = len(common.COLUMNS)
        if cached.shape[1] == split+len(ALL_FEATURES):
            return cached[:,:split],cached[:,split:]
    with np.load(raw_path,allow_pickle=False) as cache:
        raw, patches = cache["rows"],cache["patch"]
    idx = np.argsort(raw[:,0],kind="stable")
    x, acoustic = feature_matrix(raw[idx])
    features = np.column_stack((acoustic,patches[idx])).astype(np.float32)
    features_path.parent.mkdir(parents=True,exist_ok=True)
    temp = features_path.with_suffix(".part")
    with temp.open("wb") as stream:
        np.save(stream,np.column_stack((x,features)),allow_pickle=False)
    temp.replace(features_path)
    return x, features


def indices(mode):
    if mode=="shortlisted_ridge":
        return np.arange(FIRST_CONTEXT)
    path = np.arange(PATH_START,len(ALL_FEATURES))
    if mode=="path_only":
        return path
    context = len(FEATURES) if mode=="context_plus_path" else FIRST_CONTEXT
    return np.r_[np.arange(context),path]


def fit_model(mode, training):
    x, y, weights = (np.concatenate(chunks) for chunks in zip(*(row[:3] for row in training)))
    weights = weights.astype(np.float64)
    weights[y] *= .7 * weights[~y].sum() / weights[y].sum()
    weights /= weights.mean()
    columns = indices(mode)
    samples = x[:,columns]
    estimator = HistGradientBoostingClassifier(**TREE_PARAMS)
    estimator.fit(samples,y,sample_weight=weights)
    trees = []
    for (tree,) in estimator._predictors:
        trees.append([[(-1 if node["is_leaf"] else int(columns[node["feature_idx"]])),
                       float(node["num_threshold"]),int(node["left"]),int(node["right"]),float(node["value"])]
                      for node in tree.nodes])
    model = dict(mode="histogram",variant=mode,intercept=float(estimator._baseline_prediction.item()),trees=trees)
    np.testing.assert_allclose(predict(model,x[:2000]),estimator.decision_function(samples[:2000]),atol=1e-11)
    return model


def hard_examples(raw, matrix, labels, seed):
    target_labels = [l for l in labels if l.kind in TARGETS]
    target, overlap = common.candidate_supervision(raw,target_labels)
    best = target>=0
    weight=np.zeros(len(raw),np.float32)
    counts_per_source={}
    # Joint close temporal and time-frequency matches give each positive row
    # meaningful supervision while avoiding domination by many duplicative ridges.
    for i, label in enumerate(target_labels):
        eligible=np.flatnonzero(target==i)
        best_matches=eligible[np.argsort(-overlap[eligible],kind="stable")[:9]]
        if len(best_matches):
            weight[best_matches]=(1+overlap[best_matches])*(1.15 if label.faint else 1)/len(best_matches)
            counts_per_source[label.selection]=len(best_matches)
    ignore = best.copy()
    times = raw[:,0].copy()
    explicit_negative = np.zeros(len(raw),bool)
    for label in labels:
        if label.kind not in (TARGETS|{"ambiguous","harmonic","boat","pulse"}):
            continue
        l=np.searchsorted(times,label.start-4.6)
        r=np.searchsorted(times,label.end)
        overlap_seconds=np.minimum(raw[l:r,1],label.end)-np.maximum(raw[l:r,0],label.start)
        if label.kind in {"boat","pulse"}:
            explicit_negative[l:r] |= overlap_seconds >= .035
        else:
            ignore[l:r] |= overlap_seconds >= .015
    candidates=np.flatnonzero(~ignore)
    # Hardest candidates are plausible under either the old acoustic score or
    # the new path test. Each background stratum remains represented.
    old=matrix[candidates,FEATURES.index("ridge_strength")]
    p=matrix[candidates,PATH_START:]
    oriented = p[:,0]+.46*p[:,2]+5*p[:,4]+2*p[:,10]+.40*p[:,17]-1.05*p[:,6]-.52*p[:,7]
    hard = np.maximum(old,oriented)
    rng=np.random.default_rng(seed)
    for lo,hi,limit in ((-1e6,12,150),(12,14,240),(14,16,320),(16,18,450),
                        (18,21,600),(21,25,650),(25,1e6,750)):
        idx=candidates[(hard>=lo)&(hard<hi)]
        chosen=rng.choice(idx,min(limit,len(idx)),replace=False)
        if len(chosen):
            weight[chosen]=min(20.,len(idx)/len(chosen))
    weight[(~ignore)&explicit_negative] = np.maximum(weight[(~ignore)&explicit_negative],6)
    select=weight>0
    return matrix[select],best[select],weight[select],len(counts_per_source),int(np.count_nonzero(weight[~best]))


def build_data(keys,data,cache,features):
    train={}
    for key in keys:
        folder,file=key
        raw,matrix=load_patch_features(cache/folder/(file+".npz"),features/folder/(file+".npy"))
        seed=int.from_bytes(sha256(file.encode()).digest()[:4],"little")
        train[key]=hard_examples(raw,matrix,data[key][1],seed)
        print(folder,file,len(raw),train[key][3],train[key][4],flush=True)
    return train


def score_fold_file(args):
    key, data, models, cache, features = args
    folder,file=key
    try:
        x, matrix = load_patch_features(cache/folder/(file+".npz"),features/folder/(file+".npy"))
        truth = intervals([l for l in data[1] if l.kind in TARGETS])
        out={}
        for variant, model in models.items():
            scores=predict(model,matrix)
            for nms in NMS_VALUES:
                rows, values=common.useful_predictions(x,matrix,model,scores,THRESHOLDS[0],nms)
                out[variant,nms]=[
                    common.prefix_counts(truth,rows,values,THRESHOLDS,tiou)
                    for tiou in (common.PRIMARY,common.SECONDARY)]
        return key,out
    except Exception as error:
        log_error("score April path-controlled fold",error,folder=folder,file=file)
        raise


def stats_for(data,paths,key,variant,nms,i):
    hours=sum(data[path][0] for path in paths)/3600
    return {name:counts(*map(int,np.sum([key[path][variant,nms][j][i] for path in paths],axis=0)),hours)
            for j,name in enumerate(("primary","secondary"))}


def f2(m):
    r,p=m["recall"] or 0,m["precision"] or 0
    return 5*r*p/(r+4*p) if r+p else 0


def pick_review(rows):
    return max(rows,key=lambda row:(f2(row["all"]["primary"]),row["all"]["primary"]["recall"]))


def score_output(args,data,get_model,path):
    # Use the original evaluation and publication code with this stage's
    # expanded features. Matching, IoU cuts and output schemas stay identical.
    with replace_attribute("fit.load_features",new=load_patch_features):
        return common.score_predictions(data,get_model,args.cache,args.features,path)


def train(args,data):
    folds=common.split_groups(data,args.folds)
    fold_map={key:i for i,keys in enumerate(folds) for key in keys}
    common.write_json(args.output/"splits.json",{str(i):[list(p) for p in keys] for i,keys in enumerate(folds)})
    variants=tuple(args.modes.split(","))
    samples=build_data(data,data,args.cache,args.features)
    results=[]
    for fold in range(len(folds)):
        fold_training=[s for k,s in samples.items() if fold_map[k]!=fold]
        results.append({v:fit_model(v,fold_training) for v in variants})
    common.write_json(args.output/"fold_models.json",results)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        tasks=[(key,value,results[fold_map[key]],args.cache,args.features) for key,value in data.items()]
        scores=dict(pool.map(score_fold_file,tasks))
    groups=defaultdict(list)
    for key in data:
        groups["all"].append(key)
        groups[key[0]].append(key)
        groups["pilot" if key[1]==common.PILOT else "other_files"].append(key)
    curve=[]
    for variant in variants:
        for nms in NMS_VALUES:
            for i,thresh in enumerate(THRESHOLDS):
                curve.append(dict(mode=variant,nms=nms,threshold=float(thresh),**{
                    k:stats_for(data,keys,scores,variant,nms,i) for k,keys in groups.items()
                    }))
    common.write_json(args.output/"cv_curve.json",curve)
    points=[pick_review([row for row in curve if row["mode"]==variant]) for variant in variants]
    common.write_json(args.output/"cv_ranked.json",points)
    selected=pick_review(curve)
    v=selected["mode"]
    high=dict(nms_iou=selected["nms"],threshold=selected["threshold"])
    for models in results:
        models[v].update(high)
    model=fit_model(v,list(samples.values()))
    model.update(high,train_folders=args.folders,features=list(ALL_FEATURES),
                 extractor="ridge_with_phase_path",scales=json.loads(Path("scales_common.json").read_text()),
                 label_policy=POLICY_VERSION,
                 event_matching=dict(primary_iou=common.PRIMARY,secondary_iou=common.SECONDARY,
                                     method="maximum one-to-one cardinality then maximum summed temporal IoU"),
                 cv_operating_point={k:value for k,value in selected.items() if k not in ("mode","nms","threshold")})
    common.write_json(args.output/"candidate_model.json",model)
    score_output(args,data,lambda key:results[fold_map[key]][v],args.output/"out_of_fold")
    score_output(args,data,lambda key:model,args.output/"refit")
    print(json.dumps(selected),flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("command",choices=("fit","evaluate"))
    p.add_argument("output",type=Path)
    p.add_argument("folders",nargs="+")
    p.add_argument("--cache",type=Path,default=Path("cache_patch"))
    p.add_argument("--features",type=Path,default=Path("features_patch"))
    p.add_argument("--model",type=Path)
    p.add_argument("--workers",type=int,default=7)
    p.add_argument("--folds",type=int,default=4)
    p.add_argument("--modes",default=",".join(FOLD_MODES))
    args=p.parse_args()
    from audio_compat import install
    install()
    data=common.load_data(args.folders,args.output)
    if args.command=="fit":
        train(args,data)
    else:
        model=json.loads(args.model.read_text())
        scores=score_output(args,data,lambda key:model,args.output)
        print(json.dumps({folder:r["results"] for folder,r in scores.items()}),flush=True)


if __name__=="__main__":
    main()
