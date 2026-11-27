"""File-blocked fitting and independent evaluation against Raven."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
from dataclasses import asdict
import hashlib
import json
from pathlib import Path
import time

import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression

from batch import ROOT
from event import counts, dedup, evaluate, intervals, iou_matrix, match
from labels import POLICY_VERSION, TARGETS, load
from rank import FEATURES, FIRST_CONTEXT, FIRST_RECURRENCE, feature_matrix, predict
from ridge import COLUMNS, VERSION
from run_job import log_error

PILOT = "20260411_020000.flac"
PRIMARY = 0.30
SECONDARY = 0.50
MODES = ("hand", "logistic", "hist_single", "hist_cross", "hist_context")
NMS_VALUES = (0.35, 0.55)
HIST_PARAMS = dict(max_iter=78, max_leaf_nodes=12, max_depth=4, learning_rate=0.10,
                   min_samples_leaf=32, l2_regularization=1.2, early_stopping=False)
HAND_THRESHOLDS = np.linspace(10, 28, 73)
LEARNED_THRESHOLDS = np.linspace(-12, 5, 69)


def write_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".part")
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    temporary.replace(path)


def write_csv(path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".part")
    with temporary.open("w", newline="") as output:
        writer = csv.DictWriter(output, fields)
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


def load_data(folders, out):
    data = {}
    for folder in folders:
        headers, labels, coverage = load(folder)
        write_json(out / "coverage" / f"{folder}.json", coverage)
        write_csv(out / "coverage" / f"{folder}_disposition.csv",
                  ("file", "selection", "start", "end", "low", "high", "kind", "faint", "note"),
                  (asdict(label) for file in headers for label in labels[file]))
        for file, header in headers.items():
            data[(folder,file)] = (header["seconds"], labels[file])
    return data


def load_features(raw_path, features_path):
    if features_path.exists():
        cached = np.load(features_path, mmap_mode="r")
        if cached.shape[1] == len(COLUMNS) + len(FEATURES):
            return cached[:, :len(COLUMNS)], cached[:, len(COLUMNS):]
    x, f = feature_matrix(np.load(raw_path, allow_pickle=False)["rows"])
    features_path.parent.mkdir(parents=True, exist_ok=True)
    temporary = features_path.with_suffix(".part")
    with temporary.open("wb") as stream:
        np.save(stream, np.column_stack((x, f)), allow_pickle=False)
    temporary.replace(features_path)
    return x, f


def candidate_supervision(rows, labels):
    """Favor training pairs consistent in frequency and time."""
    target = np.full(len(rows), -1, np.int32)
    quality = np.zeros(len(rows), np.float32)
    times = rows[:,0].copy()
    for i, label in enumerate(labels):
        a = label.start
        b = label.end
        lo = np.searchsorted(times, a-4.6)
        hi = np.searchsorted(times, b)
        view = rows[lo:hi]
        overlap = np.maximum(0, np.minimum(view[:,1], b) - np.maximum(view[:,0], a))
        iou = overlap / (np.maximum(view[:,1],b) - np.minimum(view[:,0],a))
        frequency_ok = (view[:,4] >= label.low - 110) & (view[:,4] <= label.high + 110)
        accepted = (iou >= PRIMARY) & frequency_ok & (iou > quality[lo:hi])
        target[lo:hi][accepted] = i
        quality[lo:hi][accepted] = iou[accepted]
    return target, quality


def samples(rows, features, labels, seed):
    target_labels = [l for l in labels if l.kind in TARGETS]
    target, quality = candidate_supervision(rows, target_labels)
    weight = np.zeros(len(rows), np.float32)
    npos = 0
    for index in range(len(target_labels)):
        eligible = np.flatnonzero(target == index)
        chosen = eligible[np.argsort(-quality[eligible], kind="stable")[:10]]
        if len(chosen):
            weight[chosen] = (1 + quality[chosen]) / len(chosen)
            npos += len(chosen)
    ignore = target >= 0
    times = rows[:,0].copy()
    for label in labels:
        if label.kind not in TARGETS | {"ambiguous", "harmonic"}:
            continue
        lo = np.searchsorted(times, label.start-4.6)
        hi = np.searchsorted(times, label.end)
        view = rows[lo:hi]
        overlap = np.minimum(view[:,1], label.end) - np.maximum(view[:,0],label.start)
        ignore[lo:hi][overlap >= 0.015] = True
    options = np.flatnonzero(~ignore)
    rng = np.random.default_rng(seed)
    rank = features[options, FEATURES.index("ridge_strength")]
    for low, high, k in ((-100,11.5,180), (11.5,12.5,200), (12.5,13.5,250),
                         (13.5,14.5,350), (14.5,16,550), (16,18,650), (18,200,950)):
        subset = options[(rank >= low) & (rank < high)]
        chosen = rng.choice(subset, min(k,len(subset)), replace=False)
        if len(chosen):
            weight[chosen] = min(25.0, len(subset) / len(chosen))
    keep = weight > 0
    return features[keep], target[keep] >= 0, weight[keep], npos


def fit_model(mode, training):
    if mode == "hand":
        return dict(mode=mode)
    x, y, weights = (np.concatenate(chunks) for chunks in zip(*(row[:3] for row in training)))
    weights = weights.astype(np.float64)
    weights[y] *= 0.7 * weights[~y].sum() / weights[y].sum()
    weights /= weights.mean()
    if mode == "logistic":
        n = FIRST_CONTEXT
        x = x[:,:n]
        center = x.mean(axis=0, dtype=np.float64)
        spread = np.maximum(1e-5, x.std(axis=0,dtype=np.float64))
        model = LogisticRegression(max_iter=400, C=1.0)
        model.fit((x-center)/spread, y, sample_weight=weights)
        return dict(mode=mode, n_features=n, mean=center.tolist(), std=spread.tolist(),
                    coefficients=model.coef_[0].tolist(), intercept=float(model.intercept_[0]))
    n_features = {"hist_single":FIRST_CONTEXT, "hist_cross":FIRST_RECURRENCE, "hist_context":len(FEATURES)}[mode]
    estimator = HistGradientBoostingClassifier(**HIST_PARAMS)
    estimator.fit(x[:,:n_features],y,sample_weight=weights)
    trees = []
    for (tree,) in estimator._predictors:
        nodes = tree.nodes
        trees.append([[(-1 if node["is_leaf"] else int(node["feature_idx"])), float(node["num_threshold"]),
                       int(node["left"]), int(node["right"]), float(node["value"])] for node in nodes])
    result = dict(mode="histogram", variant=mode, n_features=n_features,
                  intercept=float(estimator._baseline_prediction.item()), trees=trees)
    np.testing.assert_allclose(predict(result, x[:3000]), estimator.decision_function(x[:3000,:n_features]), atol=1e-11)
    return result


def split_groups(data, nfolds):
    files = sorted(data, key=lambda key: (-sum(row.kind in TARGETS for row in data[key][1]), key))
    folds = [[] for _ in range(nfolds)]
    positives = np.zeros(nfolds)
    for key in files:
        i = min(range(nfolds), key=lambda k: (positives[k]+3*len(folds[k]), k))
        folds[i].append(key)
        positives[i] += sum(row.kind in TARGETS for row in data[key][1])
    return folds


def useful_predictions(raw, features, model, scores=None, minimum=None, nms=None):
    scores = predict(model, features) if scores is None else scores
    minimum = model["threshold"] if minimum is None else minimum
    nms = model["nms_iou"] if nms is None else nms
    ids = dedup(raw, scores, minimum, nms)
    return raw[ids], scores[ids]


def prefix_counts(truth, pred, scores, thresholds, tiou):
    """Compute maximum-cardinality match counts for all score prefixes."""
    result = np.zeros((len(thresholds),3),np.int64)
    negative_scores = -scores
    prefix_sizes = np.searchsorted(negative_scores, -thresholds, side="right")
    result[:,1] = prefix_sizes
    result[:,2] = len(truth)
    if len(truth) == 0 or len(pred) == 0:
        return result
    by_time = np.argsort(pred[:,0],kind="stable")
    times = pred[by_time,0]
    edges = defaultdict(list)
    for i,(a,b) in enumerate(truth):
        lo = np.searchsorted(times, a - 4.6)
        hi = np.searchsorted(times, b)
        candidates = by_time[lo:hi]
        values = iou_matrix(truth[i:i+1], pred[candidates,:2])[0]
        for j in candidates[values >= tiou]:
            edges[j].append(i)
    used = {}
    def augment(j, visited):
        for label in edges.get(j, ()):
            if label in visited:
                continue
            visited.add(label)
            if label not in used or augment(used[label], visited):
                used[label] = j
                return True
        return False
    pc = np.zeros(len(pred) + 1,np.int32)
    matched = 0
    for pred_i in sorted(edges):
        if augment(pred_i,set()):
            matched += 1
            pc[pred_i+1] = matched
    np.maximum.accumulate(pc,out=pc)
    result[:,0] = pc[prefix_sizes]
    result[:,1:] -= result[:,[0]]
    return result


def score_file(task):
    key, data, fold, models, cache, feat = task
    folder, filename = key
    try:
        x, matrix = load_features(cache/folder/(filename+".npz"), feat/folder/(filename+".npy"))
        truth = intervals([l for l in data[1] if l.kind in TARGETS])
        output = {}
        for mode, model in models.items():
            thresholds = HAND_THRESHOLDS if mode == "hand" else LEARNED_THRESHOLDS
            score = predict(model, matrix)
            for nms in NMS_VALUES:
                rows, scores = useful_predictions(x, matrix, model, score, thresholds[0], nms)
                output[mode,nms] = (prefix_counts(truth,rows,scores,thresholds,PRIMARY),
                                    prefix_counts(truth,rows,scores,thresholds,SECONDARY))
        return key, fold, output
    except Exception as error:
        log_error("score blocked fold", error, file=filename, folder=folder, fold=fold)
        raise


def timing_summary(errors):
    if not errors:
        return {}
    quantities = np.asarray(errors)
    return {name: dict(median=float(np.median(column)),
                       median_absolute=float(np.median(abs(column))),
                       p90_absolute=float(np.percentile(abs(column),90)))
            for name,column in zip(("onset_error_s","offset_error_s","iou"),quantities.T)}


def sum_counts(values, total_hours):
    return counts(*(sum(m[k] for m in values) for k in ("tp","fp","fn")), total_hours)


def breakdown(groups):
    return {k: dict(rows=groups[k,"rows"], matched=groups[k,"matched"],
                    recall=groups[k,"matched"]/groups[k,"rows"])
            for k in sorted({k for k,_ in groups}) if groups[k,"rows"]}


def score_predictions(data, get_model, cache, feat, out, predictions=True):
    summary = defaultdict(list)
    for (folder, file), (seconds, labels) in data.items():
        model = get_model((folder,file))
        raw, x = load_features(cache/folder/(file+".npz"), feat/folder/(file+".npy"))
        rows, scores = useful_predictions(raw,x,model)
        primary, groups, timing, matches, aux = evaluate(rows,labels,seconds,PRIMARY)
        secondary, other, times, _, secondary_aux = evaluate(rows,labels,seconds,SECONDARY)
        truth = [label for label in labels if label.kind in TARGETS]
        paired = {j:(truth[i].selection,v) for i,j,v in matches}
        matched_set = {i for i,_,_ in matches}
        if predictions:
            fields = ("file","start","end","low","high","center","score","scale","channel","raven","iou")
            write_csv(out/"predictions"/folder/(file+".csv"), fields,
                      (dict(file=file, start=float(p[0]), end=float(p[1]), low=float(p[2]), high=float(p[3]),
                            center=float(p[4]), score=float(s), scale=int(p[12]), channel=int(p[13])+1,
                            raven=paired.get(i,("", ""))[0], iou=paired.get(i,("", ""))[1])
                       for i,(p,s) in enumerate(zip(rows,scores))))
            write_csv(out/"misses"/folder/(file+".csv"),
                      ("file", "selection", "start", "end", "low", "high", "kind", "faint", "note"),
                      (asdict(l) for i,l in enumerate(truth) if i not in matched_set))
        row=dict(file=file,primary=primary,secondary=secondary,primary_types=breakdown(groups),
                 secondary_types=breakdown(other),primary_timing=timing_summary(timing),
                 secondary_timing=timing_summary(times),primary_aux=aux,secondary_aux=secondary_aux,
                 proposals=len(raw),details=dict(primary_groups=groups,secondary_groups=other,
                                                 primary_errors=timing,secondary_errors=times))
        summary[folder].append(row)
    report = {}
    for folder, reports in summary.items():
        report[folder] = dict(files=len(reports), results={})
        hours = sum(row["primary"]["hours"] for row in reports)
        for k in ("primary","secondary"):
            group_sum = Counter()
            for row in reports:
                group_sum.update(row["details"][k+"_groups"])
            report[folder]["results"][k] = dict(
                sum_counts([row[k] for row in reports], hours),
                types=breakdown(group_sum),
                timing=timing_summary([value for row in reports for value in row["details"][k+"_errors"]]),
                auxiliary={kind:{measure:sum(row[k+"_aux"][kind][measure] for row in reports)
                                 for measure in reports[0][k+"_aux"][kind]}
                           for kind in reports[0][k+"_aux"]},
            )
        report[folder]["by_file"] = [{k:v for k,v in row.items() if k != "details"} for row in reports]
    write_json(out/"metrics.json",report)
    return report


def utility(m):
    recall = m["recall"] or 0
    precision = m["precision"] or 0
    if recall > .90 and precision > .80:
        return (3, precision, recall)
    # Reward recall near target only when review burden plausibly allows use.
    if recall > .90:
        return (2, precision, recall)
    return (1, (1+4)*recall*precision/(4*precision+recall) if recall+precision else 0, recall)


def executable_sources():
    files = ("ridge.py", "event.py", "labels.py", "rank.py", "fit.py")
    return {name:hashlib.sha256(Path(name).read_bytes()).hexdigest() for name in files}


def fit(args, data):
    start = time.monotonic()
    folds = split_groups(data,args.folds)
    cv_map = {key:i for i,fold in enumerate(folds) for key in fold}
    write_json(args.output/"splits.json", {str(i):[list(key) for key in keys] for i,keys in enumerate(folds)})
    train = {}
    for key in data:
        folder, file = key
        raw, x = load_features(args.cache/folder/(file+".npz"),args.features/folder/(file+".npy"))
        train[key] = samples(raw,x,data[key][1],int.from_bytes(hashlib.sha256(file.encode()).digest()[:4],"little"))
        print(folder,file,len(raw),train[key][3],flush=True)
    modes = args.modes.split(",")
    fits = []
    for i, held in enumerate(folds):
        fits.append({mode:fit_model(mode,[train[key] for key in train if cv_map[key] != i]) for mode in modes})
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        tasks = [(key,data[key],cv_map[key],fits[cv_map[key]],args.cache,args.features) for key in data]
        fold_results = dict((key, trace) for key,_,trace in pool.map(score_file,tasks))
    indexed = {}
    for mode in modes:
        thresholds = HAND_THRESHOLDS if mode == "hand" else LEARNED_THRESHOLDS
        for nms in NMS_VALUES:
            for index,t in enumerate(thresholds):
                values = {}
                for name, subset in (("all",list(data)),("other_files",[k for k in data if k[1] != PILOT]),
                                     ("pilot",[k for k in data if k[1] == PILOT])):
                    if not subset:
                        continue
                    hours = sum(data[key][0]/3600 for key in subset)
                    ps = np.sum([fold_results[k][mode,nms][0][index] for k in subset],axis=0)
                    ss = np.sum([fold_results[k][mode,nms][1][index] for k in subset],axis=0)
                    values[name] = dict(primary=counts(*map(int,ps),hours), secondary=counts(*map(int,ss),hours))
                indexed[(mode,nms,float(t))] = values
    # Keep target-first operating points, and maximize F2 when recall-first
    # settings have prohibitive review volume.
    def choose_curve(items):
        passing = [item for item in items if utility(item[1]["all"]["primary"])[0] == 3]
        if passing:
            return max(passing, key=lambda item:utility(item[1]["all"]["primary"]))
        viable = [item for item in items if (item[1]["all"]["primary"]["recall"] or 0) > 0.9
                  and (item[1]["all"]["primary"]["precision"] or 0) >= .12]
        if viable:
            return max(viable,key=lambda item:utility(item[1]["all"]["primary"]))
        def f2(item):
            m = item[1]["all"]["primary"]
            r,p = m["recall"] or 0,m["precision"] or 0
            return (5*r*p/(4*p+r) if p+r else 0,r,p)
        return max(items,key=f2)
    candidates = list(indexed.items())
    best = [choose_curve([item for item in candidates if item[0][0] == mode]) for mode in modes]
    mode_nms_thresh, selected = choose_curve(candidates)
    mode, nms, threshold = mode_nms_thresh
    curve = [dict(mode=k[0],nms=k[1],threshold=k[2],**v) for k,v in indexed.items()]
    write_json(args.output/"cv_curve.json",curve)
    write_json(args.output/"cv_ranked.json",
               [dict(mode=k[0],nms=k[1],threshold=k[2],**v) for k,v in best])
    for f in fits:
        f[mode].update(nms_iou=nms,threshold=threshold)
    model = fit_model(mode, list(train.values()))
    with np.load(args.cache/next(iter(data))[0]/(next(iter(data))[1]+".npz"),allow_pickle=False) as stage_cache:
        scale_settings = json.loads(str(stage_cache["metadata"]))["scales"]
    model.update(threshold=threshold,nms_iou=nms,train_folders=args.folders,
                 features=list(FEATURES), event_matching=dict(primary_iou=PRIMARY, secondary_iou=SECONDARY,
                 method="maximum one-to-one cardinality then maximum summed temporal IoU"),
                 label_policy=POLICY_VERSION, scales=scale_settings, extractor_version=VERSION,
                 source_sha256=executable_sources(),cv_operating_point=selected)
    write_json(args.output/"candidate_model.json",model)
    score_predictions(data,lambda key:fits[cv_map[key]][mode],args.cache,args.features,args.output/"out_of_fold")
    score_predictions(data,lambda key:model,args.cache,args.features,args.output/"refit")
    print(json.dumps(dict(mode=mode,nms=nms, threshold=threshold, cv=selected, seconds=time.monotonic()-start)),flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("fit","evaluate"))
    parser.add_argument("output",type=Path)
    parser.add_argument("folders",nargs="+")
    parser.add_argument("--cache",type=Path,default=Path("cache"))
    parser.add_argument("--features",type=Path,default=Path("features"))
    parser.add_argument("--model",type=Path)
    parser.add_argument("--workers",type=int,default=5)
    parser.add_argument("--folds",type=int,default=4)
    parser.add_argument("--modes",default=",".join(MODES))
    args = parser.parse_args()
    data = load_data(args.folders,args.output)
    if args.command == "fit":
        fit(args,data)
    else:
        model = json.loads(args.model.read_text())
        if model["source_sha256"] != executable_sources():
            raise ValueError("Model/source freeze mismatch")
        report = score_predictions(data,lambda key:model,args.cache,args.features,args.output)
        print(json.dumps({folder:v["results"] for folder,v in report.items()}),flush=True)


if __name__ == "__main__":
    main()
