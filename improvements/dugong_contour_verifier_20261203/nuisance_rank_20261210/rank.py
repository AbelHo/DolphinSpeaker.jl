"""Fit the two matched-pair classifiers and an independent exemplar contrast bank."""
from collections import Counter
from dataclasses import dataclass
import os
import time

import joblib
import numpy as np
from sklearn.cluster import MiniBatchKMeans
from sklearn.ensemble import HistGradientBoostingClassifier
from threadpoolctl import threadpool_limits

from inputs import (ROLES, SEED, TAGS, TEMPLATE_SEED, Role, digest, read, source_boxes, verify_or_write)
from common import atomic_npz
from morphology import NT,NF


SIMPLE = ("matched_old","morphology","templates")
NEW_SCORES = SIMPLE+("morph_fusion","template_fusion")
MODEL_ARGS = dict(max_iter=190,max_leaf_nodes=15,max_depth=6,min_samples_leaf=36,l2_regularization=5.,
                  learning_rate=.055,early_stopping=False,random_state=SEED)
SHIFTS = ((0,0),(-1,0),(1,0),(0,-1),(0,1))


@dataclass
class Candidate:
    boxes: np.ndarray
    previous: dict
    previous_types: dict
    raw: dict
    source: dict


def row_stack(rows):
    return {k:np.concatenate([m[k] for m in rows]) for k in rows[0]}


def feature_data(role,out,identity,freeze):
    dest=role.features(out)
    expected=dict(identity=identity,proposals_sha256=digest(role.path),features_sha256=freeze,
                  role=role.generator,group=role.group,arrays_sha256=digest(dest))
    if read(dest.with_suffix(".json"))!=expected:
        raise ValueError(f"Nuisance feature checkpoint differs: {dest}")
    with np.load(dest,allow_pickle=False) as archive:
        array={k:archive[k] for k in archive.files}
    return array,expected["arrays_sha256"]


def normalize(x):
    return (x/np.maximum(np.linalg.norm(x,axis=1,keepdims=True),1e-6)).astype(np.float32)


def patch_values(patches):
    return np.maximum(patches.astype(np.float32)/3.-2.5,0.)


def fit_bank(sample,weights):
    data=normalize(patch_values(sample["patch"]))
    centers=[]
    for cls in (0,1,-1):
        mask=sample["y"]==cls
        count=int(mask.sum())
        if count<4:
            raise ValueError(f"Too few fitting-date templates for class {cls}: {count}")
        n=min(16,count)
        group=MiniBatchKMeans(n_clusters=n,batch_size=512,max_iter=70,n_init=3,
                              random_state=TEMPLATE_SEED,reassignment_ratio=.005)
        group.fit(data[mask],sample_weight=weights[mask])
        centers.append(normalize(group.cluster_centers_))
    return centers


def translate(values,dt,df):
    patches=values.reshape(-1,NT,NF)
    shifted=np.zeros_like(patches)
    a,b=max(0,-dt),min(NT,NT-dt)
    c,d=max(0,-df),min(NF,NF-df)
    shifted[:,a+dt:b+dt,c+df:d+df]=patches[:,a:b,c:d]
    return shifted.reshape(-1,NT*NF)


def template_scores(patches,bank):
    values=patch_values(patches)
    best=np.full((len(values),len(bank)), -np.inf,np.float32)
    for dt,df in SHIFTS:
        query=normalize(translate(values,dt,df))
        for i,prototypes in enumerate(bank):
            similarity=query @ prototypes.T
            # Two centers reduce accidental nearest-neighbor peaks.
            top=np.partition(similarity,-2,axis=1)[:,-2:].mean(axis=1)
            best[:,i]=np.maximum(best[:,i],top-.018*(abs(dt)+abs(df)))
    return np.maximum(best[:,0],best[:,1])-best[:,2]


def weights_for(sample):
    w=sample["weights"].astype(np.float64)
    y=sample["y"]
    base=[w[y==i].sum() for i in (0,1)]
    if min(base)<=0 or w[y<0].sum()<=0:
        raise ValueError("Missing a supervised class in this rotation")
    for k in (0,1):
        w[y==k]*=(max(base)/base[k])**.5
    w[y<0]*=1.25*w[y>=0].sum()/w[y<0].sum()
    return w/np.mean(w)


def fit_samples(out,regions,inventory,rotation,freeze):
    group_pair=ROLES[rotation]["fit"]
    sources,arrays={},[]
    for group in group_pair:
        partner,=set(group_pair)-{group}
        for reg in regions[group]:
            role=Role(partner,group,reg.key)
            data,sha=feature_data(role,out,inventory["recordings"][reg.key],freeze)
            if len(data["y"]):
                arrays.append(data)
            sources[reg.key]=dict(generator=partner,features_sha256=sha)
    return row_stack(arrays),sources


def fit_one(out,rotation,regions,inventory,freeze,protocol_sha):
    dest=out/"fits"/rotation/"models.joblib"
    meta=dest.with_suffix(".json")
    sample,sources=fit_samples(out,regions,inventory,rotation,freeze)
    expected=dict(rotation=rotation,fitting=list(ROLES[rotation]["fit"]),calibration=ROLES[rotation]["calibration"],
                  held=rotation,feature_sha256=freeze,experiment_sha256=protocol_sha,inputs=sources)
    if dest.exists() and meta.exists():
        payload=read(meta)
        if any(payload[k]!=v for k,v in expected.items()) or payload["model_sha256"]!=digest(dest):
            raise ValueError(f"Nuisance fit has changed: {dest}")
        return joblib.load(dest),digest(dest)
    then=time.monotonic()
    w=weights_for(sample)
    old=HistGradientBoostingClassifier(**MODEL_ARGS)
    new=HistGradientBoostingClassifier(**MODEL_ARGS)
    labels=sample["y"]>=0
    with threadpool_limits(limits=4):
        old.fit(sample["old"],labels,sample_weight=w)
        new.fit(np.column_stack((sample["old"],sample["new"])),labels,sample_weight=w)
        bank=fit_bank(sample,w)
    payload=dict(old=old,new=new,bank=bank)
    dest.parent.mkdir(parents=True,exist_ok=True)
    pending=dest.with_suffix(".partial.joblib")
    joblib.dump(payload,pending)
    os.replace(pending,dest)
    sha=digest(dest)
    counts=Counter(map(int,sample["y"]))
    verify_or_write(meta,dict(expected,model_sha256=sha,class_rows={str(k):v for k,v in counts.items()},
                               weighted_totals={str(k):float(w[sample["y"]==k].sum()) for k in counts}))
    print(f"fit {rotation}: {len(w)} rows ({counts}) in {time.monotonic()-then:.2f}s",flush=True)
    return payload,sha


def input_records(out,role,identity,freeze):
    stored,feature_sha=feature_data(role,out,identity,freeze)
    boxes=source_boxes(role,identity)
    prior={}
    subtype={}
    source=dict(new_features=feature_sha,proposals=digest(role.path),previous={})
    for tag in TAGS:
        folder=role.prior_root(tag)
        calibration=read(folder/"calibration.json")
        choice=calibration["selected"]
        path=role.prior_scores(tag)
        trace=read(path.with_suffix(".receipt.json"))
        if (trace["proposal_sha256"]!=source["proposals"] or trace["recording"]!=identity
                or trace["model_manifest_sha256"]!=calibration["model_manifest_sha256"]
                or choice not in trace["arms"]):
            raise ValueError(f"Archived score receipt mismatched: {path}")
        with np.load(path,allow_pickle=False) as result:
            prior[tag]=result[choice].astype(np.float64)
            subtype[tag]=result[f"type_{choice}"]
        source["previous"][tag]=dict(sha256=digest(path),arm=choice,
                                    calibration=digest(folder/"calibration.json"))
    p=role.old_features
    old_receipt=read(p.with_suffix(".receipt.json"))
    if old_receipt["source_recording"]!=identity or old_receipt["proposal_sha256"]!=source["proposals"]:
        raise ValueError(f"Old features do not share the identical pool: {p}")
    with np.load(p,allow_pickle=False) as archived:
        old=archived["features"]
    source["old_features"]=digest(p)
    if not all(len(x)==len(boxes) for x in (*prior.values(),old,stored["new"],stored["patch"])):
        raise ValueError(f"Feature and score shapes differ for {role.key}")
    return boxes,old,stored["new"],stored["patch"],prior,subtype,source


def score_one(out,role,identity,freeze,model,model_sha):
    box,old,new,patch,prior,types,source=input_records(out,role,identity,freeze)
    path=out/"scores"/role.rotation/role.group/f"{role.key}.npz"
    meta=path.with_suffix(".json")
    expected=dict(source,model_sha256=model_sha)
    if path.exists() and meta.exists():
        if read(meta)!=dict(expected,raw_scores_sha256=digest(path)):
            raise ValueError(f"Score cache changed at {path}")
        with np.load(path,allow_pickle=False) as payload:
            raw={key:payload[key] for key in SIMPLE}
    else:
        if len(box):
            with threadpool_limits(limits=4):
                raw=dict(matched_old=model["old"].predict_proba(old)[:,1],
                         morphology=model["new"].predict_proba(np.column_stack((old,new)))[:,1],
                         templates=template_scores(patch,model["bank"]))
        else:
            raw={key:np.empty(0) for key in SIMPLE}
        atomic_npz(path,**raw)
        verify_or_write(meta,dict(expected,raw_scores_sha256=digest(path)))
    return Candidate(box,prior,types,raw,dict(expected,raw_scores_sha256=digest(path)))
