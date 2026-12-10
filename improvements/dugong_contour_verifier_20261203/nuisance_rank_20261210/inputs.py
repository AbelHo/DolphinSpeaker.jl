"""Verified recording roles, candidate schemas, and matched weak pairs."""
from dataclasses import dataclass
from pathlib import Path
import json
import sys

import numpy as np
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE.parent/"assembly_20261210")]
from common import ARTIFACTS, CONFIG, GROUPS, KINDS, OLD, SR, digest, receipt, verify_or_write
from evidence import FEATURES
from data import META, metadata
from fit_data import boxes_of, assign, UNCERTAIN
from morphology import NAMES

OUT = ARTIFACTS/HERE.name
ASSEMBLY = ARTIFACTS/"assembly_20261210"
FLOOR = .075
SEED = 20261210
TEMPLATE_SEED = 20261211
TAGS = ("box-only","raven-20261209-corrected")
ROLES = CONFIG["rotations"]


@dataclass(frozen=True)
class Role:
    generator: str
    group: str
    key: str

    @property
    def fitting(self):
        return len(self.generator) == 1

    @property
    def path(self):
        return ARTIFACTS/"generators"/self.generator/"proposals"/self.group/f"{self.key}.npz"

    @property
    def rotation(self):
        if self.fitting:
            raise ValueError("Singleton roles have no unique rotation")
        return next(name for name,item in ROLES.items() if item["fit"] == self.generator)

    def features(self,out):
        return out/"features"/self.generator/f"{self.key}.npz"

    def prior_root(self,tag):
        return ARTIFACTS/"verifiers"/tag/f"floor-{FLOOR:g}"/self.rotation

    def prior_scores(self,tag):
        return self.prior_root(tag)/"scores"/self.group/f"{self.key}.npz"

    @property
    def old_features(self):
        return self.prior_root(TAGS[0])/"inference_features"/self.group/f"{self.key}.npz"


def read(path):
    return json.loads(path.read_text())


def for_record(group,key):
    generators=set()
    for held, item in ROLES.items():
        if group in item["fit"]:
            partner,=set(item["fit"])-{group}
            generators.add(partner)
        if group in (held,item["calibration"]):
            generators.add(item["fit"])
    if len(generators)!=4 or any(group in g for g in generators):
        raise ValueError(f"Invalid roles for {group}, {generators}")
    return [Role(g,group,key) for g in sorted(generators)]


def source_boxes(role,identity):
    path=role.path
    root=path.parents[1]
    assert role.group not in role.generator
    lineage=read(root/"lineage.json")
    if (set(lineage["generator_groups"])!=set(role.generator) or lineage["audio_group"]!=role.group
            or read(path.with_suffix(".input.json"))!=identity):
        raise ValueError(f"Generator or recording lineage changed: {path}")
    with np.load(path,allow_pickle=False) as p:
        boxes=p["reduced"]
    return boxes[boxes[:,4]>=FLOOR]


def feature_freeze(out,inventory):
    external = [HERE.parent/"common.py", HERE.parent/"protocol.json", HERE.parent/"fit_data.py",
                OLD/"precision_followup/evidence.py", OLD/"precision_followup/data.py"]
    files=[HERE/name for name in ("PROTOCOL.md","morphology.py","inputs.py","features_cache.py")] + external
    spec=dict(schema="dugong-nuisance-features-v1",seed=SEED,template_seed=TEMPLATE_SEED,floor=FLOOR,
              source_sha256={str(p.relative_to(HERE.parent.parent)):digest(p) for p in files},
              inventory_sha256=receipt(inventory),prior=list(META+FEATURES),new=list(NAMES))
    verify_or_write(out/"FEATURE_FREEZE.json",spec)
    return digest(out/"FEATURE_FREEZE.json")


def matching_axes(boxes,new):
    dur=np.maximum(.018,boxes[:,1]-boxes[:,0])
    mid=np.maximum(250,boxes[:,2:4].mean(axis=1))
    bandwidth=np.maximum(90,boxes[:,3]-boxes[:,2])
    conf=boxes[:,4].clip(.02,.98)
    return np.column_stack((np.log(mid)/.44,np.log(dur)/.52,np.log(bandwidth)/.66,
                            np.log(conf/(1-conf))/.85,new[:,0]/6.0))


def fit_rows(record,boxes,new,identity_seed):
    rng=np.random.default_rng(SEED+identity_seed)
    archived=record.targets
    truth=boxes_of(archived)
    unknown=boxes_of([x for x in record.labels if x.kind not in (*KINDS,"checkpoint")])
    target,status=assign(boxes,truth,unknown,np.empty((0,4)))
    # Any other label in the local time interval also masks a weak negative,
    # even if it had no joint spectral overlap in assign().
    background=(target<0)&(status!=UNCERTAIN)
    for other in unknown:
        background &= (boxes[:,0] >= other[1]) | (boxes[:,1] <= other[0])
    eligible=np.flatnonzero(background)
    weight=np.zeros(len(boxes))
    outcomes=np.full(len(boxes),-1,np.int8)
    norm=matching_axes(boxes,new)
    tree=cKDTree(norm[eligible]) if len(eligible) else None
    for i,ref in enumerate(archived):
        can=np.flatnonzero(target==i)
        if not len(can):
            continue
        a,b,low,high=boxes[can,:4].T
        tiou=(np.minimum(b,ref.end)-np.maximum(a,ref.start))/(np.maximum(b,ref.end)-np.minimum(a,ref.start))
        fiou=(np.minimum(high,ref.high)-np.maximum(low,ref.low))/(np.maximum(high,ref.high)-np.minimum(low,ref.low))
        can=can[np.argsort(-(tiou*fiou),kind="stable")[:4]]
        outcomes[can]=KINDS.index(ref.kind)
        weight[can]=1/len(can)
        if tree is not None:
            k=min(len(eligible),8)
            for j in can:
                _,neighbors=tree.query(norm[j],k=k)
                weight[eligible[np.atleast_1d(neighbors)]] += .50*weight[j]/k
    if len(eligible):
        k=min(len(eligible),24)
        weight[rng.choice(eligible,k,replace=False)] += .24/k
    chosen=np.flatnonzero(weight>0)
    return chosen,outcomes[chosen],weight[chosen].astype(np.float32)
