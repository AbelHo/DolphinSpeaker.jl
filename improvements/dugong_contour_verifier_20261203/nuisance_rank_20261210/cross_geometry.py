"""Post-freeze component check with the already fixed geometry rule and archived scores."""
from collections import defaultdict

import numpy as np

from inputs import ARTIFACTS, GROUPS, HERE, OUT, ROLES, TAGS, Role, digest, read
from common import april, dump
from replay_rank import RATES, assembly, events, masks_for, original_cut, raw_ceiling
from check import archived_ranks
from replay import scored, summarize
from metrics import calibrate


def main():
    records,regions,inventory=april(ARTIFACTS)
    outputs, calibration={}, {}
    for tag in TAGS:
        files=defaultdict(list)
        freeze={}
        # Preserve score and detector geometry. Only the direct-anchor
        # grouping changes. Learn each new F2 cut on its rotation's
        # existing disjoint calibration group.
        for group in GROUPS:
            cal=ROLES[group]["calibration"]
            raw=[]
            for g in (group,cal):
                for region in regions[g]:
                    key=region.key
                    role=Role(ROLES[group]["fit"],g,key)
                    candidate,_,_=archived_ranks(OUT,role)
                    geo=assembly(role,digest(role.path))
                    item=events(records[key],candidate,candidate.previous[tag],"geometry",geo,tag)
                    if g==cal:
                        raw.append(item)
                    else:
                        files["geometry"].append(item)
            method=calibrate(scored(raw))["operating_points"]
            freeze[group]=dict(profiles={"geometry":dict(saved_f2=original_cut(group,tag),
                                                        calibrated_f2=method["f2"])})
        pts={}
        for profile in (*RATES,"saved_f2","calibrated_f2"):
            mask=masks_for(files["geometry"],"geometry",profile,freeze)
            pts[profile]={str(iou):summarize(files["geometry"],mask,iou)[0] for iou in (.30,.50)}
        calibration[tag]=freeze
        outputs[tag]=dict(metrics=pts,band_ceiling=raw_ceiling(files["geometry"]))
    path=OUT/"CROSSED_GEOMETRY.json"
    dump(path,dict(scope="post-freeze component comparison, no parameter changes",results=outputs,
                   calibrations=calibration, frozen_rank_sha256=digest(OUT/"RANK_FREEZE.json"),
                   source=digest(HERE/"cross_geometry.py")))
    for tag,r in outputs.items():
        print(tag,[(p,r["metrics"][p]["0.3"]["tp"]) for p in RATES])


if __name__=="__main__":
    main()
