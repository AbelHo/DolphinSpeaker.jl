"""Lock the two-April training selection before the unopened June test."""
import argparse
import json
from pathlib import Path

from audio_compat import install
from fit import HIST_PARAMS, load_data, write_json
from fit_seeded import TRAINING_SEED
import fit_patch
from freeze import rank, refit, sha

APRIL_FOLDERS = ["D1_080426","D1_120426"]
SOURCES = (
    "audio_compat.py","batch.py","ridge.py","rank.py","event.py","fit.py","labels.py",
    "patch.py","fit_patch.py","fit_seeded.py","freeze.py","freeze_april.py","replay_april.py","run_job.py",
)


def rebuild_patch(source,point):
    previous=json.loads((source/"candidate_model.json").read_text())
    if previous["variant"]==point["mode"]:
        model=previous
    else:
        data=load_data(APRIL_FOLDERS,source)
        matrices=fit_patch.build_data(data,data,Path("cache_patch"),Path("features_patch"))
        model=fit_patch.fit_model(point["mode"],list(matrices.values()))
        model.update({k:previous[k] for k in ("extractor","scales","train_folders","features","label_policy","event_matching")})
    model["threshold"]=point["threshold"]
    model["nms_iou"]=point["nms"]
    model["patch_recipe"]=json.loads(Path("cache_patch/recipe.json").read_text())
    return model


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    p.add_argument("--base-fit",type=Path,default=Path("train_combined"))
    p.add_argument("--patch-fit",type=Path,default=Path("train_patch"))
    args=p.parse_args()
    install()
    HIST_PARAMS["random_state"]=TRAINING_SEED
    candidates=[(profile,row) for profile in (args.base_fit,args.patch_fit)
                for row in json.loads((profile/"cv_curve.json").read_text())]
    selected=rank(candidates)
    manifest={"training_folders":APRIL_FOLDERS,"training_seed":TRAINING_SEED,"independent_final_test":"D1_180626",
              "sources":{name:sha(name) for name in SOURCES},"models":{}}
    for role,(source,point) in selected.items():
        uses_patch=source==args.patch_fit
        if uses_patch:
            model=rebuild_patch(source,point)
            cache,features=("cache_patch","features_patch")
        else:
            cache,features=("cache_common","features_common")
            model=refit(source,point,Path(cache),Path(features))
            model["extractor"]="ridge"
        model.update(operating_point=role,fit_profile=source.name,
                     cv_operating_point={k:v for k,v in point.items() if k not in ("mode","threshold","nms")})
        path=args.output/(role+".json")
        write_json(path,model)
        manifest["models"][role]=dict(fit=source.name,path=path.name,sha256=sha(path),
                                       cache=cache,features=features,operating_point=point)
    write_json(args.output/"manifest.json",manifest)
    print(json.dumps(manifest["models"]),flush=True)


if __name__=="__main__":
    main()
