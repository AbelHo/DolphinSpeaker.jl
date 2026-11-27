"""Audit the selected April held-file operating points without touching June."""
import argparse
import json
from pathlib import Path
from types import SimpleNamespace

from audio_compat import install
from excess_audit import audit
import fit
import fit_patch
from freeze_april import APRIL_FOLDERS
from validation_diagnostics import validate


def compact(metrics):
    return {f:dict(files=m["files"],results=m["results"]) for f,m in metrics.items()}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("freeze",type=Path)
    p.add_argument("output",type=Path)
    args=p.parse_args()
    install()
    spec=json.loads((args.freeze/"manifest.json").read_text())
    run=Path("train_patch")
    data=fit.load_data(APRIL_FOLDERS,args.output)
    fold_models=json.loads((run/"fold_models.json").read_text())
    folds=json.loads((run/"splits.json").read_text())
    fold_for={tuple(key):int(fold) for fold,keys in folds.items() for key in keys}
    result={}
    settings=SimpleNamespace(cache=Path("cache_patch"),features=Path("features_patch"))
    previous=json.loads((run/"candidate_model.json").read_text())
    for name,info in spec["models"].items():
        if info["fit"]!="train_patch":
            raise ValueError("The current held-file path audit expects the selected local path models")
        point=info["operating_point"]
        role=args.output/name
        if all(previous[k]==point[j] for k,j in (("variant","mode"),("threshold","threshold"),("nms_iou","nms"))):
            role=run/"out_of_fold"
            m=json.loads((role/"metrics.json").read_text())
        else:
            models=[x[point["mode"]] for x in fold_models]
            for model in models:
                model.update(nms_iou=point["nms"],threshold=point["threshold"])
            m=fit_patch.score_output(settings,data,lambda k:models[fold_for[k]],role)
        report={}
        for folder in APRIL_FOLDERS:
            details=validate(folder,role,Path("audit_"+folder+".json"))
            overlap=audit(folder,role)
            report[folder]=dict(details={k:v for k,v in details.items() if k!="by_file"},
                                unmatched_categories=overlap["counts"])
            fit.write_json(args.output/f"{name}_{folder}_diagnostics.json",details)
            fit.write_json(args.output/f"{name}_{folder}_excess.json",overlap)
        result[name]=dict(metrics=compact(m),controls_and_excess=report)
    fit.write_json(args.output/"summary.json",result)
    print({name:{f:vals["metrics"][f]["results"]["primary"]["recall"] for f in APRIL_FOLDERS}
           for name,vals in result.items()},flush=True)


if __name__=="__main__":
    main()
