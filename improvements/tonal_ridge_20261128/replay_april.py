"""Replay the two fixed April-trained operating points with an unchanged matcher."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

from freeze import sha
from fit import executable_sources,write_json


def run(command):
    values=[str(x) for x in command]
    print("$", " ".join(values),flush=True)
    subprocess.run([sys.executable,"audio_compat.py",*values],check=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("freeze",type=Path)
    p.add_argument("folder")
    p.add_argument("output",type=Path)
    p.add_argument("--workers",type=int,default=7)
    args=p.parse_args()
    spec=args.freeze/"manifest.json"
    manifest=json.loads(spec.read_text())
    for file,digest in manifest["sources"].items():
        if sha(file)!=digest:
            raise ValueError(f"Frozen source no longer matches: {file}")
    model_paths={}
    models={}
    for role,model_info in manifest["models"].items():
        path=args.freeze/model_info["path"]
        if sha(path)!=model_info["sha256"]:
            raise ValueError(f"Frozen operational setting no longer matches: {role}")
        model_paths[role]=path
        models[role]=json.loads(path.read_text())
    scales=next(iter(models.values()))["scales"]
    if any(mod["scales"] != scales for mod in models.values()):
        raise ValueError("Locked April models disagree on common acoustic scales")
    args.output.mkdir(parents=True,exist_ok=True)
    scale_path=args.output/"resolved_scales.json"
    write_json(scale_path,scales)
    run(("batch.py",args.folder,"--cache","cache_common","--scales",scale_path,"--workers",args.workers))
    if any(model["extractor"]=="ridge_with_phase_path" for model in models.values()):
        run(("patch.py",args.folder,"--workers",args.workers))
        recipe=json.loads(Path("cache_patch/recipe.json").read_text())
        if any(model["patch_recipe"]!=recipe for model in models.values()
               if model["extractor"]=="ridge_with_phase_path"):
            raise ValueError("Local acoustic feature recipe differs from freeze")
    for name, model in models.items():
        output=args.output/name
        receipt=output/"replay_receipt.json"
        info=manifest["models"][name]
        provenance=dict(freeze_manifest_sha256=sha(spec),model_sha256=info["sha256"],folder=args.folder,
                        model_training_folders=manifest["training_folders"],cache=info["cache"])
        if receipt.exists() and (output/"metrics.json").exists() and json.loads(receipt.read_text())==provenance:
            continue
        script="fit_patch.py" if model["extractor"]=="ridge_with_phase_path" else "fit.py"
        if script=="fit.py" and model["source_sha256"]!=executable_sources():
            raise ValueError("Frozen ridge source mismatch")
        run((script,"evaluate",output,args.folder,"--cache",info["cache"],"--features",info["features"],
             "--model",model_paths[name],"--workers",args.workers))
        write_json(receipt,provenance)


if __name__=="__main__":
    main()
