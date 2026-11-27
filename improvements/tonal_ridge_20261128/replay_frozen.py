"""Validate named frozen detector operating points on a newly authorized folder."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

from fit import executable_sources, write_json
from freeze import sha


def run(args):
    print("$", " ".join(map(str,args)),flush=True)
    subprocess.run([sys.executable,*map(str,args)],check=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("freeze",type=Path)
    p.add_argument("folder")
    p.add_argument("output",type=Path)
    p.add_argument("--workers",type=int,default=7)
    args = p.parse_args()
    manifest = json.loads((args.freeze/"manifest.json").read_text())
    model_paths = {}
    for key,info in manifest["models"].items():
        path = args.freeze/info["file"]
        model = json.loads(path.read_text())
        if sha(path) != info["sha256"] or model["source_sha256"] != executable_sources():
            raise ValueError(f"Frozen {key} detector changed")
        for source,digest in model["support_sha256"].items():
            if sha(source) != digest:
                raise ValueError(f"Frozen support file changed: {source}")
        model_paths[key] = (path,model)
    args.output.mkdir(parents=True,exist_ok=True)
    prepared = set()
    for name,info in manifest["models"].items():
        path,model = model_paths[name]
        cache,features = info["cache"],info["features"]
        receipt = args.output/name/"replay_receipt.json"
        run_identity = dict(model_sha256=info["sha256"], folder=args.folder,
                            freeze_manifest_sha256=sha(args.freeze/"manifest.json"), cache=cache)
        if receipt.exists() and (args.output/name/"metrics.json").exists():
            if json.loads(receipt.read_text()) == run_identity:
                continue
        if cache not in prepared:
            base_cache = "cache_common" if model["extractor"] == "ridge_plus_templates" else cache
            scale_path = args.output/(base_cache+"_scales.json")
            scale_path.write_text(json.dumps(model["scales"],indent=2)+"\n")
            run(("batch.py",args.folder,"--cache",base_cache,"--scales",scale_path,"--workers",args.workers))
            if model["extractor"] == "ridge_plus_templates":
                run(("chirp.py",args.folder,cache,"--base",base_cache,"--workers",args.workers))
                shown = json.loads((Path(cache)/"chirp_config.json").read_text())
                if shown != model["template_config"]:
                    raise ValueError("Template bank changed")
            prepared.add(cache)
        run(("fit.py","evaluate",args.output/name,args.folder,"--model",path,
             "--cache",cache,"--features",features,"--workers",args.workers))
        write_json(receipt,run_identity)


if __name__ == "__main__":
    main()
