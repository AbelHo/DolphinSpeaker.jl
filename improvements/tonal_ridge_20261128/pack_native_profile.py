"""Recreate or verify the packaged Julia profile from the immutable April fit."""
import argparse
import hashlib
import json
from pathlib import Path

from fit import write_json

FIELDS=("mode","variant","threshold","nms_iou","intercept","scales","features","trees")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true",help="Recreate the checked-in runtime profile")
    args=parser.parse_args()
    source=Path("frozen_april/review.json")
    review=json.loads(source.read_text())
    primary=json.loads(Path("frozen_april/primary.json").read_text())
    shared=("trees","scales","features","intercept","mode","nms_iou")
    if any(review[k]!=primary[k] for k in shared) or (review["threshold"],primary["threshold"])!=(3.5,-1.5):
        raise ValueError("The April freeze does not match the two packaged operating points")
    config={k:review[k] for k in FIELDS}
    sha=hashlib.sha256(source.read_bytes()).hexdigest()
    config.update(profile_name="hydromoth-april2026",source_model_sha256=sha)
    trees=[json.dumps(tree,separators=(",",":")) for tree in config.pop("trees")]
    head=json.dumps(config,indent=2).rstrip()[:-1].rstrip()
    text=head+',\n  "trees": [\n    '+",\n    ".join(trees)+"\n  ]\n}\n"
    native=Path("../../src/tonal_ridge_profile.json")
    if args.write:
        native.write_text(text)
    if native.read_bytes()!=text.encode():
        raise ValueError("The packaged Julia profile differs from the frozen parameters")
    record={"native_profile_sha256":hashlib.sha256(native.read_bytes()).hexdigest(),
            "frozen_review_model_sha256":sha,"identical_trees":len(trees),
            "identical_fields":list(shared),"score_thresholds":{"review":review["threshold"],"primary":primary["threshold"]}}
    write_json(Path("native_profile_identity.json"),record)
    print(record)


if __name__=="__main__":
    main()
