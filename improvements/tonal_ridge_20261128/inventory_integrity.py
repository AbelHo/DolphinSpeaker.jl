"""Find additional streams and byte-identical recordings in the authorized folders."""
from collections import Counter,defaultdict
import hashlib
from pathlib import Path

from batch import ROOT,SUPPORTED
from fit import write_json


def main():
    result={}
    for name in ("D1_080426","D1_120426","D1_180626"):
        root=ROOT/name
        inputs=sorted(p for p in root.iterdir() if p.is_file() and p.suffix.lower() in SUPPORTED)
        by_size=defaultdict(list)
        for path in inputs:
            by_size[path.stat().st_size].append(path)
        duplicate=[]
        for group in by_size.values():
            if len(group)<2:
                continue
            by_hash=defaultdict(list)
            for path in group:
                with path.open("rb") as stream:
                    digest=hashlib.file_digest(stream,"sha256").hexdigest()
                by_hash[digest].append(path.name)
            duplicate.extend(x for x in by_hash.values() if len(x)>1)
        nested=sorted(str(p.relative_to(root)) for p in root.rglob("*")
                      if p.parent!=root and p.is_file() and p.suffix.lower() in SUPPORTED)
        result[name]=dict(top_level_ext=Counter(p.suffix.lower() for p in inputs),
                          nested_audio=nested,byte_identical_groups=duplicate)
    write_json(Path("recording_inventory_integrity.json"),result)
    print(result)


if __name__=="__main__":
    main()
