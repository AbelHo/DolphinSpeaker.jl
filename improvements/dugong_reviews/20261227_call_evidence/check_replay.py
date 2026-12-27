"""Compare two local derivations, including raw-measurement outputs and tree arrays."""

from pathlib import Path
import argparse
from hashlib import sha256
import json

HERE = Path(__file__).resolve().parent
POOLS = ("june_b2", "april_b")


def products(root, review=True):
    files = [
        p
        for p in (root / "summary").glob("*")
        if p.name != "replay.json" and (review or p.name != "clarity.tsv")
    ]
    local = root / "artifacts"
    files.extend(p for p in local.iterdir() if p.is_file() and p.suffix in (".npz", ".tsv"))
    for name in POOLS:
        files.extend(p for p in (local / name).rglob("*") if p.is_file())
    return {str(f.relative_to(root)): sha256(f.read_bytes()).hexdigest() for f in files}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="directory containing the second artifacts/ and summary/")
    parser.add_argument("--no-review", action="store_true")
    parser.add_argument("--record", action="store_true", help="record aggregate pass counts in this study")
    args = parser.parse_args()
    assert args.root.resolve() != HERE
    a, b = (products(p, not args.no_review) for p in (HERE, args.root))
    bad = sorted(k for k in set(a) | set(b) if a.get(k) != b.get(k))
    if bad:
        print("Differing or missing products", len(bad))
        print("\n".join(bad[:20]))
        raise SystemExit(1)
    assert len(a) > 300
    record = dict(
        results=len(a),
        summaries=sum(k.startswith("summary/") for k in a),
        identical=len(a),
        review_analysis=not args.no_review,
    )
    print(record)
    if args.record:
        (HERE / "summary" / "replay.json").write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
