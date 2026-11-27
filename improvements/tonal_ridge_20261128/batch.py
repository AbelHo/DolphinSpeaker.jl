"""Run or resume the acoustic-only feature scan for a folder."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import time

import numpy as np
import soundfile as sf

from ridge import COLUMNS, SCALES, VERSION, Scale, save, scan
from run_job import log_error

ROOT = Path("/media/spin/anas2/data/marecet/Acoustics-Abel/Hydromoth - PAM/DRC - dugong")
SUPPORTED = {".wav", ".flac", ".mp3", ".ogg", ".aif", ".aiff", ".caf", ".au", ".opus", ".w64", ".rf64"}


def inventory(directory):
    return sorted(p for p in directory.iterdir() if p.is_file() and p.suffix.lower() in SUPPORTED)


def work(task):
    source, dest, scales = task
    begin = time.monotonic()
    if dest.exists():
        try:
            with np.load(dest, allow_pickle=False) as cache:
                meta = json.loads(str(cache["metadata"]))
                if meta["version"] == VERSION and meta["bytes"] == source.stat().st_size and meta["scales"] == [
                    {name: getattr(scale, name) for name in scale.__dataclass_fields__} for scale in scales
                ] and meta["columns"] == list(COLUMNS) and cache["rows"].shape[1] == len(COLUMNS):
                    return f"{source.name}\t{len(cache['rows'])}\tretained"
        except (OSError, ValueError, KeyError, IndexError) as error:
            log_error("rebuild invalid candidate checkpoint", error, input=str(source), cache=str(dest))
    for attempt in range(2):
        try:
            rows = scan(source, scales)
            save(dest, rows, source, scales)
            if attempt:
                print(f"Recovered {source}", flush=True)
            return f"{source.name}\t{len(rows)}\t{time.monotonic()-begin:.2f}s"
        except Exception as error:
            log_error("scan audio file", error, input=str(source), attempt=attempt + 1)
            if attempt:
                raise
            time.sleep(0.25)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder")
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--scales", type=Path, help="JSON array of scale specifications")
    parser.add_argument("--cache", type=Path, default=Path("cache"))
    args = parser.parse_args()
    scales = SCALES if args.scales is None else tuple(Scale(**m) for m in json.loads(args.scales.read_text()))
    paths = inventory(ROOT / args.folder)
    tasks = [(p, args.cache / args.folder / (p.name + ".npz"), scales) for p in paths]
    pilot = args.cache / args.folder / "20260411_020000.npz"
    if pilot.exists():
        new_name = pilot.with_suffix(".flac.npz")
        if not new_name.exists():
            pilot.rename(new_name)
    if not tasks:
        raise ValueError(f"No recording files in {args.folder}")
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for result in pool.map(work, tasks):
            print(result, flush=True)
    print(f"Completed {len(tasks)} audio files", flush=True)


if __name__ == "__main__":
    main()
