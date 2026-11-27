"""Check frame counts, thresholds and each integer event boundary against native Julia."""

import argparse
import csv
import json
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path

import numpy as np
import soundfile as sf

from legacy_reference import analyze


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pilot", type=Path)
    parser.add_argument("--julia", default="julia")
    args = parser.parse_args()
    here = Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory() as tmp:
        clip = Path(tmp) / "excerpt.flac"
        with sf.SoundFile(args.pilot) as source:
            fs = source.samplerate
            start_s = 2540
            source.seek(start_s * fs)
            audio = source.read(20 * fs, dtype="int32")
            sf.write(clip, audio, fs, subtype=source.subtype)
        events = Path(tmp) / "events.csv"
        py = analyze(clip, events)
        cmd = [args.julia, "--project=.", "--startup-file=no", "--compiled-modules=existing",
               str(here / "check_legacy.jl"), str(clip)]
        output = subprocess.check_output(cmd, text=True, cwd=here.parents[1])
        native = defaultdict(list)
        for kind, profile, a, b in csv.reader(output.splitlines()):
            if kind == "frames":
                assert int(a) == py["profiles"][profile]["frames"]
                np.testing.assert_allclose(float(b), py["profiles"][profile]["threshold"], atol=1e-9)
            else:
                native[profile, kind].append((int(a), int(b)))
        python = defaultdict(list)
        with events.open() as stream:
            for r in csv.DictReader(stream):
                python[r["profile"], r["combiner"]].append(tuple(
                    round(float(r[key]) * fs) for key in ("start_s", "end_s")))
        assert python == native
        print(json.dumps(dict(pilot=args.pilot.name, start_s=start_s, duration_s=20,
                              exact_sample_boundaries=True, results=py["profiles"]), indent=2))


if __name__ == "__main__":
    main()
