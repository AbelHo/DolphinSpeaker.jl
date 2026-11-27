"""Draw deterministic spectrogram review panels from the already-scored stage."""
import argparse
from collections import defaultdict
import csv
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import signal
import soundfile as sf

from batch import ROOT
from fit import write_csv

FIELDS = ("id","folder","file","start","end","low","high","score","stratum")


def pick(inference, limit, seed):
    output = []
    for folder_path in sorted((inference / "predictions").iterdir()):
        folder = folder_path.name
        root = inference.parent if not (inference/"coverage").exists() else inference
        audit = json.loads((root/"coverage"/(folder+".json")).read_text())
        missing = set(audit["files_without_rows"])
        by_stratum = defaultdict(list)
        for prediction in sorted(folder_path.glob("*.csv")):
            with prediction.open() as stream:
                for row in csv.DictReader(stream):
                    if row["raven"]:
                        continue
                    sample = {k: row[k] for k in ("file","start","end","low","high","score")}
                    sample["folder"] = folder
                    group = "no Raven rows" if row["file"] in missing else "any Raven rows"
                    by_stratum[group].append(sample)
        for key, group in by_stratum.items():
            group.sort(key=lambda x: float(x["score"]))
            for band, chunk in zip(("lower score","upper score"), np.array_split(np.asarray(group,object),2)):
                if not len(chunk):
                    continue
                stratum = f"{key}, {band}"
                ordered = sorted(chunk, key=lambda x:hashlib.sha256(
                    (str(seed) + stratum + x["file"] + x["start"]).encode()).digest())
                for sample in ordered[:limit]:
                    output.append(dict(sample,stratum=stratum))
        missed = []
        for csv_path in sorted((inference/"misses"/folder).glob("*.csv")):
            with csv_path.open() as stream:
                missed.extend(csv.DictReader(stream))
        grouped = defaultdict(list)
        for row in missed:
            grouped[row["kind"]].append(row)
        for kind,rows in grouped.items():
            ordered = sorted(rows, key=lambda row:hashlib.sha256(
                (str(seed) + row["file"] + row["start"]).encode()).digest())
            output.extend(dict(folder=folder,stratum="missed "+kind,score="",
                               **{k:r[k] for k in ("file","start","end","low","high")})
                          for r in ordered[:3])
    for i, item in enumerate(output,1):
        item["id"] = f"R{i:03d}"
    return output


def plot(row, axis):
    with sf.SoundFile(ROOT/row["folder"]/row["file"]) as audio:
        fs = audio.samplerate
        start, end = float(row["start"]),float(row["end"])
        middle = (start + end)/2
        a = max(0,int(fs * min(start-0.36,middle-0.60)))
        b = min(audio.frames,int(fs * max(end+0.36,middle+0.60)))
        audio.seek(a)
        segment = audio.read(b-a,dtype="float32",always_2d=True)[:,0]
    nfft = max(32,round(fs*.016))
    freqs,times,z = signal.stft(segment,fs,nperseg=nfft,noverlap=3*nfft//4,boundary=None,padded=False)
    db = 20 * np.log10(np.maximum(abs(z),1e-10))
    keep = (freqs>=450) & (freqs<=11000)
    local_floor = np.median(db[keep],axis=1)
    contrast = db[keep] - local_floor[:,None]
    axis.pcolormesh(times+a/fs-start,freqs[keep]/1000,contrast,shading="auto",cmap="magma",vmin=-3,vmax=19)
    axis.axvline(0,color="cyan",linewidth=.6)
    axis.axvline(end-start,color="cyan",linewidth=.6)
    axis.set_title(row["id"],fontsize=10)
    axis.set_xlabel("s from start", fontsize=7)
    axis.set_ylabel("kHz", fontsize=7)
    axis.tick_params(labelsize=6)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inference",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--per-stratum",type=int,default=6)
    parser.add_argument("--seed",type=int,default=280426)
    args = parser.parse_args()
    rows = pick(args.inference,args.per_stratum,args.seed)
    args.output.mkdir(parents=True,exist_ok=True)
    write_csv(args.output/"sample.csv",FIELDS,rows)
    for index in range(0,len(rows),12):
        page = rows[index:index+12]
        figure,axes = plt.subplots(4,3,figsize=(12,10),constrained_layout=True)
        for axis,row in zip(axes.flat,page):
            plot(row,axis)
        for axis in list(axes.flat)[len(page):]:
            axis.set_visible(False)
        figure.savefig(args.output/f"review_{index//12+1:02d}.png",dpi=130)
        plt.close(figure)
    print(f"Saved {len(rows)} deterministic review items")


if __name__ == "__main__":
    main()
