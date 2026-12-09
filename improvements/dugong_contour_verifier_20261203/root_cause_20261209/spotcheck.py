"""Draw a small blinded, event-weighted morphology check from already exported F2 events."""
import csv
from pathlib import Path
from collections import defaultdict
import random

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np
from scipy.signal import stft
import soundfile as sf

from audit import ART, HERE, TAGS, SR, read, selections

AUDIO = Path("/media/spin/anas2/data/marecet/Acoustics-Abel/Hydromoth - PAM/DRC - dugong")


def main():
    records = read(ART/"inventory.json")["recordings"]
    labels = defaultdict(list)
    for row in read(ART/"annotations.json"):
        labels[row["recording"]].append(row)
    runs = []
    for tag in TAGS:
        root = ART/"evaluation"/tag/"floor-0.075/calibration_selected/f2"
        m = read(root/"raven_manifest.json")
        runs.append(selections(root,records,labels,{"tp":m["tp"],"fp":m["unmatched"]})[0])
    a,b = runs
    groups = {"added_13_empty": [k for k in b.keys()-a.keys() if b[k]["date"]=="20260413" and b[k]["cat"]=="no_target"],
              "removed_empty": [k for k in a.keys()-b.keys() if a[k]["cat"]=="no_target"],
              "shared_empty": [k for k in a.keys() & b.keys() if b[k]["cat"]=="no_target"],
              "local_near": [k for k in b if b[k]["cat"]=="near"],
              "matched_control": [k for k in b if b[k]["cat"]=="matched"]}
    rng = random.Random(20261209)
    chosen = [(k,label) for label, keys in groups.items() for k in rng.sample(sorted(keys),5)]
    rng.shuffle(chosen)
    out = HERE/"figures"
    out.mkdir(exist_ok=True)
    key_rows = []
    for page in range(5):
        fig, axes = plt.subplots(5, 2, figsize=(9,11), layout="constrained")
        for pos, ((filekey,i),stratum) in enumerate(chosen[page*5:page*5+5]):
            tag = TAGS[1] if (filekey,i) in b else TAGS[0]
            root = ART/"evaluation"/tag/"floor-0.075/calibration_selected/f2/raven"
            with (root/(filekey+".Table.1.selections.txt")).open() as f:
                row = next(x for x in csv.DictReader(f,delimiter="\t") if int(x["Candidate ID"]) == i)
            a0,a1 = int(row["Begin Sample"])/SR,int(row["End Sample"])/SR
            lo,hi = float(row["Low Freq (Hz)"]),float(row["High Freq (Hz)"])
            with sf.SoundFile(AUDIO/filekey) as src:
                start = max(0, int((a0-2.5)*SR))
                src.seek(start)
                data = src.read(min(len(src)-start,int((a1+2.5)*SR)-start),dtype="float32")
            f,t,z = stft(data,fs=SR,nperseg=512,noverlap=416,nfft=1024,boundary=None,padded=False)
            power = 20*np.log10(np.abs(z)+1e-10)
            t += start/SR-a0
            span = a1-a0
            for col, ax in enumerate(axes[pos]):
                if col==0:
                    low,high=0,16000
                    left,right=-2,span+2
                    level = power
                else:
                    low,high=max(0,lo-1000),min(SR/2,hi+1000)
                    left,right=-.25,span+.25
                    level = power - np.median(power,axis=1,keepdims=True)
                fi,ti = (f>=low)&(f<=high),(t>=left)&(t<=right)
                section=level[fi][:,ti]
                vmin,vmax = np.percentile(section,[8,99.8]) if col==0 else (-6,19)
                ax.pcolormesh(t[ti], f[fi]/1000, section, cmap="gray_r",vmin=vmin,vmax=vmax,rasterized=True)
                ax.add_patch(Rectangle((0,lo/1000),span,(hi-lo)/1000,fill=False,edgecolor="tab:orange",lw=.8))
                if col==0: ax.set_ylabel(f"{page*5+pos+1:02}    kHz")
                ax.tick_params(labelsize=7)
            key_rows.append([page*5+pos+1,filekey,i,stratum])
        fig.savefig(out/f"blind_{page+1}.jpg",dpi=125)
        plt.close(fig)
    with (HERE/"spotcheck_key.tsv").open("w") as fh:
        writer=csv.writer(fh,delimiter="\t"); writer.writerow(["id","recording","candidate","stratum"]);writer.writerows(key_rows)


if __name__ == "__main__":
    main()
