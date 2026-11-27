"""Draw the April held-file recall and raw review-load comparison."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt


def main():
    styles=(
        ("train_combined","hist_single","Ridge summary features","#9d5630"),
        ("train_patch","ridge_plus_path","Ridge + local path","#488699"),
        ("train_patch","context_plus_path","Ridge + context + local path","#0a3657"),
    )
    fig,ax=plt.subplots(figsize=(8.1,5.1),layout="constrained")
    for folder,mode,label,color in styles:
        rows=json.loads((Path(folder)/"cv_curve.json").read_text())
        paired=sorted((row["all"]["primary"]["unmatched_per_hour"],row["all"]["primary"]["recall"])
                      for row in rows if row["mode"]==mode and row["nms"]==.35)
        x,y=zip(*(pair for pair in paired if pair[0]>0 and pair[1] is not None))
        ax.plot(x,y,color=color,lw=2,label=label)
    ax.axhline(.9,color="#777777",lw=1,ls="--",label="90% recall target")
    ax.set_xscale("log")
    ax.set_xlabel("Raven-unmatched candidates per analyzed hour")
    ax.set_ylabel("Event recall at temporal IoU 0.30")
    ax.set_title("April whole-file held predictions")
    ax.set_ylim(0,1.03)
    ax.grid(axis="y",color="#eeeeee")
    ax.legend(loc="lower right")
    fig.savefig("april_operating_curves.png",dpi=155)


if __name__=="__main__":
    main()
