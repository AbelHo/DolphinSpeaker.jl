"""The figures.    uv run figures.py    # seconds. Writes results/answers.png, and artifacts/views.png with a few real sounds as the ViT gets them, which is not in git"""
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import torch

from pictures import ARTIFACTS, NOISE, RESULTS, close_up, data, on_line, only_line, picture

BLUE, ORANGE, AQUA, INK, SOFT = "#257de0", "#f47230", "#00b894", "#191919", "#666666"
plt.rcParams.update({"figure.dpi": 130, "savefig.bbox": "tight", "font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False, "axes.edgecolor": "#cccccc", "axes.labelcolor": SOFT, "xtick.color": SOFT, "ytick.color": INK, "axes.titlesize": 10.5, "axes.titlelocation": "left", "text.color": INK})


def answers():
    """One panel for each question, one line for each way of naming."""
    d = json.loads((RESULTS / "answers.json").read_text())
    m, asked = d["methods"], [q for q in d["methods"]["version 4 as it is"] if q != "in use"]
    mean = lambda k: np.mean([m[k][q]["auc"] for q in asked])
    best = lambda which: max((k for k in m if k.startswith(which) and "frozen" in k), key=mean)
    shown = [("version 4 as it is", "Version 4", BLUE), ("our 34 measurements of the sound itself", "Our 34 measurements, taught here", BLUE), (best("DINOv3"), "Photo ViT, frozen", ORANGE), ("DINOv3 ViT-S, taught end to end", "Photo ViT, taught end to end", ORANGE),
             (best("Bird"), "Bird-sound ViT, frozen", ORANGE), ("Bird-MAE ViT-B, taught end to end", "Bird-sound ViT, taught end to end", ORANGE)]
    both = max((k for k in m if k.startswith("ours and ")), key=mean)
    shown.append((both, "Our 34 and the best ViT", AQUA))
    f, ax = plt.subplots(1, len(asked), figsize=(3.1 * len(asked), 3.4), sharey=True)
    for a, q in zip(ax, asked):
        ours = m[shown[1][0]][q]["auc"]
        a.axvline(ours, color=BLUE, lw=1, ls=":", zorder=0)
        for y, (k, _, c) in enumerate(reversed(shown)):
            e = m[k][q]
            a.plot(e["between"], [y, y], color=c, lw=2, solid_capstyle="round", alpha=0.45)
            a.plot(e["auc"], y, "o", color=c, ms=8, mec="white", mew=1.2)
            a.text(e["auc"], y + 0.24, f"{e['auc']:.2f}" if e["auc"] < 0.985 else f"{e['auc']:.3f}", ha="center", fontsize=8.5)
        a.set(title=q.replace("Dugong call or a sound from a place without dugongs?", "Dugong call or a sound from\na place without dugongs?").replace("At the dugong site in ", "At the dugong site,\n").replace("Irrawaddy whistle?", "\nIrrawaddy whistle?").replace("Humpback or ", "Humpback or\n"), ylim=(-0.5, len(shown) - 0.3), xlabel="AUC")
        a.set_xlim(0.4 if ours < 0.9 else 0.75 if ours < 0.98 else 0.93, 1.005)
        a.tick_params(axis="y", length=0)
        a.grid(axis="x", color="#eeeeee")
        a.set_axisbelow(True)
    ax[0].set_yticks(range(len(shown)), [n for _, n, _ in reversed(shown)])
    f.tight_layout()
    f.savefig(RESULTS / "answers.png", facecolor="white")
    plt.close(f)


def views():
    """A chirp, an Irrawaddy whistle and a humpback whistle, in the three views."""
    rows, crops = data()
    pick = [next(j for j, r in enumerate(rows) if k in r["roles"] and len(r["col"]) > n) for k, n in (("call", 18), ("irrawaddy", 60), ("humpback", 40))]
    some, x = [rows[j] for j in pick], torch.as_tensor(np.array(crops[pick]), device="cuda").float() / 255
    f, ax = plt.subplots(3, 3, figsize=(9, 9))
    for a, z, t in zip(ax.T, (x, only_line(x, on_line(some, 6)), close_up(x, some, NOISE)), ("whole crop", "only the line", "close-up")):
        p, _ = picture(z, on_line(some, 1))
        p = (p - p.amin((1, 2, 3), True)) / (p.amax((1, 2, 3), True) - p.amin((1, 2, 3), True))
        for b, q, k in zip(a, p, ("dugong chirp", "Irrawaddy whistle", "humpback whistle")):
            b.imshow(q.permute(1, 2, 0).cpu().numpy())
            b.set_title(f"{k}, {t}", fontsize=9)
            b.axis("off")
    f.tight_layout()
    f.savefig(ARTIFACTS / "views.png", facecolor="white")
    plt.close(f)


if __name__ == "__main__":
    views()
    answers()
