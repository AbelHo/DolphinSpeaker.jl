"""The same questions to every method, always answered by a model that never heard that date, trip or place.    uv run evaluate.py    # some minutes. Writes results/answers.json

Every method is taught with the same sounds, and June only serves as an exam. The number for each question is the area under the ROC curve (AUC): the chance that a
sound of the first kind gets a higher score than one of the second. 0.5 is guessing, 1 is perfect. Intervals are 95%, from drawing whole recordings again.

The frozen ViTs are read by a logistic regression. Of their five layers and three strengths the combination that does best IN THIS TEST is taken, which favours them.
"""
import json
import time

import numpy as np
import torch
import torch.nn.functional as F

from embed import VIEWS, file
from marine_sound import teach
from pictures import ARTIFACTS, RESULTS, data, folds, numbers

STRENGTHS, DRAWS, SEEDS = (1e-4, 1e-3, 1e-2), 400, 3                 # of the logistic regression (the larger, the freer), draws for the intervals, tree models whose mean is taken
OURS, VERSION_4 = "our 34 measurements of the sound itself", "version 4 as it is"
NAMES = {"S": "DINOv3 ViT-S", "L": "DINOv3 ViT-L", "B": "Bird-MAE ViT-B"}

rows, _ = data()
role = lambda name: np.array([name in r["roles"] for r in rows])
call, irrawaddy, humpback, place, judged, background = map(role, ("call", "irrawaddy", "humpback", "place", "judged", "background"))
fold, rec = folds(rows), np.array([r["rec"] for r in rows])
source, near = np.array([r["source"] for r in rows]), np.array(["call" in r.get("of", ()) for r in rows])
verdict, weight = (np.array([r.get(k, 0.0) for r in rows], float) for k in ("verdict", "weight"))
april, june, ones = source == "April 2026", source == "June 2026", np.ones(len(rows))


def lessons():
    """{name: (rows, 1 or 0, weight)}. Both sides weigh the same, nothing is from June."""
    may, even = fold >= 0, lambda *parts: np.concatenate([np.full(len(p), share / len(p)) for p, share in parts])
    c, i, h, p, j = (np.flatnonzero(q & may) for q in (call, irrawaddy, humpback, place, judged))
    y = lambda a, *b: np.r_[np.ones(len(a)), np.zeros(sum(map(len, b)))]
    real, wrong = weight[j] * verdict[j], weight[j] * (1 - verdict[j])
    return {"irrawaddy": (np.r_[c, i], y(c, i), even((c, 0.5), (i, 0.5))),
            "species": (np.r_[h, i], y(h, i), even((h, 0.5), (i, 0.5))),
            "dugong": (np.r_[c, p, i, h], y(c, p, i, h), even((c, 0.5), (p, 0.25), (i, 0.125), (h, 0.125))),
            "verdicts": (np.r_[j, j], y(j, j), np.r_[real / real.sum(), wrong / wrong.sum()] / 2)}            # a doubtful one counts half on each side


# question: (lesson, weight of each row on the first side, on the second)
site = lambda month, y: judged * month * weight * y
QUESTIONS = {"Dugong call or Irrawaddy whistle?": ("irrawaddy", call * ones, irrawaddy * ones),
             "Humpback or Irrawaddy dolphin?": ("species", humpback * ones, irrawaddy * ones),
             "Dugong call or a sound from a place without dugongs?": ("dugong", call * ones, place * ones),
             "At the dugong site in April: real or wrong?": ("dugong", site(april, verdict), site(april, 1 - verdict)),
             "At the dugong site in June: real or wrong?": ("dugong", site(june, verdict), site(june, 1 - verdict)),
             "April, taught with the owner's verdicts": ("verdicts", site(april, verdict), site(april, 1 - verdict)),
             "June, taught with April's verdicts": ("verdicts", site(june, verdict), site(june, 1 - verdict))}
PLACES = "Only background: is it the dugong site or another place?"       # a model that knows calls and not places has 0.5 here
LESSONS, CONTROL = lessons(), ("dugong", (background & near) * ones, (background & ~near & np.array([not r["home"] for r in rows]) & np.isin(source, np.unique(source[place]))) * ones)


def auc(s, first, second):
    """Area under the curve of the scores s, with a weight for each row on both sides."""
    q = np.flatnonzero((first > 0) | (second > 0))
    _, k = np.unique(s[q], return_inverse=True)
    a, b = (np.bincount(k, w[q], k.max() + 1) for w in (first, second))
    return float((a * (np.cumsum(b) - b / 2)).sum() / a.sum() / b.sum())


def held_out(fit):
    """{lesson: score of every row}: by the model that never heard its group, for June by the mean of all four. fit(rows, y, weight) gives the scores of all rows."""
    out = {}
    for name, (idx, y, w) in LESSONS.items():
        s = np.stack([fit(idx[q], y[q], w[q]) for q in (fold[idx] != k for k in range(4))])
        out[name] = np.where(fold >= 0, s[fold.clip(0), np.arange(len(rows))], s.mean(0))
    return out


def trees(x):
    """Our own way of naming: boosted trees."""
    def fit(idx, y, w):
        q = w > 0
        return np.mean([teach.trees(s).fit(x[idx[q]], y[q], sample_weight=w[q] / w[q].mean()).decision_function(x) for s in range(SEEDS)], 0)
    return fit


def straight(x, strength):
    """Logistic regression on the graphics card. Length and pitch come on top, with hardly any penalty. x: what the ViT says of all rows."""
    extra = 10 * torch.as_tensor(numbers(rows), device="cuda")

    def fit(idx, y, w):
        q = w > 0
        idx, t = idx[q], torch.as_tensor(y[q], device="cuda", dtype=torch.float32)
        v, some = torch.as_tensor(w[q] / w[q].sum(), device="cuda", dtype=torch.float32), x[idx]
        z = torch.cat(((x - some.mean(0)) / (some.std(0) + 1e-4), extra), 1)
        b = torch.zeros(z.shape[1] + 1, device="cuda", requires_grad=True)
        step = torch.optim.LBFGS([b], max_iter=80, line_search_fn="strong_wolfe")

        def loss():
            step.zero_grad()
            e = (F.binary_cross_entropy_with_logits(z[idx] @ b[1:] + b[0], t, reduction="none") * v).sum() + b[1:].square().sum() / (2 * strength * len(idx))
            e.backward()
            return e
        step.step(loss)
        with torch.no_grad():
            return (z @ b[1:] + b[0]).double().cpu().numpy()
    return fit


def tuned(size):
    """The scores of a ViT that was taught end to end, from what it says of the four kinds."""
    s = np.load(ARTIFACTS / f"tuned_{size}.npy").astype(float)
    s = np.where((fold >= 0)[:, None], s[fold.clip(0), np.arange(len(rows))], s.mean(0))
    return {"irrawaddy": s[:, 1] - s[:, 2], "species": s[:, 3] - s[:, 2], "dugong": s[:, 1] - np.logaddexp.reduce(s[:, (0, 2, 3)], 1)}


def version_4():
    p = np.stack([r.get("p4", np.full(4, 0.25)) for r in rows]).clip(1e-7, 1 - 1e-7)                  # neither, dugong, Irrawaddy, humpback
    return {"irrawaddy": np.log(p[:, 1]) - np.log(p[:, 2] + p[:, 3]), "species": np.log(p[:, 3]) - np.log(p[:, 2]), "dugong": np.log(p[:, 1]) - np.log(1 - p[:, 1])}


def together(a, b):
    """Both opinions, half and half."""
    real = ~background
    even = lambda s: (s - s[real].mean()) / s[real].std()
    return {k: even(a[k]) + even(b[k]) for k in a if k in b}


def report(scores):
    """{method: {question: AUC, its interval, and by how much it is better than our measurements and than version 4, with intervals}}"""
    rng, out = np.random.default_rng(0), {}
    names, where = np.unique(rec, return_inverse=True)
    draws = [np.bincount(rng.integers(len(names), size=len(names)), minlength=len(names))[where] for _ in range(DRAWS)]
    for question, (lesson, first, second) in (QUESTIONS | {PLACES: CONTROL}).items():
        got = {m: np.array([auc(s[lesson], first * n, second * n) for n in (ones, *draws)]) for m, s in scores.items() if lesson in s and (question != PLACES or m.startswith(tuple(NAMES.values())))}
        for m, v in got.items():
            e = dict(auc=v[0], between=np.nanpercentile(v[1:], (2.5, 97.5)).tolist())
            for name, other in (("ours", OURS), ("version 4", VERSION_4)):
                if other in got and m != other:
                    e[f"better than {name} by"] = [v[0] - got[other][0], *np.nanpercentile(v[1:] - got[other][1:], (2.5, 97.5)).tolist()]
            out.setdefault(m, {})[question] = e
    for m, s in scores.items():                                      # what the first and the third question mean in use
        a, limit = s["irrawaddy"], np.quantile(s["irrawaddy"][call], 0.02)
        out[m]["in use"] = {"Irrawaddy whistles recognised if 2% of the dugong calls may be lost, %": 100 * float((a[irrawaddy] < limit).mean()),
                            "the same, only 19 August 2023, %": 100 * float((a[irrawaddy & (source == "Irrawaddy 2023-08-19")] < limit).mean()),
                            "sounds from places without dugongs taken for one if 95% of the calls are kept, %": 100 * float((s["dugong"][place] >= np.quantile(s["dugong"][call], 0.05)).mean())}
    return out


WITH_COMPANY = "our 34 measurements and 17 of its company"


def main():
    t, scores, chosen = time.time(), {}, {}
    scores[VERSION_4] = version_4()
    scores[OURS] = held_out(trees(np.stack([r.get("own", np.zeros(34, np.float32)) for r in rows])))
    scores[WITH_COMPANY] = held_out(trees(np.stack([r.get("x", np.zeros(51, np.float32)) for r in rows])))
    print(f"our own, {time.time() - t:.0f} s", flush=True)
    points = lambda s: np.mean([auc(s[l], a, b) for l, a, b in QUESTIONS.values()])
    for size, views in VIEWS.items():
        for view in views:
            x, tries = np.load(file(size, view)), {}
            for k in range(x.shape[1]):
                z = torch.as_tensor(x[:, k], device="cuda").float()
                tries |= {(k, c): held_out(straight(z, c)) for c in STRENGTHS}
            best, name = max(tries, key=lambda q: points(tries[q])), f"{NAMES[size]}, frozen, {view}"
            scores[name], chosen[name] = tries[best], dict(layer=int(best[0]), strength=best[1], mean_auc_of_all_tries={f"layer {k}, {c}": round(points(s), 4) for (k, c), s in tries.items()})
            print(f"{name}, {time.time() - t:.0f} s", flush=True)
    for size in "SB":
        scores[f"{NAMES[size]}, taught end to end"] = tuned(size)
    vits = [m for m in scores if m.startswith(tuple(NAMES.values()))]
    for m in vits:
        scores[f"ours and {m}"] = together(scores[OURS], scores[m])
    out = dict(sounds={k: int(v.sum()) for k, v in dict(call=call, irrawaddy=irrawaddy, humpback=humpback, place=place, judged_april=judged & april, judged_june=judged & june, background=background).items()}, recordings=len(np.unique(rec)), methods=report(scores), chosen=chosen)
    RESULTS.mkdir(exist_ok=True)
    (RESULTS / "answers.json").write_text(json.dumps(out, indent=1, default=float) + "\n")
    for question in (*QUESTIONS, PLACES):
        print("\n" + question)
        for m, v in out["methods"].items():
            if question in v:
                e = v[question]
                d = e.get("better than ours by")
                print(f"  {m:66} {e['auc']:.3f}  {e['between'][0]:.2f} to {e['between'][1]:.2f}" + (f"   against ours {d[0]:+.3f} ({d[1]:+.2f} to {d[2]:+.2f})" if d else ""))
    print("\nin use")
    for m, v in out["methods"].items():
        print(f"  {m:66}", *(f"{n:6.1f}" for n in v["in use"].values()))
    print(f"{time.time() - t:.0f} s")


if __name__ == "__main__":
    main()
