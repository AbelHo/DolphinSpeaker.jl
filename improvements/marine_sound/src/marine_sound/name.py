"""Give heard lines a name: which animal, and chirp or trill.

A model is a file of plain arrays: decision trees that give each class a chance, a rule for chirp or trill, the cuts of the three settings,
and the curves that turn a score into a chance in percent. A sound is one row of numbers, FEATURES.

The classes are: neither, dugong, and one or more other animals. Animals whose names end with the same word are a family, such as humpback dolphin and
Irrawaddy dolphin. If it cannot tell which one it is, the tool writes the last word alone: dolphin.
"""
from numba import njit
import numpy as np
from scipy.special import ndtri

from . import around, beside, describe, near
from .sound import BINS

NEITHER, DUGONG, DOLPHIN, OR_DUGONG = "neither", "dugong", "dolphin", " or dugong?"
KINDS = ("chirp", "trill")                                           # of dugong calls
MORE, MUCH = 2.0, 5.0                                                # times as likely
FEATURES = [*describe.NAMES, *near.NAMES, *around.NAMES, *beside.NAMES, *beside.COMPANY]


@njit(cache=True)
def _walk(x, start, bag, feature, threshold, left, right, leaf, value, out):
    for i in range(len(x)):
        for k in range(len(bag)):
            j = start[k]
            while not leaf[j]:
                j = start[k] + (left[j] if x[i, feature[j]] <= threshold[j] else right[j])
            out[i, bag[k]] += value[j]


def chances(model, x):
    """Chance of each class for every sound, one column per class, in the order of model["species"]."""
    raw = np.tile(model["base"], (len(x), 1))
    _walk(x.astype(np.float64), *(model[k] for k in ("tree_start", "tree_bag", "feature", "threshold", "left", "right", "leaf", "value")), raw)
    raw = raw.reshape(len(x), -1, int(model["classes"]))
    e = np.exp(raw - raw.max(2, keepdims=True))
    return (e / e.sum(2, keepdims=True)).mean(1)


def odds(p):
    p = p.clip(1e-7, 1 - 1e-7)
    return np.log(p / (1 - p))


def family(name):
    """The last word of a name: humpback dolphin and Irrawaddy dolphin are both a dolphin."""
    return name.rpartition(" ")[2]


def animal(p, species):
    """Which of the animals other than a dugong each sound is, if it is one: the most likely one if it is at least MUCH times as likely as the rest of its family, else its family."""
    species, kin = np.array(species[2:]), np.array([family(n) for n in species[2:]])
    kinds = np.unique(kin)
    of = kinds[np.argmax([p[:, 2:][:, kin == k].sum(1) for k in kinds], 0)]
    own = np.where(kin == of[:, None], p[:, 2:], 0)
    best = own.argmax(1)
    top = own[np.arange(len(p)), best]
    return np.where(top >= MUCH * (own.sum(1) - top), species[best], of)


def who(p, cut, species):
    """What each voice is taken for, from its chances: "neither", "dugong", another animal, or for example "dolphin or dugong?". cut: log-odds of a dugong call from which a voice is listed.

    A dugong is what reaches the cut and is at least MORE times as likely a dugong as another animal. The cut can be far below one half, because
    many real calls were never marked. For other animals there is no such reason: everything else is listed only if it is more likely than not
    one of the animals. It is another animal if that is at least MUCH times as likely as a dugong, else either.
    """
    dugong, others, name = p[:, 1], p[:, 2:].sum(1), animal(p, species)
    either = np.char.add([family(n) for n in name], OR_DUGONG) if len(p) else name
    out = np.where(odds(dugong + others) >= max(cut, 0), np.where(others >= MUCH * dugong, name, either), NEITHER)
    return np.where((odds(dugong) >= cut) & (dugong >= MORE * others), DUGONG, out)


def score(model, x, p):
    """Log-odds that a sound is a dugong call, and whether it looks like a trill. p: from `chances`."""
    q, r = model["kind_quantiles"], model["kind_levels"]
    z = np.empty(x.shape, np.float32)
    for c, v in enumerate(x.astype(np.float32).T):                    # each measurement to its rank among marked calls
        u = 0.5 * (np.interp(v, q[:, c], r) - np.interp(-v, -q[::-1, c], -r[::-1]))
        u[v + np.float32(1e-7) > q[-1, c]] = 1                        # single precision, as when the rule was learned
        u[v - np.float32(1e-7) < q[0, c]] = 0
        z[:, c] = ndtri(u).clip(ndtri(1e-7), ndtri(1 - 1e-7))
    return odds(p[:, 1]), z @ model["kind_weight"] + model["kind_offset"] > 0


def load(path):
    with np.load(path, allow_pickle=False) as f:
        model = {k: f[k] for k in f.files}
    if list(model.get("features", ())) != FEATURES:
        raise SystemExit(f"{path} is no naming model, or was taught with other measurements than this version of the tool makes")
    if int(model.get("bins", 288)) != BINS:
        raise SystemExit(f"{path} was taught with sounds that were heard with another upper limit")
    model.setdefault("species", np.array([NEITHER, DUGONG, DOLPHIN]))  # version 3 did not write them down
    return model
