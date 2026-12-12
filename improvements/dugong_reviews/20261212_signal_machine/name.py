"""Give heard voices a name from the annotations that already exist.

The annotator's marks are positives. Everything else is unlabelled, not
negative. If marks miss calls at random, P(marked | sound) = c * P(dugong | sound),
so a plain regularised classifier of marked against the rest ranks correctly.
No mining: re-weighting confident "negatives" would punish the unmarked calls.

Every April date group is scored by a model that never saw it.
"""
import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import QuantileTransformer

import data
import describe
import table as T

GROUPS = "ABCD"
LOUDNESS = ("peak_db", "mean_db", "log_score", "odds_mean", "odds_max", "odds_low")


def columns(names, near=True):
    own = [describe.NAMES.index(n) for n in names]
    return own, list(range(len(T.NEAR))) if near else []


def matrix(t, near=True, drop=()):
    own = [i for i, n in enumerate(describe.NAMES) if n not in drop]
    x = t["x"][:, own]
    return np.concatenate((x, t["near"]), 1) if near else x


def groups(rec):
    inv = data.inventory()
    return np.array([inv[r]["group"] if r in inv else "J" for r in rec])


def target(t):
    """1 marked as chirp or trill, 0 unlabelled, -1 marked as something else (left out of fitting)."""
    w = t["word"]
    return np.where(np.isin(w, data.KINDS), 1, np.where(w == "", 0, -1))


def weights(t, y):
    """Each recording counts with the square root of its marks, so one long bout cannot own the model."""
    w = np.ones(len(y))
    for r in np.unique(t["rec"][y == 1]):
        m = (t["rec"] == r) & (y == 1)
        w[m] = 1 / np.sqrt(m.sum())
    if (y == 1).any():
        w[y == 1] *= (y == 1).sum() / w[y == 1].sum()
    return w


def trees(seed=0):
    return HistGradientBoostingClassifier(max_iter=250, learning_rate=0.04, max_leaf_nodes=12, min_samples_leaf=25,
                                          l2_regularization=5.0, max_features=0.4, random_state=seed)


def logistic():
    return make_pipeline(QuantileTransformer(output_distribution="normal", n_quantiles=200, subsample=None),
                         LogisticRegression(C=0.05, max_iter=2000))


def fit(x, y, w, bags=6):
    models = []
    for s in range(bags):
        m = trees(s)
        m.fit(x, y, sample_weight=w)
        models.append(m)
    return models


def apply(models, x):
    p = np.mean([m.predict_proba(x)[:, 1] for m in models], 0).clip(1e-7, 1 - 1e-7)
    return np.log(p / (1 - p))


def held_out(x, t, y=None, learner=fit):
    """Log-odds for every call from a model fitted on the other three date groups."""
    y = target(t) if y is None else y
    g = groups(t["rec"])
    w = weights(t, y)
    out = np.full(len(y), np.nan)
    for h in GROUPS:
        tr = (g != h) & (y >= 0)
        if (g == h).any():
            out[g == h] = apply(learner(x[tr], y[tr], w[tr]), x[g == h])
    return out


def ranked(t, score):
    """Pool for score.report."""
    out = {}
    for r in np.unique(t["rec"]):
        i = np.flatnonzero(t["rec"] == r)
        out[r] = (np.array([(t["ev"][j]["start"], t["ev"][j]["end"]) for j in i]), np.asarray(score)[i], i)
    return out
