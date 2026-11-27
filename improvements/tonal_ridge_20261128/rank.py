"""Acoustic event features and portable, deliberately small event scores."""
import numpy as np
from numba import njit


FEATURES = (
    "duration", "low_hz", "high_hz", "center_hz", "mean_excess_db", "peak_excess_db",
    "sideband_db", "endpoint_shift_hz", "ridge_fill", "roughness_bins_per_frame",
    "broadband_db", "scale", "slope_hz_s", "near_peak_span", "roughness_sq",
    "gentle_step_fraction", "spectral_tip_db", "excursion_hz", "extent_per_s",
    "concentration", "peak_over_mean", "near_peak_fraction", "ridge_strength",
    "cross_strength", "cross_iou", "cross_excess_db", "cross_hz_delta",
    "stronger_overlap", "nearby_repetitions", "nearby_strength", "local_candidate_density",
    "context_repetitions", "context_strength", "context_candidate_density",
)
FIRST_CONTEXT = FEATURES.index("cross_strength")
FIRST_RECURRENCE = FEATURES.index("nearby_repetitions")


@njit(cache=True)
def relational(x, strength):
    out = np.zeros((len(x), 11), np.float32)
    t = x[:,0].copy()
    for i in range(len(x)):
        start, stop, lower, upper, frequency = x[i,:5]
        duration = stop - start
        center = 0.5 * (start + stop)
        minbin = np.searchsorted(t, start - 4.6)
        maxbin = np.searchsorted(t, stop)
        for j in range(minbin, maxbin):
            if i == j:
                continue
            a,b,lo,hi,f = x[j,:5]
            intersection = min(stop,b) - max(start,a)
            if intersection <= 0:
                continue
            overlap = intersection / (max(stop,b) - min(start,a))
            df = abs(f-frequency)
            match = df <= max(280.0, min(750.0, 0.44 * (upper - lower + hi - lo)))
            if match:
                if x[i,12] != x[j,12]:
                    response = max(0.0, strength[j] - 8) * overlap
                    if response > out[i,0]:
                        out[i,0] = response
                        out[i,1] = overlap
                        out[i,2] = x[j,5]
                        out[i,3] = df
                if overlap >= 0.25:
                    out[i,4] = max(out[i,4], max(0.0, strength[j] - strength[i]))
        nearleft = np.searchsorted(t, center - 8)
        nearright = np.searchsorted(t, center + 8, side="right")
        last_near, last_far = -1e6, -1e6
        for j in range(nearleft, nearright):
            if strength[j] < 12.3:
                continue
            a,b,lo,hi,f = x[j,:5]
            time = 0.5 * (a+b)
            delta = abs(time-center)
            if delta < max(0.18, 0.5 * (duration+b-a) + 0.03):
                continue
            relative_duration = (b-a) / duration
            if delta <= 2:
                out[i,7] += 1
            out[i,10] += 1
            if relative_duration < 0.38 or relative_duration > 2.6 or abs(f-frequency) > max(350.0, 0.22*frequency):
                continue
            if a - last_far >= 0.14:
                out[i,8] += 1
                last_far = a
            out[i,9] = max(out[i,9], strength[j])
            if delta <= 2:
                if a - last_near >= 0.14:
                    out[i,5] += 1
                    last_near = a
                out[i,6] = max(out[i,6], strength[j])
    return out


def feature_matrix(x):
    x = np.ascontiguousarray(x[np.argsort(x[:,0], kind="stable")])
    sec = np.maximum(1e-5, x[:,1] - x[:,0])
    excursion = x[:,3] - x[:,2]
    strength = (x[:,5] + 0.5 * x[:,7] + 3 * np.minimum(.3, sec) +
                .002 * np.minimum(1000, excursion) - 1.3 * x[:,11])
    duration_quality = np.minimum(1, np.maximum(0, x[:,15] / sec))
    features = np.column_stack((
        sec, x[:,2:12], x[:,12], x[:,14:19], excursion,
        excursion / sec, x[:,8] / np.maximum(25, excursion),
        x[:,6] - x[:,5], duration_quality, strength, relational(x, strength),
    ))
    return x, np.ascontiguousarray(features, dtype=np.float32)


def predict(model, x):
    mode = model["mode"]
    if mode == "hand":
        return x[:, FEATURES.index("ridge_strength")]
    if mode == "logistic":
        return np.asarray(((x[:, :model["n_features"]] - model["mean"]) /
                            model["std"]) @ model["coefficients"] + model["intercept"], np.float64)
    if mode == "histogram":
        score = np.full(len(x), model["intercept"], dtype=np.float64)
        for tree in model["trees"]:
            feature, threshold, left, right, value = np.asarray(tree).T
            score += tree_score(x, feature.astype(np.int32), threshold, left.astype(np.int32),
                                right.astype(np.int32), value)
        return score
    raise ValueError(f"Unknown score mode {mode}")


@njit(cache=True)
def tree_score(x, feature, threshold, left, right, value):
    result = np.empty(len(x), np.float64)
    for i in range(len(x)):
        node = 0
        while feature[node] >= 0:
            node = left[node] if x[i,feature[node]] <= threshold[node] else right[node]
        result[i] = value[node]
    return result
