import numpy as np
from scipy.spatial import cKDTree


def null_check(xy, labels, a, b, covariate, k=6, n_perm=999, n_bins=10, seed=0):
    """Compare a global shuffle null with a null that shuffles within bands of a covariate.

    xy         : (n, 2) array of cell coordinates
    labels     : length-n array of cell-type labels
    a, b       : the two labels to test (does b sit next to a?)
    covariate  : length-n array, a measurable stand-in for a hidden structure
                 (for example distance to the nearest vessel)
    Returns a dict with the observed fraction, each null's mean, ratio and p-value.
    """
    rng = np.random.default_rng(seed)
    xy = np.asarray(xy, dtype=float)
    labels = np.asarray(labels)
    covariate = np.asarray(covariate, dtype=float)
    n = len(labels)
    nb = cKDTree(xy).query(xy, k=k + 1)[1][:, 1:]
    is_a = labels == a

    def frac(lab):
        return (lab[nb[is_a]] == b).mean()

    obs = frac(labels)

    null_global = np.array([frac(rng.permutation(labels)) for _ in range(n_perm)])

    edges = np.quantile(covariate, np.linspace(0, 1, n_bins + 1))
    band = np.clip(np.digitize(covariate, edges[1:-1]), 0, n_bins - 1)
    groups = [np.where(band == g)[0] for g in range(n_bins)]

    def strat():
        out = labels.copy()
        for g in groups:
            out[g] = rng.permutation(labels[g])
        return out

    null_strat = np.array([frac(strat()) for _ in range(n_perm)])

    def summarize(null):
        return {
            "null_mean": float(null.mean()),
            "ratio": float(obs / null.mean()) if null.mean() > 0 else float("nan"),
            "p": float((1 + (null >= obs).sum()) / (n_perm + 1)),
        }

    return {
        "n_cells": int(n),
        "n_a": int(is_a.sum()),
        "n_b": int((labels == b).sum()),
        "observed_fraction": float(obs),
        "global_shuffle": summarize(null_global),
        "stratified_shuffle": summarize(null_strat),
    }
