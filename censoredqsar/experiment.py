"""Quantify slope attenuation from replacing censored values with limits."""

import json

import numpy as np

from .model import fit


def limits(y, threshold):
    return np.where(y <= -threshold, -np.inf, np.minimum(y, threshold)), np.where(
        y >= threshold, np.inf, np.maximum(y, -threshold)
    )


def experiment():
    rng = np.random.default_rng(107)
    slopes = []
    for _ in range(40):
        x = rng.normal(size=(120, 1))
        y = 0.8 * x[:, 0] + rng.normal(scale=0.5, size=len(x))
        lo, hi = limits(y, 1.2)
        clipped = np.clip(y, -1.2, 1.2)
        fitted, _ = fit(x, lo, hi, 0.2)
        naive, _ = fit(x, clipped, clipped, 0.2)
        slopes.append([fitted[1], naive[1]])
    out = {}
    for method, values in zip(["likelihood", "clipped"], np.array(slopes).T):
        out[method] = {
            "mean_slope": float(values.mean()),
            "rmse": float(np.sqrt(np.mean((values - 0.8) ** 2))),
        }
    return {"truth": 0.8, "methods": out}


if __name__ == "__main__":
    print(json.dumps(experiment(), sort_keys=True, allow_nan=False, indent=2))
