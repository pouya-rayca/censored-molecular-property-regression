"""Resample compounds with their censoring limits and refit the standardized model each time. Percentiles summarize successful fits only. Report discarded draws so a poorly identified experiment is visible."""

import numpy as np

from .model import NAMES, dataset, fit


def audit(data, result):
    x, lo, hi = dataset(data)
    n = data.get("replicates", 100)
    if type(n) != int or not 1 <= n <= 5000:
        raise ValueError("invalid replicate count")
    rng = np.random.default_rng(data.get("seed", 0))
    samples = []
    for _ in range(n):
        ix = rng.integers(len(lo), size=len(lo))
        try:
            w, _ = fit(x[ix], lo[ix], hi[ix], data.get("penalty", 1))
        except ValueError:
            continue
        samples.append(w)
    intervals = {}
    if samples:
        for name, col in zip(NAMES, np.asarray(samples).T):
            intervals[name] = np.percentile(col, [2.5, 50, 97.5]).tolist()
    return {
        "successful": len(samples),
        "discarded": n - len(samples),
        "percentiles": intervals,
    }
