"""Paired Monte Carlo design with the same latent errors across sorting regimes."""

import numpy as np

from .data import Assay
from .estimate import fit

SLOPE = 0.8
SIGMA = 0.45
TAU = 0.7
BATCHES = 24
REPLICATES = 8


def simulate(seed, sorting):
    """A synthetic descriptor with equal marginal variance in each regime."""
    if not 0 <= sorting <= 1:
        raise ValueError("Sorting fraction outside [0,1]")
    rng = np.random.default_rng(seed)
    shape = (BATCHES, REPLICATES)
    center = rng.standard_normal((BATCHES, 1))
    u = rng.normal(0, TAU, (BATCHES, 1))
    x = np.sqrt(sorting) * center + np.sqrt(1 - sorting) * rng.standard_normal(shape)
    latent = 0.15 + SLOPE * x + u + rng.normal(0, SIGMA, shape)
    rows = []
    for (batch, rep), v in np.ndenumerate(latent):
        y = float(v)
        limits = [None, -1.0] if y < -1.0 else ([1.3, None] if y > 1.3 else [y, y])
        rows.append(
            {"batch": f"B{batch:02}", "x": float(x[batch, rep]), "bounds": limits}
        )
    return Assay.from_rows(rows)


def summarize(fits, repeats):
    if not fits:
        return {"failures": repeats}
    delta = np.asarray([r["slope"] - SLOPE for r in fits])
    valid = [r for r in fits if r["slope_95"] is not None]
    covered = sum(r["slope_95"][0] <= SLOPE <= r["slope_95"][1] for r in valid)
    return {
        "failures": repeats - len(fits),
        "mean_bias": float(delta.mean()),
        "rmse": float(np.sqrt(np.mean(delta**2))),
        "slope_sd": float(delta.std(ddof=1)) if len(fits) > 1 else None,
        "mean_icc": float(np.mean([r["intraclass_correlation"] for r in fits])),
        "intervals": len(valid),
        "mean_se": float(np.mean([r["slope_se"] for r in valid])) if valid else None,
        "covered": covered,
        "coverage": covered / len(valid) if valid else None,
    }


def study(seed=473, repeats=80):
    if type(repeats) is not int or repeats < 2:
        raise ValueError("Study requires at least two repeats")
    reports = []
    for sorting in (0.0, 0.95):
        grouped = []
        independent = []
        within = []
        censored = []
        for i in range(repeats):
            data = simulate(seed + i, sorting)
            design = data.diagnostics()
            within.append(design["within_x_fraction"])
            censored.append(1 - design["exact"] / design["rows"])
            for mixed, records in [(True, grouped), (False, independent)]:
                try:
                    records.append(fit(data, mixed=mixed))
                except ArithmeticError:
                    # Keep the denominator visible when a likelihood fails.
                    continue
        reports.append(
            {
                "sorting": sorting,
                "mean_within_fraction": float(np.mean(within)),
                "mean_censored": float(np.mean(censored)),
                "grouped": summarize(grouped, repeats),
                "independent": summarize(independent, repeats),
            }
        )
    return {
        "seed": seed,
        "repeats": repeats,
        "batches": BATCHES,
        "replicates": REPLICATES,
        "slope": SLOPE,
        "tau": TAU,
        "sigma": SIGMA,
        "reports": reports,
    }
