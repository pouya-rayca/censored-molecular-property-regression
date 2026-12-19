"""Estimate model parameters and expose structural and numerical diagnostics."""

import numpy as np
from scipy.optimize import minimize

from .data import Assay
from .likelihood import evaluate

LOG_MIN = -5.0
LOG_MAX = 4.0


def _initial(data, mixed):
    exact = data.lo == data.hi
    if np.linalg.matrix_rank(data.x) < 2:
        raise ValueError("Constant covariate cannot identify a slope")
    if len(np.unique(data.lo[exact])) < 2 or len(data.x) < 5:
        raise ValueError("Require at least five rows and two distinct exact readings")
    if mixed and (len(data.batch) < 3 or np.sum(data.sizes > 1) < 2):
        raise ValueError("Require three batches and replication in at least two")
    response = np.where(np.isfinite(data.lo), data.lo, data.hi)
    bounded = np.isfinite(data.lo) & np.isfinite(data.hi)
    response[bounded] = (data.lo[bounded] + data.hi[bounded]) / 2
    beta = np.linalg.lstsq(data.x, response, rcond=None)[0]
    residual = response - data.x @ beta
    if np.std(residual) < 1e-8:
        raise ValueError("No residual variation in initialization")
    sigma = max(0.1, np.std(residual))
    if mixed:
        means = data.totals(residual) / data.sizes
        return np.r_[
            beta,
            np.log(max(0.1, np.std(residual - means[data.group]))),
            np.log(max(0.1, np.std(means))),
        ]
    return np.r_[beta, np.log(sigma)]


def information(data, theta, nodes):
    """Observed information from the central difference of marginal scores."""
    columns = []
    for direction in np.eye(len(theta)):
        h = 2e-5
        a = evaluate(data, theta + h * direction, nodes).gradient
        b = evaluate(data, theta - h * direction, nodes).gradient
        columns.append((b - a) / (2 * h))
    info = np.column_stack(columns)
    return 0.5 * (info + info.T)


def fit(data: Assay, *, mixed=True, nodes=48):
    """Fit the grouped model or the independent censored baseline."""
    if type(nodes) is not int or not 3 <= nodes <= 64:
        raise ValueError("Choose 3 to 64 nodes so the rule can be doubled")
    theta = _initial(data, mixed)

    def loss(q):
        result = evaluate(data, q, nodes)
        return -result.value, -result.gradient

    opt = minimize(
        loss,
        theta,
        jac=True,
        method="L-BFGS-B",
        bounds=[(None, None)] * 2 + [(LOG_MIN, LOG_MAX)] * (len(theta) - 2),
        options={"maxiter": 250, "ftol": 1e-12, "gtol": 1e-6},
    )
    if not opt.success:
        raise ArithmeticError(str(opt.message))
    beta = opt.x
    coarse = evaluate(data, beta, nodes)
    refined = evaluate(data, beta, nodes * 2)
    shift = abs(coarse.value - refined.value)
    score = float(np.max(np.abs(refined.gradient)))
    sigma = float(np.exp(beta[2]))
    tau = float(np.exp(beta[3])) if mixed else 0.0
    edge = bool(np.any((beta[2:] < LOG_MIN + 1e-4) | (beta[2:] > LOG_MAX - 1e-4)))
    info = information(data, beta, nodes * 2)
    eigen = np.linalg.eigvalsh(info)
    flags = []
    if edge:
        flags.append("scale_boundary")
    if shift > 1e-5 or score > 1e-3:
        flags.append("check_quadrature_or_optimization")
    if eigen[0] <= 1e-9 * eigen[-1] or eigen[0] <= 0:
        flags.append("unstable_information")
    se = None
    interval = None
    if not flags:
        se = float(np.sqrt(np.linalg.inv(info)[1, 1]))
        interval = [float(beta[1] - 1.96 * se), float(beta[1] + 1.96 * se)]
    return {
        "model": "batch_intercept" if mixed else "independent",
        "intercept": float(beta[0]),
        "slope": float(beta[1]),
        "sigma": sigma,
        "tau": tau,
        "intraclass_correlation": tau**2 / (sigma**2 + tau**2),
        "log_likelihood": refined.value,
        "slope_se": se,
        "slope_95": interval,
        "diagnostics": {
            "warnings": flags,
            "iterations": int(opt.nit),
            "max_abs_score": score,
            "information_eigenvalues": eigen.tolist(),
            "nodes": nodes if mixed else None,
            "log_likelihood_change_on_doubling": shift,
        },
        "conditional_offsets": [
            {"batch": name, "mean": float(m), "sd": float(s)}
            for name, m, s in zip(data.batch, refined.offsets, refined.uncertainty)
        ]
        if mixed
        else [],
    }


def compare(data, nodes=48):
    return {
        "design": data.diagnostics(),
        "independent": fit(data, mixed=False),
        "grouped": fit(data, nodes=nodes),
    }
