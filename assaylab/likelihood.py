"""Adaptive quadrature and posterior expectations for Gaussian random intercepts."""

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from scipy.special import log_ndtr, logsumexp, roots_hermitenorm

from .data import Assay

LOG_SQRT_2PI = 0.5 * np.log(2 * np.pi)


def conditional(mu, sigma, lo, hi):
    """Log likelihood and derivatives in location and log standard deviation.

    Arrays carry one row per measurement and one column per quadrature node.
    Limits are one dimensional. Narrow intervals use the midpoint density
    when both the width and the implied change of log density are tiny.
    """
    exact = lo == hi
    a = (lo[:, None] - mu) / sigma
    b = (hi[:, None] - mu) / sigma
    logp = np.empty_like(a)
    location = np.empty_like(a)
    scale = np.empty_like(a)
    r = a[exact]
    logp[exact] = -0.5 * r * r - np.log(sigma) - LOG_SQRT_2PI
    location[exact] = r / sigma
    scale[exact] = r * r - 1
    if np.all(exact):
        return logp, location, scale
    left, right = a[~exact], b[~exact]
    width = (hi[~exact] - lo[~exact])[:, None] / sigma
    tiny = width * (1 + np.abs(left)) < 1e-5
    # Use survival probabilities if both limits are in the right tail.
    upper = log_ndtr(np.where(left > 0, -left, right))
    lower = log_ndtr(np.where(left > 0, -right, left))
    with np.errstate(divide="ignore"):
        mass = upper + np.log(-np.expm1(lower - upper))
    if np.any(~np.isfinite(mass) & ~tiny):
        raise ArithmeticError("Unresolved interval probability")
    mass[tiny] = 0

    def ratio(z):
        return np.exp(-0.5 * z * z - LOG_SQRT_2PI - mass)

    p, q = ratio(left), ratio(right)
    loc = (p - q) / sigma
    spread = (
        np.where(np.isfinite(left), left, 0) * p
        - np.where(np.isfinite(right), right, 0) * q
    )
    if tiny.any():
        r = 0.5 * (left[tiny] + right[tiny])
        mass[tiny] = (
            -0.5 * r * r
            - LOG_SQRT_2PI
            + np.broadcast_to(np.log(width), tiny.shape)[tiny]
        )
        loc[tiny] = r / sigma
        spread[tiny] = r * r - 1
    logp[~exact] = mass
    location[~exact] = loc
    scale[~exact] = spread
    return logp, location, scale


def _adapt(data, eta, sigma, tau):
    """Locate each unique posterior mode on a standard normal latent axis."""
    mode = np.zeros(len(data.batch))
    low = np.full_like(mode, -np.inf)
    high = np.full_like(mode, np.inf)
    for _ in range(60):
        mean = eta + tau * mode[data.group]
        _, dm, ds = conditional(mean[:, None], sigma, data.lo, data.hi)
        score = tau * data.totals(dm[:, 0]) - mode
        # The curvature is the complement of the truncated Gaussian variance.
        loss = np.clip((sigma * dm[:, 0]) ** 2 - ds[:, 0], 0, 1)
        precision = 1 + (tau / sigma) ** 2 * data.totals(loss)
        step = score / precision
        if np.max(np.abs(step) * np.sqrt(precision)) < 1e-8:
            return mode, 1 / np.sqrt(precision)
        low = np.where(score > 0, mode, low)
        high = np.where(score < 0, mode, high)
        new = mode + step
        outside = (new < low) | (new > high)
        new[outside] = 0.5 * (low[outside] + high[outside])
        mode = new
    raise ArithmeticError("Conditional mode did not converge")


@lru_cache(maxsize=32)
def _rule(nodes):
    if type(nodes) is not int or not 3 <= nodes <= 128:
        raise ValueError("Choose 3 to 128 quadrature nodes")
    roots, weights = roots_hermitenorm(nodes)
    return roots, np.log(weights) - LOG_SQRT_2PI


@dataclass(frozen=True)
class Evaluation:
    value: float
    gradient: np.ndarray
    offsets: np.ndarray
    uncertainty: np.ndarray


def evaluate(data: Assay, params, nodes=48):
    """Integrate the log likelihood. A three-parameter fit sets tau exactly to zero."""
    theta = np.asarray(params, dtype=float)
    if theta.shape not in ((3,), (4,)) or not np.isfinite(theta).all():
        raise ValueError("Expected intercept, slope, log sigma and optional log tau")
    eta = data.x @ theta[:2]
    sigma = np.exp(theta[2])
    if len(theta) == 3:
        p, m, s = conditional(eta[:, None], sigma, data.lo, data.hi)
        zero = np.zeros(len(data.batch))
        return Evaluation(
            float(p.sum()), np.r_[data.x.T @ m[:, 0], s.sum()], zero, zero
        )
    tau = np.exp(theta[3])
    roots, log_weights = _rule(nodes)
    mode, width = _adapt(data, eta, sigma, tau)
    z = mode[:, None] + width[:, None] * roots
    b = tau * z
    p, m, s = conditional(eta[:, None] + b[data.group], sigma, data.lo, data.hi)
    # Transform the normal integration measure by z = mode + width * root.
    joint = (
        data.totals(p) + log_weights + np.log(width[:, None]) + 0.5 * (roots**2 - z**2)
    )
    batch_ll = logsumexp(joint, axis=1)
    post = np.exp(joint - batch_ll[:, None])
    offset = np.sum(post * b, axis=1)
    sd = np.sqrt(np.sum(post * (b - offset[:, None]) ** 2, axis=1))
    # Fisher identity at fixed z. The quadrature proposal is computational only.
    row_weights = post[data.group]
    mean_grad = (m * row_weights).sum(axis=1)
    score = np.r_[
        data.x.T @ mean_grad, (s * row_weights).sum(), (data.totals(m) * b * post).sum()
    ]
    return Evaluation(float(batch_ll.sum()), score, offset, sd)
