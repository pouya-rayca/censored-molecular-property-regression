"""Oracles using direct integration and a marginal multivariate normal."""

import json
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.stats import multivariate_normal, norm

from assaylab import Assay
from assaylab.likelihood import conditional, evaluate
from censoredqsar.model import log_probability

FIXTURE = Path(__file__).parents[1] / "fixture.json"


def dataset():
    return Assay.from_rows(json.loads(FIXTURE.read_text()))


def test_exact_likelihood_and_posterior_closed_form():
    rng = np.random.default_rng(42)
    rows = []
    for group, n in enumerate([1, 4, 8, 2]):
        for x, y in rng.normal(size=(n, 2)):
            rows.append({"batch": str(group), "x": float(x), "bounds": [float(y)] * 2})
    data = Assay.from_rows(rows)
    sigma, tau = 0.37, 1.8
    theta = [0.1, 0.2, np.log(sigma), np.log(tau)]
    result = evaluate(data, theta, 3)
    residual = data.lo - data.x @ theta[:2]
    same = np.equal.outer(data.group, data.group)
    cov = tau**2 * same + sigma**2 * np.eye(len(rows))
    want = multivariate_normal.logpdf(residual, cov=cov)
    assert result.value == pytest.approx(want, abs=1e-10)
    var = 1 / (1 / tau**2 + data.sizes / sigma**2)
    np.testing.assert_allclose(result.offsets, var * data.totals(residual) / sigma**2)
    np.testing.assert_allclose(result.uncertainty, np.sqrt(var))


def test_direct_integration_of_mixed_measurements():
    data = dataset()
    theta = [-0.1, 0.8, np.log(0.6), np.log(0.9)]
    result = evaluate(data, theta)

    def density(u, group):
        factor = norm.pdf(u, scale=0.9)
        for i in np.flatnonzero(data.group == group):
            mu = data.x[i] @ theta[:2] + u
            lo, hi = data.lo[i], data.hi[i]
            if lo == hi:
                factor *= norm.pdf(lo, mu, 0.6)
            else:
                factor *= norm.cdf(hi, mu, 0.6) - norm.cdf(lo, mu, 0.6)
        return factor

    masses = [
        quad(density, -10, 10, args=(g,), epsabs=1e-12)[0]
        for g in range(len(data.batch))
    ]
    assert result.value == pytest.approx(np.log(masses).sum(), abs=1e-9)


@pytest.mark.parametrize("mixed", [False, True])
def test_score_equals_likelihood_derivative(mixed):
    data = dataset()
    theta = np.array([0.3, 1.1, -0.5, -0.7][: 3 + mixed])
    score = evaluate(data, theta).gradient
    for axis, observed in zip(np.eye(len(theta)), score):
        delta = axis * 1e-5
        diff = evaluate(data, theta + delta).value - evaluate(data, theta - delta).value
        assert observed == pytest.approx(diff / 2e-5, abs=2e-8)


def test_reflection_and_narrow_tail_accuracy():
    a = np.array([10.0, 12.0, 38.0])
    b = np.array([10.0 + 1e-10, 12.2, np.inf])
    mu = np.zeros((3, 1))
    value, dm, ds = conditional(mu, 1.0, a, b)
    rev, flip, same = conditional(mu, 1.0, -b, -a)
    np.testing.assert_allclose(value, rev)
    np.testing.assert_allclose(dm, -flip)
    np.testing.assert_allclose(ds, same)
    assert value[0, 0] == pytest.approx(norm.logpdf(10) + np.log(b[0] - 10))
    assert value[2, 0] == pytest.approx(norm.logsf(38))
    assert np.isfinite(dm).all() and np.isfinite(ds).all()


def test_independent_likelihood_matches_original_implementation():
    data = dataset()
    mu = data.x @ np.array([0.2, -0.3])
    expected = log_probability(mu, 0.8, data.lo, data.hi)
    result = evaluate(data, [0.2, -0.3, np.log(0.8)])
    assert result.value == pytest.approx(expected.sum(), abs=1e-12)


def test_negligible_offsets_recover_independent_model():
    data = dataset()
    iid = evaluate(data, [0.0, 0.8, 0.0])
    mixed = evaluate(data, [0.0, 0.8, 0.0, -20])
    assert mixed.value == pytest.approx(iid.value, abs=1e-12)
    np.testing.assert_allclose(mixed.gradient[:3], iid.gradient)
    assert abs(mixed.gradient[-1]) < 1e-12
