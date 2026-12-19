import numpy as np
import pytest

from censoredqsar.model import dataset, fit, log_probability


def test_long_tails():
    p = log_probability(
        np.zeros(4), 1, np.array([10, -11, -np.inf, 0]), np.array([11, -10, 0, np.inf])
    )
    assert p[0] == pytest.approx(p[1])
    assert np.isfinite(p).all()
    assert np.exp(p[2:]).sum() == pytest.approx(1)


def test_exact_constant_design():
    y = np.array([1.0, 2.0, 3.0])
    w, s = fit(np.ones((3, 3)), y, y, 1)
    assert w[0] == pytest.approx(2)
    assert s == pytest.approx(y.std())


@pytest.mark.parametrize("bounds", [[[None, None]], [[2, 1]], [[0, np.nan]], []])
def test_bad_limit(bounds):
    with pytest.raises(ValueError):
        dataset({"smiles": ["C"], "bounds": bounds})
