import numpy as np

from censoredqsar.experiment import experiment, limits


def test_limits_cover_measurement():
    y = np.linspace(-4, 4, 50)
    a, b = limits(y, 1)
    assert np.all(a <= y) and np.all(y <= b)
    assert np.array_equal(a == b, np.abs(y) < 1)


def test_synthetic_recovery():
    r = experiment()["methods"]
    assert r["likelihood"]["rmse"] < r["clipped"]["rmse"]
