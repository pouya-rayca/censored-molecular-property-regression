"""Design checks, optimizer invariants and Monte Carlo reporting."""

import json
from pathlib import Path

import numpy as np
import pytest

from assaylab import Assay, fit
from assaylab.estimate import compare
from assaylab.study import simulate, study, summarize

FIXTURE = Path(__file__).parents[1] / "fixture.json"


def rows():
    return json.loads(FIXTURE.read_text())


@pytest.mark.parametrize(
    "invalid",
    [
        {"bounds": [None, None]},
        {"bounds": [1, 0]},
        {"bounds": [np.nan, 1]},
        {"batch": "  "},
        {"bounds": [1]},
        {"x": True},
        {"x": None},
        {"batch": 2},
        {"x": np.inf},
        {"extra": 1},
    ],
)
def test_bad_row(invalid):
    with pytest.raises(ValueError):
        Assay.from_rows([rows()[0] | invalid])


def test_order_independence_and_group_counts():
    table = rows()
    data = Assay.from_rows(table)
    result = compare(data)
    other = fit(Assay.from_rows(table[::-1]))
    grouped = result["grouped"]
    assert grouped["diagnostics"]["warnings"] == []
    assert result["design"]["interval"] == 1
    assert result["design"]["within_x_fraction"] == 1
    assert grouped["slope"] == pytest.approx(other["slope"], abs=1e-7)
    assert grouped["log_likelihood"] > result["independent"]["log_likelihood"]
    assert [r["batch"] for r in other["conditional_offsets"]] == sorted(data.batch)
    json.dumps(result, allow_nan=False)


def test_origin_and_scale_equivariance():
    data = rows()
    base = fit(Assay.from_rows(data))
    for row in data:
        row["bounds"] = [2 * x + 3 if x is not None else x for x in row["bounds"]]
    scaled = fit(Assay.from_rows(data))
    assert scaled["intercept"] == pytest.approx(2 * base["intercept"] + 3)
    for k in ("sigma", "tau", "slope", "slope_se"):
        assert scaled[k] == pytest.approx(2 * base[k], rel=1e-5)


def test_no_replication_for_variance_components():
    data = Assay.from_rows([r | {"batch": str(i)} for i, r in enumerate(rows())])
    with pytest.raises(ValueError, match="replication"):
        fit(data)
    assert fit(data, mixed=False)["tau"] == 0


def test_homogeneous_design_rejected():
    with pytest.raises(ValueError, match="Constant"):
        fit(Assay.from_rows([r | {"x": 0} for r in rows()]))


def test_numerical_underresolution_is_visible():
    result = fit(simulate(475, 0.95), nodes=15)
    assert "check_quadrature_or_optimization" in result["diagnostics"]["warnings"]
    assert result["slope_95"] is None


def test_reporting_keeps_failed_denominators():
    assert summarize([], 3) == {"failures": 3}
    result = summarize(
        [{"slope": 1.1, "slope_95": None, "intraclass_correlation": 0.2}], 3
    )
    assert result["failures"] == 2
    assert result["coverage"] is None


def test_sorting_design_and_reproducibility():
    assert simulate(4, 1.0).diagnostics()["within_x_fraction"] < 1e-20
    a = study(7, 2)
    assert a == study(7, 2)
    assert (
        a["reports"][0]["mean_within_fraction"]
        > a["reports"][1]["mean_within_fraction"]
    )
