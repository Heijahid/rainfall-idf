import math

import numpy as np
import pytest
from scipy import stats

from rainfall_idf import (fit_idf_equation, gumbel_frequency_factor, gumbel_parameters,
                          gumbel_quantile, idf_table, imd_depth, lp3_quantile, read_series)
from rainfall_idf.idf import intensity_from_equation

DATA = read_series("data/synthetic_annual_max_24h.csv", "max_24h_mm")


def test_gumbel_factor_known_values():
    # Standard textbook values (Chow): K(10)=1.305, K(50)=2.592, K(100)=3.137
    assert gumbel_frequency_factor(10) == pytest.approx(1.3046, abs=1e-3)
    assert gumbel_frequency_factor(50) == pytest.approx(2.5923, abs=1e-3)
    assert gumbel_frequency_factor(100) == pytest.approx(3.1367, abs=1e-3)


def test_gumbel_matches_scipy_distribution():
    mu, beta = gumbel_parameters(DATA)
    for T in (2, 10, 100):
        assert gumbel_quantile(DATA, T) == pytest.approx(stats.gumbel_r.ppf(1 - 1 / T, mu, beta), rel=1e-9)


def test_quantiles_increase_with_return_period():
    q = [gumbel_quantile(DATA, T) for T in (2, 5, 10, 50, 100)]
    assert q == sorted(q)


def test_lp3_reduces_to_lognormal_when_skew_zero():
    # symmetric log-data -> skew ~ 0 -> K equals the normal quantile
    y = np.array([1.8, 1.9, 2.0, 2.1, 2.2])
    x = 10 ** y
    expected = 10 ** (y.mean() + stats.norm.ppf(0.9) * y.std(ddof=1))
    assert lp3_quantile(x, 10) == pytest.approx(expected, rel=1e-6)


def test_imd_reduction():
    assert imd_depth(120, 1440) == pytest.approx(120)
    assert imd_depth(120, 180) == pytest.approx(120 * (3 / 24) ** (1 / 3))  # = 60 mm
    assert imd_depth(120, 180) == pytest.approx(60.0)


def test_idf_table_shapes_and_monotonic():
    t = idf_table(DATA)
    assert t["depth_mm"].shape == (6, 10)
    assert np.all(np.diff(t["depth_mm"], axis=1) > 0)           # deeper for longer durations
    assert np.all(np.diff(t["intensity_mm_per_h"], axis=1) < 0)  # intensity falls with duration
    assert np.all(np.diff(t["depth_mm"], axis=0) > 0)            # larger for rarer events


def test_factor_scales_depths():
    a = idf_table(DATA)["depth_mm"]
    b = idf_table(DATA, daily_to_24h_factor=1.13)["depth_mm"]
    assert np.allclose(b, a * 1.13)


def test_fit_recovers_known_sherman_parameters():
    a, b, c, d = 900.0, 0.17, 8.0, 0.8
    Ts, ts = [2, 5, 10, 25, 50, 100], [5, 10, 15, 30, 60, 120, 180, 360, 720, 1440]
    table = {"return_periods": Ts, "durations_min": ts,
             "intensity_mm_per_h": np.array([[a * T**b / (t + c) ** d for t in ts] for T in Ts])}
    f = fit_idf_equation(table)
    assert f["a"] == pytest.approx(a, rel=1e-3)
    assert f["b"] == pytest.approx(b, rel=1e-3)
    assert f["c"] == pytest.approx(c, rel=1e-2)
    assert f["d"] == pytest.approx(d, rel=1e-3)
    assert f["r2_log"] > 0.9999


def test_fit_on_real_style_table_is_reasonable():
    t = idf_table(DATA, daily_to_24h_factor=1.13)
    f = fit_idf_equation(t)
    assert f["r2_log"] > 0.98
    assert f["mape_percent"] < 15
    assert intensity_from_equation(f, 50, 60) > intensity_from_equation(f, 5, 60)


def test_input_validation():
    with pytest.raises(ValueError):
        gumbel_quantile([1, 2, 3], 10)
    with pytest.raises(ValueError):
        gumbel_quantile([10, 20, 30, 40, -5], 10)
    with pytest.raises(ValueError):
        gumbel_frequency_factor(1)
    with pytest.raises(ValueError):
        imd_depth(100, 0)
