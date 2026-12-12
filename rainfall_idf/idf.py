"""Build Intensity-Duration-Frequency (IDF) tables from annual-maximum DAILY rainfall.

Short durations are estimated from the 24-hour depth with the empirical
reduction formula commonly attributed to the Indian Meteorological Department (IMD):

    P_t = P_24 * (t / 24) ** (1/3)        (t in hours)

This is an approximation used when no sub-daily (pluviograph) record exists.
If you have pluviograph data, fit your own annual maxima per duration instead.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import curve_fit

from .frequency import quantiles

DEFAULT_RETURN_PERIODS = (2, 5, 10, 25, 50, 100)
DEFAULT_DURATIONS_MIN = (5, 10, 15, 30, 60, 120, 180, 360, 720, 1440)


def imd_depth(p24: float, duration_min: float) -> float:
    """Rainfall depth (mm) for a duration, from the 24 h depth (IMD reduction)."""
    if duration_min <= 0:
        raise ValueError("Duration must be positive.")
    return p24 * (duration_min / 60.0 / 24.0) ** (1.0 / 3.0)


def idf_table(
    annual_max_24h,
    return_periods=DEFAULT_RETURN_PERIODS,
    durations_min=DEFAULT_DURATIONS_MIN,
    method: str = "gumbel",
    daily_to_24h_factor: float = 1.0,
) -> dict:
    """Return dict with 'return_periods', 'durations_min', 'depth_mm', 'intensity_mm_per_h'.

    daily_to_24h_factor: multiplier applied to fixed-interval daily maxima to
    approximate true 24 h maxima (1.13 is a commonly used value; default 1.0).
    """
    if daily_to_24h_factor <= 0:
        raise ValueError("daily_to_24h_factor must be positive.")
    data = np.asarray(annual_max_24h, dtype=float) * daily_to_24h_factor
    p24 = quantiles(data, return_periods, method)
    depth = np.array([[imd_depth(p24[float(T)], d) for d in durations_min] for T in return_periods])
    hours = np.array(durations_min, dtype=float) / 60.0
    return {
        "return_periods": list(return_periods),
        "durations_min": list(durations_min),
        "depth_mm": depth,
        "intensity_mm_per_h": depth / hours,
        "method": method,
    }


def _sherman(X, a, b, c, d):
    T, t = X
    return a * T**b / (t + c) ** d


def fit_idf_equation(table: dict) -> dict:
    """Fit i = a * T^b / (t + c)^d  (i in mm/h, T in years, t in minutes).

    Fitted in log space so short and long durations weigh equally.
    Returns parameters and goodness of fit (R2 in log space, mean absolute % error).
    """
    T = np.repeat(np.array(table["return_periods"], dtype=float), len(table["durations_min"]))
    t = np.tile(np.array(table["durations_min"], dtype=float), len(table["return_periods"]))
    i = np.asarray(table["intensity_mm_per_h"], dtype=float).ravel()

    def log_model(X, loga, b, c, d):
        T_, t_ = X
        return loga + b * np.log(T_) - d * np.log(t_ + c)

    p0 = [np.log(500.0), 0.2, 10.0, 0.8]
    bounds = ([-5, 0.0, 0.0, 0.05], [15, 1.5, 120.0, 1.5])
    popt, _ = curve_fit(log_model, (T, t), np.log(i), p0=p0, bounds=bounds, maxfev=50000)
    a, b, c, d = float(np.exp(popt[0])), float(popt[1]), float(popt[2]), float(popt[3])

    pred = _sherman((T, t), a, b, c, d)
    ss_res = float(np.sum((np.log(i) - np.log(pred)) ** 2))
    ss_tot = float(np.sum((np.log(i) - np.log(i).mean()) ** 2))
    return {
        "a": a, "b": b, "c": c, "d": d,
        "r2_log": 1.0 - ss_res / ss_tot if ss_tot else 1.0,
        "mape_percent": float(np.mean(np.abs(pred - i) / i) * 100.0),
        "equation": f"i = {a:.2f} * T^{b:.3f} / (t + {c:.2f})^{d:.3f}   [i mm/h, T years, t minutes]",
    }


def intensity_from_equation(fit: dict, T: float, duration_min: float) -> float:
    return float(_sherman((T, duration_min), fit["a"], fit["b"], fit["c"], fit["d"]))
