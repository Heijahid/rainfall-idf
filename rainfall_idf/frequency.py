"""Flood/rainfall frequency analysis: Gumbel (EV1) and Log-Pearson Type III.

All functions take a 1-D sequence of annual maxima (one value per year).
"""
from __future__ import annotations

import math

import numpy as np
from scipy import stats

EULER_GAMMA = 0.5772156649015329


def _clean(data) -> np.ndarray:
    x = np.asarray(data, dtype=float)
    if x.ndim != 1 or x.size < 5:
        raise ValueError("Need a 1-D series of at least 5 annual maxima.")
    if not np.all(np.isfinite(x)) or np.any(x <= 0):
        raise ValueError("All values must be positive, finite numbers.")
    return x


def _check_return_period(T: float) -> None:
    if not T > 1:
        raise ValueError("Return period must be greater than 1 year.")


def gumbel_frequency_factor(T: float) -> float:
    """Chow frequency factor K_T for the Gumbel distribution (infinite sample).

    K_T = -(sqrt(6)/pi) * (gamma + ln(ln(T/(T-1))))
    """
    _check_return_period(T)
    return -(math.sqrt(6) / math.pi) * (EULER_GAMMA + math.log(math.log(T / (T - 1))))


def gumbel_parameters(data) -> tuple[float, float]:
    """Method-of-moments (location mu, scale beta)."""
    x = _clean(data)
    s = x.std(ddof=1)
    beta = s * math.sqrt(6) / math.pi
    mu = x.mean() - EULER_GAMMA * beta
    return float(mu), float(beta)


def gumbel_quantile(data, T: float) -> float:
    """Value with return period T years: x_T = mean + K_T * s."""
    x = _clean(data)
    return float(x.mean() + gumbel_frequency_factor(T) * x.std(ddof=1))


def lp3_quantile(data, T: float) -> float:
    """Log-Pearson III quantile using the sample (bias-corrected) skew of log10(x)."""
    _check_return_period(T)
    y = np.log10(_clean(data))
    g = float(stats.skew(y, bias=False))
    k = float(stats.pearson3.ppf(1.0 - 1.0 / T, g))
    return float(10 ** (y.mean() + k * y.std(ddof=1)))


METHODS = {"gumbel": gumbel_quantile, "lp3": lp3_quantile}


def quantiles(data, return_periods, method: str = "gumbel") -> dict[float, float]:
    try:
        fn = METHODS[method.lower()]
    except KeyError:
        raise ValueError(f"Unknown method {method!r}. Use one of {sorted(METHODS)}.")
    return {float(T): fn(data, T) for T in return_periods}


def gringorten_plotting_positions(data) -> tuple[np.ndarray, np.ndarray]:
    """Return (sorted values descending, return period) using Gringorten (a=0.44)."""
    x = np.sort(_clean(data))[::-1]
    n = x.size
    m = np.arange(1, n + 1)
    exceed = (m - 0.44) / (n + 0.12)
    return x, 1.0 / exceed


def gumbel_ks_test(data) -> tuple[float, float]:
    """Kolmogorov-Smirnov statistic and p-value against the fitted Gumbel.

    The p-value is only indicative because parameters are estimated from the same data.
    """
    mu, beta = gumbel_parameters(data)
    res = stats.kstest(_clean(data), "gumbel_r", args=(mu, beta))
    return float(res.statistic), float(res.pvalue)
