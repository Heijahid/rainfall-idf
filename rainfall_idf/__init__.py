from .frequency import (  # noqa: F401
    gumbel_frequency_factor, gumbel_parameters, gumbel_quantile, lp3_quantile,
    quantiles, gringorten_plotting_positions, gumbel_ks_test,
)
from .idf import (  # noqa: F401
    imd_depth, idf_table, fit_idf_equation, intensity_from_equation,
    DEFAULT_RETURN_PERIODS, DEFAULT_DURATIONS_MIN,
)
from .io import read_series  # noqa: F401

__version__ = "0.1.0"
