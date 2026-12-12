# rainfall-idf

**Design rainfall and IDF curves from annual-maximum daily rainfall.** Python package, command-line tool and a browser calculator.

Many places, including Bangladesh, have no ready-to-use national IDF database, and sub-daily (pluviograph) records are limited. Engineers often rebuild the same Gumbel + empirical-reduction workflow by hand in Excel. This repo makes that workflow reusable, tested and transparent.

**Browser calculator:** `https://YOUR-USERNAME.github.io/rainfall-idf/` (see "Publish" below). Paste annual maxima, get tables and a chart. Nothing is uploaded.

## What it does
- Frequency analysis: **Gumbel (EV1)** and **Log-Pearson III**
- Short durations from 24 h depth using the **IMD empirical reduction formula** `P_t = P_24 (t/24)^(1/3)`
- Depth and intensity tables for 2, 5, 10, 25, 50, 100 year return periods
- Fits the IDF equation `i = a·T^b / (t + c)^d` and reports R² and mean error
- Gumbel KS goodness-of-fit (indicative), Gringorten plotting positions
- Tested against textbook frequency factors (K₁₀₀ = 3.137) and `scipy`

## Install and use
```bash
pip install -r requirements.txt
python -m rainfall_idf data/synthetic_annual_max_24h.csv --column max_24h_mm --factor 1.13 --out results
```
Output: `idf_intensity_mm_per_h.csv`, `idf_depth_mm.csv`, `idf_curves.png`, and the fitted equation printed in the terminal.

As a library:
```python
from rainfall_idf import read_series, idf_table, fit_idf_equation
data = read_series("my_station.csv", "max_24h_mm")
table = idf_table(data, method="lp3", daily_to_24h_factor=1.13)
print(fit_idf_equation(table)["equation"])
```
Run tests: `pytest`

## Your data
Use a CSV with one row per year, for example:
```
year,max_24h_mm
2001,134.5
2002,98.0
```
`data/synthetic_annual_max_24h.csv` is **synthetic demo data, not real observations**. For real stations, get records from the national meteorological agency and check their quality.

## Important limits (please read)
- The IMD formula is an **approximation** for sites without sub-daily records. If you have pluviograph data, fit annual maxima for each duration directly.
- With IMD-derived tables the fitted `c` goes to about 0 and `d` to about 2/3 by construction. That is expected.
- `--factor 1.13` (daily to true 24 h) is a commonly used correction, not a universal constant. Choose it consciously.
- Stationarity is assumed. Climate trends are not modelled.
- This is a learning and checking tool. Final design values must follow your project's standard and be reviewed by a qualified engineer.

## Publish the browser calculator (GitHub Pages)
Repository → **Settings** → **Pages** → Branch **main**, folder **/docs** → Save.

## Roadmap
- [ ] Per-duration frequency analysis for pluviograph data
- [ ] Regional frequency analysis / station comparison
- [ ] Climate-change uplift factors
- [ ] Bangla interface for the browser calculator

## Contributing
Bug reports, test cases with published reference results, and pull requests are welcome.

## License
MIT
