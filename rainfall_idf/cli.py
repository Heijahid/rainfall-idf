from __future__ import annotations

import argparse
import csv
import os

from . import frequency, idf, io, plotting


def main(argv=None) -> int:
    p = argparse.ArgumentParser(
        prog="rainfall-idf",
        description="IDF curves from annual-maximum daily rainfall (Gumbel / Log-Pearson III + IMD reduction).",
    )
    p.add_argument("csv", help="CSV with annual maximum 24 h (or daily) rainfall in mm")
    p.add_argument("--column", help="column name (default: last column)")
    p.add_argument("--method", choices=sorted(frequency.METHODS), default="gumbel")
    p.add_argument("--factor", type=float, default=1.0,
                   help="daily -> 24 h correction factor (commonly 1.13; default 1.0)")
    p.add_argument("--out", default="idf_output", help="output folder")
    args = p.parse_args(argv)

    data = io.read_series(args.csv, args.column)
    table = idf.idf_table(data, method=args.method, daily_to_24h_factor=args.factor)
    fit = idf.fit_idf_equation(table)

    os.makedirs(args.out, exist_ok=True)
    with open(os.path.join(args.out, "idf_intensity_mm_per_h.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["T_years"] + [f"{d}min" for d in table["durations_min"]])
        for T, row in zip(table["return_periods"], table["intensity_mm_per_h"]):
            w.writerow([T] + [f"{v:.2f}" for v in row])
    with open(os.path.join(args.out, "idf_depth_mm.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["T_years"] + [f"{d}min" for d in table["durations_min"]])
        for T, row in zip(table["return_periods"], table["depth_mm"]):
            w.writerow([T] + [f"{v:.2f}" for v in row])
    plotting.plot_idf(table, os.path.join(args.out, "idf_curves.png"),
                      title=f"IDF curves ({args.method}, n={len(data)} years)")

    ks, pval = frequency.gumbel_ks_test(data)
    print(f"Years of data: {len(data)}   method: {args.method}   daily->24h factor: {args.factor}")
    print(f"Gumbel KS test: D = {ks:.3f}, p = {pval:.2f} (indicative only)")
    print("24 h design depth (mm): " + ", ".join(f"T={T:g}: {table['depth_mm'][k][-1]:.1f}"
          for k, T in enumerate(table["return_periods"])))
    print("Fitted equation:", fit["equation"])
    print(f"Fit quality: R2(log) = {fit['r2_log']:.4f}, mean abs error = {fit['mape_percent']:.1f}%")
    print("Files written to", os.path.abspath(args.out))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
