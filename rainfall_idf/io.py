"""Read annual maxima from a CSV file."""
from __future__ import annotations

import csv


def read_series(path: str, column: str | None = None) -> list[float]:
    """Read one numeric column. Lines starting with '#' and blank lines are skipped.

    If `column` is None, the last column of the header is used.
    """
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rows = [r for r in csv.reader(fh) if r and not r[0].lstrip().startswith("#")]
    if len(rows) < 2:
        raise ValueError("CSV needs a header row and at least one data row.")
    header = [h.strip() for h in rows[0]]
    if column is None:
        idx = len(header) - 1
    elif column in header:
        idx = header.index(column)
    else:
        raise ValueError(f"Column {column!r} not found. Columns: {header}")
    values = []
    for n, r in enumerate(rows[1:], start=2):
        try:
            values.append(float(r[idx]))
        except (ValueError, IndexError):
            raise ValueError(f"Row {n}: cannot read a number from column {header[idx]!r}: {r}")
    return values
