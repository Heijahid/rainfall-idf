from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402


def plot_idf(table: dict, filename: str, title: str = "IDF curves") -> None:
    fig, ax = plt.subplots(figsize=(8, 5.5))
    for k, T in enumerate(table["return_periods"]):
        ax.plot(table["durations_min"], table["intensity_mm_per_h"][k], marker="o", ms=3, label=f"T = {T:g} yr")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Duration (minutes)")
    ax.set_ylabel("Rainfall intensity (mm/h)")
    ax.set_title(title)
    ax.grid(True, which="both", alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(filename, dpi=150)
    plt.close(fig)
