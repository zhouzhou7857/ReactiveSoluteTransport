#!/usr/bin/env python3
from __future__ import annotations

import csv
import os
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FixedLocator, FuncFormatter, MaxNLocator, NullFormatter, NullLocator


REPO_ROOT = Path(__file__).resolve().parents[1]
OUTPUT_DIR = REPO_ROOT / "Output"
CASE = "p16_a2p5"
REACTION_DT_TAG = os.environ.get("RST_REACTION_DT_TAG", "rdt1e03")
OUT_DIR = OUTPUT_DIR / os.environ.get(
    "RST_DFN3_SEG_BTC_OUT_DIR",
    "dfn3_sensitivity_segmentation_dp100Pa_btc"
    if REACTION_DT_TAG == "rdt1e03"
    else f"dfn3_sensitivity_segmentation_dp100Pa_{REACTION_DT_TAG}_btc",
)

RUNS = [
    (
        f"n={n}",
        OUTPUT_DIR
        / f"song_selected_10cm_total_injection_reference_volume_precipitation_dp100Pa_tinj1e07_ca150mmol_s6150mmol_np1e06_sensitivity_dfn3_seg_n{n}_dp100Pa_{REACTION_DT_TAG}",
    )
    for n in (1, 3, 4, 5)
]

INITIAL_GEOMETRY_COLOR = "#000000"
COLORS = ["#1f77b4", "#2ca02c", "#ff7f0e", "#d62728"]
PDF_Y_SCALE = 1.0e-5
ARRIVAL_TIME_XLIM = (1.0e3, 1.0e6)
ARRIVAL_TIME_TICKS = [1.0e3, 1.0e4, 1.0e5, 1.0e6]
LEGEND_KW = {
    "frameon": False,
    "fontsize": 11,
    "borderaxespad": 0.25,
    "handlelength": 1.5,
    "handletextpad": 0.45,
    "labelspacing": 0.25,
}


def decade_formatter(value: float, _pos: int) -> str:
    if value <= 0.0:
        return ""
    exponent = int(np.round(np.log10(value)))
    if not np.isclose(value, 10.0**exponent):
        return ""
    return rf"$10^{{{exponent}}}$"


def cdf_y_formatter(value: float, _pos: int) -> str:
    if np.isclose(value, 0.0):
        return "0"
    return f"{value:.1f}"


def pdf_y_formatter(value: float, _pos: int) -> str:
    scaled = value / PDF_Y_SCALE
    if np.isclose(scaled, round(scaled)):
        return f"{int(round(scaled))}"
    return f"{scaled:.1f}"


def load_curve(path: Path) -> np.ndarray:
    data = np.loadtxt(path)
    if data.ndim == 1:
        data = data.reshape(1, -1)
    return data


def load_summary(root: Path) -> dict[str, str]:
    with (root / "summary.csv").open(newline="", encoding="utf-8") as f:
        rows = [row for row in csv.DictReader(f) if row["case"] == CASE]
    if not rows:
        raise RuntimeError(f"No {CASE} row in {root / 'summary.csv'}")
    return rows[0]


def quantile(cdf: np.ndarray, q: float) -> float:
    return float(np.interp(q, cdf[:, 1], cdf[:, 0]))


def cdf_l1(initial: np.ndarray, final: np.ndarray) -> float:
    tmin = max(float(initial[:, 0].min()), float(final[:, 0].min()))
    tmax = min(float(initial[:, 0].max()), float(final[:, 0].max()))
    grid = np.linspace(tmin, tmax, 1200)
    c0 = np.interp(grid, initial[:, 0], initial[:, 1])
    c1 = np.interp(grid, final[:, 0], final[:, 1])
    return float(np.trapezoid(np.abs(c1 - c0), grid) / (tmax - tmin))


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update(
        {
            "font.family": "serif",
            "mathtext.fontset": "stix",
            "axes.labelsize": 19,
            "xtick.labelsize": 17,
            "ytick.labelsize": 15,
            "legend.fontsize": 11,
        }
    )

    ref_initial = load_curve(RUNS[0][1] / "btc_cases" / CASE / "initial" / "raw_output" / "cdf.txt")
    ref_pdf = load_curve(RUNS[0][1] / "btc_cases" / CASE / "initial" / "raw_output" / "pdf.txt")
    ref_pdf = ref_pdf[ref_pdf[:, 0] > 0.0]

    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.6))
    axes[0].plot(ref_pdf[:, 0], ref_pdf[:, 1], color=INITIAL_GEOMETRY_COLOR, lw=2.5, ls="--", label="Initial geometry")
    axes[1].plot(ref_initial[:, 0], ref_initial[:, 1], color=INITIAL_GEOMETRY_COLOR, lw=2.5, ls="--", label="Initial geometry")

    metrics = []
    pdf_ymax = float(np.nanmax(ref_pdf[:, 1])) if ref_pdf.size else 0.0
    for (label, root), color in zip(RUNS, COLORS):
        final = load_curve(root / "btc_cases" / CASE / "final" / "raw_output" / "cdf.txt")
        final_pdf = load_curve(root / "btc_cases" / CASE / "final" / "raw_output" / "pdf.txt")
        final_pdf = final_pdf[final_pdf[:, 0] > 0.0]
        if final_pdf.size:
            pdf_ymax = max(pdf_ymax, float(np.nanmax(final_pdf[:, 1])))
        summary = load_summary(root)
        axes[0].plot(final_pdf[:, 0], final_pdf[:, 1], color=color, lw=2.2, label=label)
        axes[1].plot(final[:, 0], final[:, 1], color=color, lw=2.2, label=label)
        metrics.append(
            {
                "segmentation": label,
                "result_folder": str(root),
                "reaction_dt_s": float(summary["reaction_dt_s"]),
                "nb_part": int(summary["nb_part"]),
                "min_delta_aperture_um": float(summary["min_delta_aperture_um"]),
                "mean_delta_aperture_um": float(summary["mean_delta_aperture_um"]),
                "btc_cdf_l1_vs_reference_initial": cdf_l1(ref_initial, final),
                "dt50_s_vs_reference_initial": quantile(final, 0.5) - quantile(ref_initial, 0.5),
                "dt90_s_vs_reference_initial": quantile(final, 0.9) - quantile(ref_initial, 0.9),
            }
        )

    for ax in axes:
        ax.set_xscale("log")
        ax.set_xlim(*ARRIVAL_TIME_XLIM)
        ax.xaxis.set_major_locator(FixedLocator(ARRIVAL_TIME_TICKS))
        ax.xaxis.set_major_formatter(FuncFormatter(decade_formatter))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.grid(True, alpha=0.25)
        ax.set_xlabel("Arrival time (s)")
        ax.tick_params(axis="y", labelsize=15)
    axes[0].legend(loc="upper right", **LEGEND_KW)
    axes[1].legend(loc="upper left", **LEGEND_KW)
    pdf_ylim_top = np.ceil(pdf_ymax * 1.08 / PDF_Y_SCALE) * PDF_Y_SCALE
    axes[0].set_ylim(0.0, pdf_ylim_top)
    axes[0].set_ylabel("PDF", fontsize=17)
    axes[0].yaxis.set_major_locator(MaxNLocator(nbins=5))
    axes[0].yaxis.set_major_formatter(FuncFormatter(pdf_y_formatter))
    axes[0].text(0.02, 1.015, r"$\times 10^{-5}$", transform=axes[0].transAxes, ha="left", va="bottom", fontsize=15)
    axes[1].set_ylim(-0.02, 1.02)
    axes[1].set_ylabel("CDF", fontsize=17)
    axes[1].yaxis.set_major_formatter(FuncFormatter(cdf_y_formatter))
    fig.tight_layout()
    fig.savefig(OUT_DIR / "dfn3_segmentation_final_btc_vs_initial_geometry.png", dpi=300)
    fig.savefig(OUT_DIR / "dfn3_segmentation_final_btc_vs_initial_geometry.pdf")
    plt.close(fig)

    with (OUT_DIR / "dfn3_segmentation_btc_metrics.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(metrics[0].keys()))
        writer.writeheader()
        writer.writerows(metrics)
    print(OUT_DIR)


if __name__ == "__main__":
    main()
