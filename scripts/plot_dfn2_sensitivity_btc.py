#!/usr/bin/env python3
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, MaxNLocator, NullFormatter, NullLocator
import numpy as np


REPO_ROOT = Path(__file__).resolve().parents[1]
OUTPUT_DIR = REPO_ROOT / "Output"
CASE = "p12_a2p0"

RDT_RUNS = [
    ("100 s/100000 steps", OUTPUT_DIR / "song_selected_10cm_total_injection_reference_volume_precipitation_dp100Pa_tinj1e07_ca150mmol_s6150mmol_np1e06_sensitivity_dfn2_dp100Pa_rdt1e02_rdt1e02"),
    ("500 s/20000 steps", OUTPUT_DIR / "song_selected_10cm_total_injection_reference_volume_precipitation_dp100Pa_tinj1e07_ca150mmol_s6150mmol_np1e06_sensitivity_dfn2_dp100Pa_rdt5e02_rdt5e02"),
    ("1000 s/10000 steps", OUTPUT_DIR / "song_selected_10cm_total_injection_reference_volume_precipitation_dp100Pa_tinj1e07_ca150mmol_s6150mmol_np1e06_sensitivity_dfn2_dp100Pa_rdt1e03_rdt1e03"),
    ("5000 s/2000 steps", OUTPUT_DIR / "song_selected_10cm_total_injection_reference_volume_precipitation_dp100Pa_tinj1e07_ca150mmol_s6150mmol_np1e06_sensitivity_dfn2_dp100Pa_rdt5e03_rdt5e03"),
]

NP_RUNS = [
    ("1e4", OUTPUT_DIR / "song_selected_10cm_total_injection_reference_volume_precipitation_dp100Pa_tinj1e07_ca150mmol_s6150mmol_np1e04_sensitivity_dfn2_dp100Pa_np1e04_rdt1e03_rdt1e03"),
    ("1e5", OUTPUT_DIR / "song_selected_10cm_total_injection_reference_volume_precipitation_dp100Pa_tinj1e07_ca150mmol_s6150mmol_np1e05_sensitivity_dfn2_dp100Pa_np1e05_rdt1e03_rdt1e03"),
    ("1e6", OUTPUT_DIR / "song_selected_10cm_total_injection_reference_volume_precipitation_dp100Pa_tinj1e07_ca150mmol_s6150mmol_np1e06_sensitivity_dfn2_dp100Pa_rdt1e03_rdt1e03"),
    ("1e7", OUTPUT_DIR / "song_selected_10cm_total_injection_reference_volume_precipitation_dp100Pa_tinj1e07_ca150mmol_s6150mmol_np1e07_sensitivity_dfn2_dp100Pa_np1e07_rdt1e03_rdt1e03"),
]
REFERENCE_INITIAL_ROOT = OUTPUT_DIR / "song_selected_10cm_total_injection_reference_volume_precipitation_dp100Pa_tinj1e07_ca150mmol_s6150mmol_np1e06_sensitivity_dfn2_dp100Pa_rdt1e03_rdt1e03"
REFERENCE_LABEL = "Initial geometry"

INITIAL_GEOMETRY_COLOR = "#000000"
SENSITIVITY_COLORS = ["#1f77b4", "#2ca02c", "#ff7f0e", "#d62728"]
PDF_LEGEND_KW = {
    "frameon": False,
    "loc": "upper right",
    "fontsize": 11,
    "borderaxespad": 0.25,
    "handlelength": 1.6,
    "handletextpad": 0.45,
    "labelspacing": 0.25,
}
CDF_LEGEND_KW = {**PDF_LEGEND_KW, "loc": "upper left"}
PDF_Y_SCALE = 1.0e-5
ARRIVAL_TIME_XLIM = (1.0e3, 1.0e6)
ARRIVAL_TIME_TICKS = [1.0e3, 1.0e4, 1.0e5, 1.0e6]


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


def load_curve_optional(path: Path) -> np.ndarray | None:
    if not path.exists():
        return None
    return load_curve(path)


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


def make_group(name: str, x_label: str, runs: list[tuple[str, Path]]) -> None:
    out_dir = OUTPUT_DIR / f"dfn2_sensitivity_{name}"
    out_dir.mkdir(parents=True, exist_ok=True)
    colors = SENSITIVITY_COLORS[: len(runs)]

    ref_initial = load_curve(REFERENCE_INITIAL_ROOT / "btc_cases" / CASE / "initial" / "raw_output" / "cdf.txt")
    ref_pdf = load_curve(REFERENCE_INITIAL_ROOT / "btc_cases" / CASE / "initial" / "raw_output" / "pdf.txt")
    ref_pdf = ref_pdf[ref_pdf[:, 0] > 0.0]
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.6), sharex=False)
    axes[0].plot(ref_pdf[:, 0], ref_pdf[:, 1], color=INITIAL_GEOMETRY_COLOR, lw=2.5, ls="--", label=REFERENCE_LABEL)
    axes[1].plot(ref_initial[:, 0], ref_initial[:, 1], color=INITIAL_GEOMETRY_COLOR, lw=2.5, ls="--", label=REFERENCE_LABEL)

    metrics = []
    pdf_ymax = float(np.nanmax(ref_pdf[:, 1])) if ref_pdf.size else 0.0
    for (label, root), color in zip(runs, colors):
        final = load_curve_optional(root / "btc_cases" / CASE / "final" / "raw_output" / "cdf.txt")
        final_pdf = load_curve_optional(root / "btc_cases" / CASE / "final" / "raw_output" / "pdf.txt")
        summary = load_summary(root)
        if final is not None:
            axes[1].plot(final[:, 0], final[:, 1], color=color, lw=2.2, label=label)
        else:
            axes[1].plot([], [], color=color, lw=2.2, label=f"{label} (disconnected)")
        if final_pdf is not None:
            final_pdf_positive = final_pdf[final_pdf[:, 0] > 0.0]
            if final_pdf_positive.size:
                pdf_ymax = max(pdf_ymax, float(np.nanmax(final_pdf_positive[:, 1])))
            axes[0].plot(final_pdf_positive[:, 0], final_pdf_positive[:, 1], color=color, lw=2.2, label=label)
        else:
            axes[0].plot([], [], color=color, lw=2.2, label=f"{label} (disconnected)")
        if final is not None:
            btc_l1 = cdf_l1(ref_initial, final)
            dt50 = quantile(final, 0.5) - quantile(ref_initial, 0.5)
            dt90 = quantile(final, 0.9) - quantile(ref_initial, 0.9)
        else:
            btc_l1 = float("nan")
            dt50 = float("nan")
            dt90 = float("nan")
        metrics.append(
            {
                x_label: label,
                "result_folder": str(root),
                "reaction_dt_s": summary["reaction_dt_s"],
                "nb_part": summary["nb_part"],
                "min_delta_aperture_um": summary["min_delta_aperture_um"],
                "mean_delta_aperture_um": summary["mean_delta_aperture_um"],
                "btc_cdf_l1_vs_reference_initial": btc_l1,
                "dt50_s_vs_reference_initial": dt50,
                "dt90_s_vs_reference_initial": dt90,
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
    axes[0].legend(**PDF_LEGEND_KW)
    axes[1].legend(**CDF_LEGEND_KW)
    if name == "reaction_dt":
        handles, legend_labels = axes[0].get_legend_handles_labels()
        legend_fig = plt.figure(figsize=(5.2, 1.6))
        legend_fig.legend(
            handles,
            legend_labels,
            frameon=False,
            loc="center",
            ncol=1,
            fontsize=12,
        )
        legend_fig.savefig(out_dir / "dfn2_reaction_dt_btc_legend.png", dpi=300, bbox_inches="tight", transparent=True)
        legend_fig.savefig(out_dir / "dfn2_reaction_dt_btc_legend.pdf", bbox_inches="tight", transparent=True)
        plt.close(legend_fig)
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
    fig.savefig(out_dir / f"dfn2_{name}_final_btc_vs_initial_reference.png", dpi=300)
    fig.savefig(out_dir / f"dfn2_{name}_final_btc_vs_initial_reference.pdf")
    plt.close(fig)

    fig, axes = plt.subplots(1, 3, figsize=(12.0, 3.8))
    x = np.arange(len(metrics))
    labels = [row[x_label] for row in metrics]
    axes[0].bar(x, [float(row["btc_cdf_l1_vs_reference_initial"]) for row in metrics], color=colors)
    axes[1].bar(x, [float(row["dt50_s_vs_reference_initial"]) / 86400.0 for row in metrics], color=colors)
    axes[2].bar(x, [float(row["dt90_s_vs_reference_initial"]) / 86400.0 for row in metrics], color=colors)
    axes[0].set_ylabel(r"$\langle |CDF_f-CDF_i| \rangle$")
    axes[1].set_ylabel(r"$\Delta t_{50}$ [days]")
    axes[2].set_ylabel(r"$\Delta t_{90}$ [days]")
    for ax in axes:
        ax.set_xticks(x)
        ax.set_xticklabels(labels)
        ax.grid(True, axis="y", alpha=0.25)
    fig.tight_layout()
    fig.savefig(out_dir / f"dfn2_{name}_btc_sensitivity_metrics.png", dpi=300)
    fig.savefig(out_dir / f"dfn2_{name}_btc_sensitivity_metrics.pdf")
    plt.close(fig)

    with (out_dir / f"dfn2_{name}_metrics.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(metrics[0].keys()))
        writer.writeheader()
        writer.writerows(metrics)
    print(out_dir)


def main() -> None:
    plt.rcParams.update(
        {
            "font.family": "serif",
            "mathtext.fontset": "stix",
            "axes.labelsize": 19,
            "xtick.labelsize": 17,
            "ytick.labelsize": 15,
            "legend.fontsize": 13,
        }
    )
    make_group("reaction_dt", "reaction_dt_setting", RDT_RUNS)
    make_group("particle_number", "particle_number_setting", NP_RUNS)


if __name__ == "__main__":
    main()
