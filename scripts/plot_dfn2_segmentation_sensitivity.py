#!/usr/bin/env python3
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from collections import defaultdict
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
from matplotlib.ticker import FixedLocator, FuncFormatter, LogLocator, MaxNLocator, NullFormatter, NullLocator


REPO_ROOT = Path(__file__).resolve().parents[1]
OUTPUT_DIR = REPO_ROOT / "Output"
OUT_DIR = OUTPUT_DIR / "dfn2_sensitivity_segmentation_dp100Pa"
CASE = "p12_a2p0"

RUNS = [
    ("n=1", OUTPUT_DIR / "song_selected_10cm_total_injection_reference_volume_precipitation_dp100Pa_tinj1e07_ca150mmol_s6150mmol_np1e06_sensitivity_dfn2_dp100Pa_rdt1e03_rdt1e03"),
    ("n=2", OUTPUT_DIR / "song_selected_10cm_total_injection_reference_volume_precipitation_dp100Pa_tinj1e07_ca150mmol_s6150mmol_np1e06_sensitivity_dfn2_seg_n2_dp100Pa_rdt1e03"),
    ("n=3", OUTPUT_DIR / "song_selected_10cm_total_injection_reference_volume_precipitation_dp100Pa_tinj1e07_ca150mmol_s6150mmol_np1e06_sensitivity_dfn2_seg_n3_dp100Pa_rdt1e03"),
    ("n=4", OUTPUT_DIR / "song_selected_10cm_total_injection_reference_volume_precipitation_dp100Pa_tinj1e07_ca150mmol_s6150mmol_np1e06_sensitivity_dfn2_seg_n4_dp100Pa_rdt1e03"),
    ("n=5", OUTPUT_DIR / "song_selected_10cm_total_injection_reference_volume_precipitation_dp100Pa_tinj1e07_ca150mmol_s6150mmol_np1e06_sensitivity_dfn2_seg_n5_dp100Pa_rdt1e03"),
    ("n=6", OUTPUT_DIR / "song_selected_10cm_total_injection_reference_volume_precipitation_dp100Pa_tinj1e07_ca150mmol_s6150mmol_np1e06_sensitivity_dfn2_seg_n6_dp100Pa_rdt1e03"),
    ("n=7", OUTPUT_DIR / "song_selected_10cm_total_injection_reference_volume_precipitation_dp100Pa_tinj1e07_ca150mmol_s6150mmol_np1e06_sensitivity_dfn2_seg_n7_dp100Pa_rdt1e03"),
    ("n=8", OUTPUT_DIR / "song_selected_10cm_total_injection_reference_volume_precipitation_dp100Pa_tinj1e07_ca150mmol_s6150mmol_np1e06_sensitivity_dfn2_seg_n8_dp100Pa_rdt1e03"),
    ("n=9", OUTPUT_DIR / "song_selected_10cm_total_injection_reference_volume_precipitation_dp100Pa_tinj1e07_ca150mmol_s6150mmol_np1e06_sensitivity_dfn2_seg_n9_dp100Pa_rdt1e03"),
]
REFERENCE_INITIAL_ROOT = OUTPUT_DIR / "song_selected_10cm_total_injection_reference_volume_precipitation_dp100Pa_tinj1e07_ca150mmol_s6150mmol_np1e06_sensitivity_dfn2_dp100Pa_rdt1e03_rdt1e03"
REFERENCE_LABEL = "Initial geometry"

INITIAL_GEOMETRY_COLOR = "#000000"
SEGMENTATION_COLORS = ["#1f77b4", "#2ca02c", "#ff7f0e", "#d62728", "#9467bd", "#8c564b", "#17becf", "#7f7f7f", "#bcbd22"]
DELETED_COLOR = "#ffff00"
PDF_LEGEND_KW = {
    "frameon": False,
    "loc": "upper right",
    "fontsize": 10,
    "ncol": 2,
    "columnspacing": 0.8,
    "borderaxespad": 0.25,
    "handlelength": 1.35,
    "handletextpad": 0.35,
    "labelspacing": 0.2,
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


def pdf_y_formatter(value: float, _pos: int) -> str:
    scaled = value / PDF_Y_SCALE
    if np.isclose(scaled, round(scaled)):
        return f"{int(round(scaled))}"
    return f"{scaled:.1f}"


def cdf_y_formatter(value: float, _pos: int) -> str:
    if np.isclose(value, 0.0):
        return "0"
    return f"{value:.1f}"


def load_curve(path: Path) -> np.ndarray:
    data = np.loadtxt(path)
    if data.ndim == 1:
        data = data.reshape(1, -1)
    return data


def load_array(path: Path, **kwargs) -> np.ndarray:
    data = np.loadtxt(path, **kwargs)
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


def total_length(dfn: np.ndarray) -> float:
    return float(np.sum(np.hypot(dfn[:, 2] - dfn[:, 0], dfn[:, 3] - dfn[:, 1])))


def segment_key(row: np.ndarray) -> tuple[float, float, float, float]:
    return tuple(np.round(row[:4], 10))


def reversed_segment_key(row: np.ndarray) -> tuple[float, float, float, float]:
    values = np.round(row[:4], 10)
    return (values[2], values[3], values[0], values[1])


def align_delta_to_initial(init: np.ndarray, delta: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    buckets: dict[tuple[float, float, float, float], list[int]] = defaultdict(list)
    for idx, row in enumerate(delta):
        buckets[segment_key(row)].append(idx)

    delta_b = np.full(init.shape[0], np.nan)
    deleted = np.zeros(init.shape[0], dtype=bool)
    for idx, row in enumerate(init):
        matches = buckets.get(segment_key(row), [])
        if not matches:
            matches = buckets.get(reversed_segment_key(row), [])
        if matches:
            final_row = delta[matches.pop(0)]
            delta_b[idx] = final_row[4] - row[4]
        else:
            deleted[idx] = True
    return delta_b, deleted


def to_segments_cm(data: np.ndarray) -> np.ndarray:
    xy = data[:, :4].copy()
    xy[:, [0, 2]] += 0.05
    xy[:, [1, 3]] += 0.05
    xy *= 100.0
    return xy.reshape(-1, 2, 2)


def style_xy(ax, ylabel: bool = False) -> None:
    ax.set_xlim(0.0, 10.0)
    ax.set_ylim(0.0, 10.0)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xticks([0.0, 5.0, 10.0])
    ax.set_yticks([0.0, 5.0, 10.0])
    ax.set_xlabel("x [cm]")
    if ylabel:
        ax.set_ylabel("y [cm]")
    ax.grid(False)
    for spine in ax.spines.values():
        spine.set_color("#b9b9b9")
        spine.set_linewidth(0.8)


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update(
        {
            "font.family": "serif",
            "mathtext.fontset": "stix",
            "axes.labelsize": 19,
            "xtick.labelsize": 17,
            "ytick.labelsize": 15,
            "legend.fontsize": 10,
        }
    )

    initial_ref = load_curve(REFERENCE_INITIAL_ROOT / "btc_cases" / CASE / "initial" / "raw_output" / "cdf.txt")
    initial_ref_pdf = load_curve(REFERENCE_INITIAL_ROOT / "btc_cases" / CASE / "initial" / "raw_output" / "pdf.txt")
    initial_ref_pdf = initial_ref_pdf[initial_ref_pdf[:, 0] > 0.0]

    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.6))
    axes[0].plot(initial_ref_pdf[:, 0], initial_ref_pdf[:, 1], color=INITIAL_GEOMETRY_COLOR, lw=2.5, ls="--", label=REFERENCE_LABEL)
    axes[1].plot(initial_ref[:, 0], initial_ref[:, 1], color=INITIAL_GEOMETRY_COLOR, lw=2.5, ls="--", label=REFERENCE_LABEL)

    metrics = []
    pdf_ymax = float(np.nanmax(initial_ref_pdf[:, 1])) if initial_ref_pdf.size else 0.0
    for (label, root), color in zip(RUNS, SEGMENTATION_COLORS):
        final = load_curve(root / "btc_cases" / CASE / "final" / "raw_output" / "cdf.txt")
        final_pdf = load_curve(root / "btc_cases" / CASE / "final" / "raw_output" / "pdf.txt")
        final_pdf = final_pdf[final_pdf[:, 0] > 0.0]
        if final_pdf.size:
            pdf_ymax = max(pdf_ymax, float(np.nanmax(final_pdf[:, 1])))
        summary = load_summary(root)
        init_dfn = load_array(root / "pt_cases" / CASE / "raw_output" / "DFN_init.txt", comments="#")
        delta = load_array(root / "pt_cases" / CASE / "raw_output" / "DFN_aperture_delta.txt", comments="#")
        delta_b, deleted = align_delta_to_initial(init_dfn, delta)
        active_delta_um = delta_b[~deleted] * 1.0e6
        axes[0].plot(final_pdf[:, 0], final_pdf[:, 1], color=color, lw=2.2, label=label)
        axes[1].plot(final[:, 0], final[:, 1], color=color, lw=2.2, label=label)
        metrics.append(
            {
                "segmentation": label,
                "result_folder": str(root),
                "segments_initial": init_dfn.shape[0],
                "segments_final": delta.shape[0],
                "initial_total_length_m": total_length(init_dfn),
                "reaction_dt_s": float(summary["reaction_dt_s"]),
                "nb_part": int(summary["nb_part"]),
                "min_delta_aperture_um": float(np.nanmin(active_delta_um)),
                "mean_delta_aperture_um": float(np.nanmean(active_delta_um)),
                "btc_cdf_l1_vs_reference_initial": cdf_l1(initial_ref, final),
                "dt50_s_vs_reference_initial": quantile(final, 0.5) - quantile(initial_ref, 0.5),
                "dt90_s_vs_reference_initial": quantile(final, 0.9) - quantile(initial_ref, 0.9),
            }
        )

    for ax in axes:
        ax.set_xscale("log")
        ax.set_xlim(*ARRIVAL_TIME_XLIM)
        ax.xaxis.set_major_locator(FixedLocator(ARRIVAL_TIME_TICKS))
        ax.xaxis.set_major_formatter(FuncFormatter(decade_formatter))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.set_xlabel("Arrival time (s)")
        ax.grid(True, alpha=0.25)
        ax.tick_params(axis="y", labelsize=15)
    axes[0].legend(**PDF_LEGEND_KW)
    axes[1].legend(**CDF_LEGEND_KW)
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
    fig.savefig(OUT_DIR / "dfn2_segmentation_final_btc_vs_initial_geometry.png", dpi=300)
    fig.savefig(OUT_DIR / "dfn2_segmentation_final_btc_vs_initial_geometry.pdf")
    plt.close(fig)

    fig, axes = plt.subplots(1, 3, figsize=(12.0, 3.8))
    x = np.arange(len(metrics))
    labels = [row["segmentation"] for row in metrics]
    axes[0].bar(x, [row["btc_cdf_l1_vs_reference_initial"] for row in metrics], color=SEGMENTATION_COLORS)
    axes[1].bar(x, [row["dt50_s_vs_reference_initial"] / 86400.0 for row in metrics], color=SEGMENTATION_COLORS)
    axes[2].bar(x, [row["dt90_s_vs_reference_initial"] / 86400.0 for row in metrics], color=SEGMENTATION_COLORS)
    axes[0].set_ylabel(r"$\langle |CDF_f-CDF_i| \rangle$")
    axes[1].set_ylabel(r"$\Delta t_{50}$ [days]")
    axes[2].set_ylabel(r"$\Delta t_{90}$ [days]")
    for ax in axes:
        ax.set_xticks(x)
        ax.set_xticklabels(labels)
        ax.grid(True, axis="y", alpha=0.25)
    fig.tight_layout()
    fig.savefig(OUT_DIR / "dfn2_segmentation_btc_sensitivity_metrics.png", dpi=300)
    fig.savefig(OUT_DIR / "dfn2_segmentation_btc_sensitivity_metrics.pdf")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7.2, 4.5))
    for (label, root), color in zip(RUNS, SEGMENTATION_COLORS):
        init = load_array(root / "pt_cases" / CASE / "raw_output" / "DFN_init.txt", comments="#")
        delta = load_array(root / "pt_cases" / CASE / "raw_output" / "DFN_aperture_delta.txt", comments="#")
        delta_b, deleted = align_delta_to_initial(init, delta)
        reduction = np.maximum(-delta_b[~deleted] * 1.0e6, 0.0)
        ax.hist(reduction, bins=45, density=True, histtype="step", lw=2.2, color=color, label=label)
    ax.set_xlabel(r"Aperture reduction, $-\Delta b$ [$\mu$m]")
    ax.set_ylabel("Probability density")
    ax.grid(True, alpha=0.25)
    ax.legend(frameon=False, loc="upper right", fontsize=9)
    fig.tight_layout()
    fig.savefig(OUT_DIR / "dfn2_segmentation_aperture_reduction_distribution.png", dpi=300)
    fig.savefig(OUT_DIR / "dfn2_segmentation_aperture_reduction_distribution.pdf")
    plt.close(fig)

    fig, axes = plt.subplots(1, 3, figsize=(12.0, 3.8))
    axes[0].bar(x, [row["segments_initial"] for row in metrics], color=SEGMENTATION_COLORS)
    axes[1].bar(x, [-row["min_delta_aperture_um"] for row in metrics], color=SEGMENTATION_COLORS)
    axes[2].bar(x, [-row["mean_delta_aperture_um"] for row in metrics], color=SEGMENTATION_COLORS)
    axes[0].set_ylabel("Initial segment count")
    axes[1].set_ylabel(r"Max aperture reduction [$\mu$m]")
    axes[2].set_ylabel(r"Mean aperture reduction [$\mu$m]")
    for ax in axes:
        ax.set_xticks(x)
        ax.set_xticklabels(labels)
        ax.grid(True, axis="y", alpha=0.25)
    fig.tight_layout()
    fig.savefig(OUT_DIR / "dfn2_segmentation_geometry_reaction_metrics.png", dpi=300)
    fig.savefig(OUT_DIR / "dfn2_segmentation_geometry_reaction_metrics.pdf")
    plt.close(fig)

    with (OUT_DIR / "dfn2_segmentation_metrics.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(metrics[0].keys()))
        writer.writeheader()
        writer.writerows(metrics)

    map_data = []
    all_delta_um = []
    for label, root in RUNS:
        init = load_array(root / "pt_cases" / CASE / "raw_output" / "DFN_init.txt", comments="#")
        delta = load_array(root / "pt_cases" / CASE / "raw_output" / "DFN_aperture_delta.txt", comments="#")
        delta_b, deleted = align_delta_to_initial(init, delta)
        normal = ~deleted
        all_delta_um.append(delta_b[normal] * 1.0e6)
        map_data.append((label, init, delta_b, deleted))
    norm = Normalize(vmin=-5.0, vmax=0.0)
    cmap = plt.get_cmap("coolwarm").copy()

    fig, axes = plt.subplots(1, len(map_data), figsize=(max(12.2, 1.72 * len(map_data)), 3.05))
    fig.subplots_adjust(left=0.055, right=0.9, bottom=0.19, top=0.82, wspace=0.16)
    for idx, (ax, (label, init, delta_b, deleted)) in enumerate(zip(axes, map_data)):
        normal = ~deleted
        lc = LineCollection(to_segments_cm(init[normal]), cmap=cmap, norm=norm, linewidths=1.0, capstyle="round")
        lc.set_array(delta_b[normal] * 1.0e6)
        ax.add_collection(lc)
        if np.any(deleted):
            ax.add_collection(LineCollection(to_segments_cm(init[deleted]), colors=DELETED_COLOR, linewidths=1.8, capstyle="round", zorder=5))
        style_xy(ax, ylabel=(idx == 0))
        ax.set_title(label, fontsize=13, pad=7)
    cbar = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), ax=axes, fraction=0.035, pad=0.02)
    cbar.set_label(r"Aperture difference, $\Delta b$ [$\mu$m]", fontsize=11)
    fig.savefig(OUT_DIR / "dfn2_segmentation_aperture_difference_map_triptych.png", dpi=300, bbox_inches="tight")
    fig.savefig(OUT_DIR / "dfn2_segmentation_aperture_difference_map_triptych.pdf", bbox_inches="tight")
    plt.close(fig)

    for label, init, delta_b, deleted in map_data:
        normal = ~deleted
        fig, ax = plt.subplots(figsize=(3.6, 3.25))
        lc = LineCollection(to_segments_cm(init[normal]), cmap=cmap, norm=norm, linewidths=1.05, capstyle="round")
        lc.set_array(delta_b[normal] * 1.0e6)
        ax.add_collection(lc)
        if np.any(deleted):
            ax.add_collection(LineCollection(to_segments_cm(init[deleted]), colors=DELETED_COLOR, linewidths=1.8, capstyle="round", zorder=5))
        style_xy(ax, ylabel=True)
        ax.set_title(label, fontsize=13, pad=7)
        cbar = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), ax=ax, fraction=0.046, pad=0.035)
        cbar.set_label(r"$\Delta b$ [$\mu$m]", fontsize=11)
        fig.tight_layout()
        safe_label = label.replace("=", "")
        fig.savefig(OUT_DIR / f"dfn2_segmentation_aperture_difference_map_{safe_label}.png", dpi=300)
        fig.savefig(OUT_DIR / f"dfn2_segmentation_aperture_difference_map_{safe_label}.pdf")
        plt.close(fig)
    print(OUT_DIR)


if __name__ == "__main__":
    main()
