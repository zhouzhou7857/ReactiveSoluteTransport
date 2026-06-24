#!/usr/bin/env python3
from __future__ import annotations

import csv
import os
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.cm import ScalarMappable
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize
from matplotlib.ticker import FuncFormatter


REPO_ROOT = Path(__file__).resolve().parents[1]
OUTPUT_DIR = REPO_ROOT / "Output"

def parse_pressure_runs() -> list[tuple[str, float, Path]]:
    spec = os.environ.get("RST_PRESSURE_RUNS")
    if spec:
        runs = []
        for item in spec.split(";"):
            if not item.strip():
                continue
            label, pressure, root = item.split("|", 2)
            runs.append((label.strip(), float(pressure), Path(root.strip())))
        return runs
    return [
        (
            "50 Pa",
            50.0,
            Path(
                os.environ.get(
                    "RST_RUN_ROOT_50PA",
                    OUTPUT_DIR / "Manuscript_single_particle_seg_n4_rdt100_dp50Pa_20260603_compare",
                )
            ),
        ),
        (
            "100 Pa",
            100.0,
            Path(
                os.environ.get(
                    "RST_RUN_ROOT_100PA",
                    OUTPUT_DIR / "Manuscript_single_particle_seg_n4_rdt100_20260602_100916",
                )
            ),
        ),
        (
            "200 Pa",
            200.0,
            Path(
                os.environ.get(
                    "RST_RUN_ROOT_200PA",
                    OUTPUT_DIR / "Manuscript_single_particle_seg_n4_rdt100_dp200Pa_20260603_compare",
                )
            ),
        ),
    ]


PRESSURE_RUNS = parse_pressure_runs()

OUT_DIR = Path(
    os.environ.get(
        "RST_PRESSURE_COMPARE_OUT",
        OUTPUT_DIR / "Manuscript_pressure_comparison_dp50_100_200_20260603" / "figures",
    )
)

CASES = [
    ("p9_a1p5", "DFN 1"),
    ("p12_a2p0", "DFN 2"),
    ("p16_a2p5", "DFN 3"),
]
BASELINE_LABEL = os.environ.get("RST_PRESSURE_BASELINE_LABEL", PRESSURE_RUNS[len(PRESSURE_RUNS) // 2][0])
SHOW_INITIAL_BTC = os.environ.get("RST_PRESSURE_SHOW_INITIAL_BTC", "0").strip().lower() in {"1", "true", "yes"}
BTC_REBIN_SUFFIX = os.environ.get("RST_BTC_REBIN_SUFFIX", "rebin250")
BTC_KIND = os.environ.get("RST_PRESSURE_BTC_KIND", "pdf").strip().lower()
BTC_XTICK_LABELSIZE = float(os.environ.get("RST_BTC_XTICK_LABELSIZE", "12"))
PDF_BTC_YMAX_SCALED_BY_CASE = {
    "p9_a1p5": 120.0,
    "p12_a2p0": 60.0,
    "p16_a2p5": 180.0,
}

DEFAULT_PRESSURE_COLORS = ["#4C78A8", "#F28E2B", "#C44E52", "#59A14F", "#8A60B0"]
PRESSURE_COLORS = {label: DEFAULT_PRESSURE_COLORS[idx % len(DEFAULT_PRESSURE_COLORS)] for idx, (label, _, _) in enumerate(PRESSURE_RUNS)}


def load_array(path: Path) -> np.ndarray:
    if not path.exists():
        raise FileNotFoundError(path)
    data = np.loadtxt(path, comments="#")
    if data.ndim == 1:
        data = data.reshape(1, -1)
    return data


def btc_curve_path(raw_dir: Path, name: str) -> Path:
    path = raw_dir / name
    if BTC_REBIN_SUFFIX:
        stem = path.stem
        alt = raw_dir / f"{stem}_{BTC_REBIN_SUFFIX}{path.suffix}"
        if alt.exists():
            return alt
    return path


def to_segments_cm(data: np.ndarray) -> np.ndarray:
    xy = data[:, :4].copy()
    xy[:, [0, 2]] += 0.05
    xy[:, [1, 3]] += 0.05
    xy *= 100.0
    return xy.reshape(-1, 2, 2)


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


def style_xy(ax: plt.Axes) -> None:
    ax.set_xlim(0.0, 10.0)
    ax.set_ylim(0.0, 10.0)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xticks([0.0, 5.0, 10.0])
    ax.set_yticks([0.0, 5.0, 10.0])
    ax.tick_params(axis="both", labelsize=11, length=3, width=0.8, pad=5)
    ax.set_xlabel("x (cm)", fontsize=11, labelpad=2)
    for spine in ax.spines.values():
        spine.set_color("#b9b9b9")
        spine.set_linewidth(0.8)


def load_pressure_data() -> dict[str, dict[str, dict[str, np.ndarray]]]:
    data: dict[str, dict[str, dict[str, np.ndarray]]] = {}
    for label, _, root in PRESSURE_RUNS:
        root = root.resolve()
        data[label] = {}
        for case, _ in CASES:
            data[label][case] = {
                "init": load_array(root / "pt_cases" / case / "raw_output" / "DFN_init.txt"),
                "delta": load_array(root / "pt_cases" / case / "raw_output" / "DFN_aperture_delta.txt"),
                "pdf_final": load_array(btc_curve_path(root / "btc_cases" / case / "final" / "raw_output", "pdf.txt")),
                "cdf_final": load_array(btc_curve_path(root / "btc_cases" / case / "final" / "raw_output", "cdf.txt")),
            }
            if SHOW_INITIAL_BTC:
                data[label][case]["pdf_initial"] = load_array(
                    btc_curve_path(root / "btc_cases" / case / "initial" / "raw_output", "pdf.txt")
                )
                data[label][case]["cdf_initial"] = load_array(
                    btc_curve_path(root / "btc_cases" / case / "initial" / "raw_output", "cdf.txt")
                )
    return data


def positive_pdf(pdf: np.ndarray) -> np.ndarray:
    curve = pdf[pdf[:, 0] > 0.0]
    positive = np.flatnonzero(curve[:, 1] > 0.0)
    if positive.size == 0:
        return curve
    start = max(int(positive[0]) - 1, 0)
    stop = min(int(positive[-1]) + 2, len(curve))
    return curve[start:stop]


def positive_curve(curve: np.ndarray) -> np.ndarray:
    return curve[curve[:, 0] > 0.0]


def decade_ticks(xlim: tuple[float, float]) -> np.ndarray:
    lo = int(np.floor(np.log10(max(xlim[0], 1.0e-300))))
    hi = int(np.ceil(np.log10(max(xlim[1], 1.0e-300))))
    return 10.0 ** np.arange(lo, hi + 1)


def decade_tick_formatter(x: float, _pos: int) -> str:
    if x <= 0.0:
        return ""
    exponent = int(np.round(np.log10(x)))
    if np.isclose(x, 10.0 ** exponent):
        return rf"$10^{{{exponent}}}$"
    return ""


def style_btc_x_axis(ax: plt.Axes, xlim: tuple[float, float]) -> None:
    ax.set_xscale("log")
    ax.set_xlim(*xlim)
    ax.set_xticks(decade_ticks(xlim))
    ax.xaxis.set_major_formatter(FuncFormatter(decade_tick_formatter))
    ax.tick_params(axis="x", labelsize=BTC_XTICK_LABELSIZE)


def btc_curve(data: dict[str, np.ndarray], label: str) -> np.ndarray:
    if BTC_KIND == "cdf":
        return positive_curve(data[f"cdf_{label}"])
    return positive_pdf(data[f"pdf_{label}"])


def style_btc_axis(ax: plt.Axes, row_axis: tuple[float, np.ndarray, float] | None) -> None:
    if BTC_KIND == "cdf":
        ax.set_ylim(0.0, 1.0)
        ax.set_yticks(np.linspace(0.0, 1.0, 6))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda y, pos: f"{y:g}"))
        return

    if row_axis is None:
        raise ValueError("PDF axis settings are required for PDF plots")
    pdf_ymax, pdf_ticks, pdf_scale = row_axis
    ax.set_ylim(0.0, pdf_ymax)
    ax.set_yticks(pdf_ticks)
    ax.yaxis.set_major_formatter(FuncFormatter(lambda y, pos: f"{y / pdf_scale:g}"))
    ax.text(
        0.0,
        1.02,
        r"$\times 10^{-5}$",
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=11,
        clip_on=False,
    )


def pdf_linear_axis_settings(curves: list[np.ndarray], xlim: tuple[float, float], case: str) -> tuple[float, np.ndarray, float]:
    pdf_scale = 1.0e-5
    if case in PDF_BTC_YMAX_SCALED_BY_CASE:
        scaled_top = PDF_BTC_YMAX_SCALED_BY_CASE[case]
        ticks = np.linspace(0.0, scaled_top, 5) * pdf_scale
        return scaled_top * pdf_scale, ticks, pdf_scale

    ymax = 0.0
    for pdf in curves:
        visible = pdf[(pdf[:, 0] >= xlim[0]) & (pdf[:, 0] <= xlim[1])]
        if visible.size:
            ymax = max(ymax, float(np.nanmax(visible[:, 1])))
    scaled_top = max(2.0, float(np.ceil((ymax * 1.12) / pdf_scale / 2.0) * 2.0))
    ticks = np.linspace(0.0, scaled_top, 5) * pdf_scale
    return scaled_top * pdf_scale, ticks, pdf_scale


def write_pressure_summary() -> None:
    rows: list[dict[str, str]] = []
    for label, pressure, root in PRESSURE_RUNS:
        summary = root / "summary.csv"
        if not summary.exists():
            continue
        with summary.open(newline="", encoding="utf-8") as f:
            for row in csv.DictReader(f):
                row = dict(row)
                row["pressure_label"] = label
                row["pressure_drop_pa_for_plot"] = f"{pressure:g}"
                row["run_root"] = str(root.resolve())
                rows.append(row)
    if not rows:
        return
    fieldnames = ["pressure_label", "pressure_drop_pa_for_plot", "run_root"] + [
        key for key in rows[0].keys() if key not in {"pressure_label", "pressure_drop_pa_for_plot", "run_root"}
    ]
    with (OUT_DIR / "pressure_comparison_summary.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def plot_pressure_comparison(data: dict[str, dict[str, dict[str, np.ndarray]]]) -> None:
    r_norm = Normalize(vmin=0.0, vmax=12.0)
    r_cmap = plt.get_cmap("magma")
    deleted_color = "#2ca02c"

    btc_xmin = np.inf
    btc_xmax = 0.0
    btc_labels = ["initial", "final"] if SHOW_INITIAL_BTC else ["final"]
    for case, _ in CASES:
        for label, _, _ in PRESSURE_RUNS:
            for btc_label in btc_labels:
                curve = btc_curve(data[label][case], btc_label)
                if curve.size:
                    if BTC_KIND == "pdf":
                        visible = curve[curve[:, 1] > np.nanmax(curve[:, 1]) * 1.0e-4]
                    else:
                        visible = curve[(curve[:, 1] >= 1.0e-3) & (curve[:, 1] <= 0.999)]
                    extent = visible if visible.size else curve
                    btc_xmin = min(btc_xmin, float(np.nanmin(extent[:, 0])))
                    btc_xmax = max(btc_xmax, float(np.nanmax(extent[:, 0])))
    if not np.isfinite(btc_xmin):
        btc_xmin = 1.0e3
    x_min_decade = 10.0 ** np.floor(np.log10(max(btc_xmin, 1.0)))
    x_max_decade = 10.0 ** np.ceil(np.log10(max(btc_xmax, 1.0e4)))
    if "RST_PRESSURE_BTC_XMIN" in os.environ:
        x_min_decade = float(os.environ["RST_PRESSURE_BTC_XMIN"])
    if "RST_PRESSURE_BTC_XMAX" in os.environ:
        x_max_decade = float(os.environ["RST_PRESSURE_BTC_XMAX"])
    row_pdf_axis: dict[str, tuple[float, np.ndarray, float]] = {}
    if BTC_KIND != "cdf":
        for case, _ in CASES:
            curves = []
            for label, _, _ in PRESSURE_RUNS:
                for btc_label in btc_labels:
                    curves.append(btc_curve(data[label][case], btc_label))
            row_pdf_axis[case] = pdf_linear_axis_settings(curves, (x_min_decade, x_max_decade), case)

    fig, axes = plt.subplots(3, 4, figsize=(12.0, 8.7))
    fig.subplots_adjust(left=0.13, right=0.97, top=0.91, bottom=0.15, wspace=0.06, hspace=0.20)
    for ax in axes[:, 3]:
        pos = ax.get_position()
        ax.set_position([pos.x0 + 0.025, pos.y0, pos.width - 0.010, pos.height])

    for col, (label, _, _) in enumerate(PRESSURE_RUNS):
        axes[0, col].set_title(label, fontsize=15, pad=10)
    axes[0, 3].set_title("BTC", fontsize=15, pad=10)

    for row, (case, case_name) in enumerate(CASES):
        for col, (label, _, _) in enumerate(PRESSURE_RUNS):
            ax = axes[row, col]
            init = data[label][case]["init"]
            delta = data[label][case]["delta"]
            delta_b, deleted = align_delta_to_initial(init, delta)
            normal = ~deleted
            lc = LineCollection(
                to_segments_cm(init[normal]),
                cmap=r_cmap,
                norm=r_norm,
                linewidths=1.0,
                capstyle="round",
            )
            lc.set_array(np.maximum(-delta_b[normal] * 1.0e6, 0.0))
            ax.add_collection(lc)
            if np.any(deleted):
                deleted_lc = LineCollection(
                    to_segments_cm(init[deleted]),
                    colors=deleted_color,
                    linewidths=1.8,
                    capstyle="round",
                    zorder=5,
                )
                ax.add_collection(deleted_lc)
            style_xy(ax)
            if row < len(CASES) - 1:
                ax.set_xlabel("")

        ax = axes[row, 3]
        for label, _, _ in PRESSURE_RUNS:
            final_curve = btc_curve(data[label][case], "final")
            if SHOW_INITIAL_BTC:
                initial_curve = btc_curve(data[label][case], "initial")
                ax.plot(
                    initial_curve[:, 0],
                    initial_curve[:, 1],
                    color=PRESSURE_COLORS[label],
                    lw=1.45,
                    ls="-",
                    alpha=0.62,
                    label=f"{label} initial",
                )
            ax.plot(
                final_curve[:, 0],
                final_curve[:, 1],
                color=PRESSURE_COLORS[label],
                lw=2.1,
                ls="-",
                label=f"{label} final" if SHOW_INITIAL_BTC else label,
            )
        style_btc_x_axis(ax, (x_min_decade, x_max_decade))
        style_btc_axis(ax, None if BTC_KIND == "cdf" else row_pdf_axis[case])
        if row == len(CASES) - 1:
            ax.set_xlabel("Arrival time (s)", fontsize=12)
        if row == 1:
            ax.set_ylabel("Cumulative probability" if BTC_KIND == "cdf" else "PDF", fontsize=12)
        if row == 0:
            ax.legend(
                frameon=False,
                fontsize=8 if BTC_KIND == "cdf" and not SHOW_INITIAL_BTC else (10 if BTC_KIND == "cdf" else 7.4),
                loc="lower right" if BTC_KIND == "cdf" else "upper right",
                handlelength=2.6,
                labelspacing=0.20 if BTC_KIND == "cdf" else 0.16,
            )
        ax.tick_params(labelsize=11, length=3, width=0.8)
        ax.grid(True, alpha=0.25)

        pos = axes[row, 0].get_position()
        fig.text(0.025, 0.5 * (pos.y0 + pos.y1), case_name, ha="left", va="center", fontsize=15)

    fig.text(
        0.105,
        0.5 * (axes[0, 0].get_position().y1 + axes[-1, 0].get_position().y0),
        "y (cm)",
        ha="center",
        va="center",
        rotation=90,
        fontsize=12,
    )

    bottom_mid = axes[-1, 1].get_position()
    cbar_width = bottom_mid.width
    cbar_height = 0.018
    cbar_y = 0.055
    cax = fig.add_axes([bottom_mid.x0, cbar_y, cbar_width, cbar_height])
    cbar = fig.colorbar(ScalarMappable(norm=r_norm, cmap=r_cmap), cax=cax, orientation="horizontal")
    cbar.set_ticks(np.linspace(0.0, 12.0, 7))
    cbar.ax.tick_params(labelsize=11)
    cbar.ax.set_title(r"Aperture reduction, $-\Delta b$ ($\mu$m)", fontsize=12, pad=6)

    output_suffix = "_cdf" if BTC_KIND == "cdf" else ""
    for name in [f"paper_fig_pressure_comparison_vertical{output_suffix}"]:
        fig.savefig(OUT_DIR / f"{name}.png", dpi=300, facecolor="white", bbox_inches="tight")
        fig.savefig(OUT_DIR / f"{name}.pdf", facecolor="white", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update(
        {
            "font.family": "serif",
            "mathtext.fontset": "stix",
            "axes.linewidth": 0.9,
            "xtick.direction": "out",
            "ytick.direction": "out",
            "axes.labelsize": 12,
            "xtick.labelsize": 10,
            "ytick.labelsize": 10,
            "legend.fontsize": 10,
        }
    )
    data = load_pressure_data()
    write_pressure_summary()
    plot_pressure_comparison(data)
    print(f"[done] wrote {OUT_DIR}")


if __name__ == "__main__":
    main()
