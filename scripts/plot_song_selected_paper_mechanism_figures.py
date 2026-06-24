#!/usr/bin/env python3
from __future__ import annotations

import csv
import os
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter


REPO_ROOT = Path(__file__).resolve().parents[1]
RUN_ROOT = Path(
    os.environ.get(
        "RST_RUN_ROOT",
        REPO_ROOT / "Output" / "song_selected_10cm_total_injection_reference_volume_precipitation_u1em07_tinj1e07_ca150mmol_s6150mmol_np1e6_20260428_164921",
    )
).resolve()
OUT_DIR = RUN_ROOT / "figures" / "paper_mechanism"
BTC_XLIM = (
    float(os.environ.get("RST_MECHANISM_BTC_XMIN", "1e2")),
    float(os.environ.get("RST_MECHANISM_BTC_XMAX", "1e8")),
)
BTC_YMAX_SCALED = os.environ.get("RST_MECHANISM_BTC_YMAX_SCALED")
BTC_YMIN = os.environ.get("RST_MECHANISM_BTC_YMIN", "1e-8")
BTC_YMAX = os.environ.get("RST_MECHANISM_BTC_YMAX", "1e-3")
BTC_REBIN_SUFFIX = os.environ.get("RST_BTC_REBIN_SUFFIX", "rebin250")
BTC_VERTICAL_TICK_STEP_SCALED = os.environ.get("RST_MECHANISM_VERTICAL_BTC_TICK_STEP_SCALED")
BTC_KIND = os.environ.get("RST_MECHANISM_BTC_KIND", "pdf").strip().lower()
BTC_XTICK_LABELSIZE = float(os.environ.get("RST_BTC_XTICK_LABELSIZE", "12"))
BTC_XTICK_DECADE_STEP = int(os.environ.get("RST_BTC_XTICK_DECADE_STEP", "2"))

CASES = [
    ("p9_a1p5", 9, 1.5),
    ("p12_a2p0", 12, 2.0),
    ("p16_a2p5", 16, 2.5),
]

CASE_COLORS = {
    "p9_a1p5": "#4C78A8",
    "p12_a2p0": "#F28E2B",
    "p16_a2p5": "#C44E52",
}

CASE_DISPLAY_NAMES = {
    "p9_a1p5": "DFN 1",
    "p12_a2p0": "DFN 2",
    "p16_a2p5": "DFN 3",
}


def format_a(a: float) -> str:
    return str(int(a)) if float(a).is_integer() else str(a)


def case_label(case: str, p: int, a: float) -> str:
    return CASE_DISPLAY_NAMES.get(case, case)


def display_case(case: str) -> str:
    return CASE_DISPLAY_NAMES.get(case, case)


def load_array(path: Path) -> np.ndarray:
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


def load_summary() -> dict[str, dict[str, str]]:
    with (RUN_ROOT / "summary.csv").open(newline="", encoding="utf-8") as f:
        return {row["case"]: row for row in csv.DictReader(f)}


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
    ax.tick_params(axis="both", labelsize=11, length=3, width=0.8, pad=5)
    ax.set_xlabel("x (cm)", fontsize=11, labelpad=2)
    if ylabel:
        ax.set_ylabel("y (cm)", fontsize=11, labelpad=4)
    for spine in ax.spines.values():
        spine.set_color("#b9b9b9")
        spine.set_linewidth(0.8)


def paired_segments(init: np.ndarray, delta: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    n = min(init.shape[0], delta.shape[0])
    return init[:n], delta[:n]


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


def load_case_data() -> dict[str, dict[str, np.ndarray]]:
    out: dict[str, dict[str, np.ndarray]] = {}
    for case, _, _ in CASES:
        initial_raw = RUN_ROOT / "btc_cases" / case / "initial" / "raw_output"
        final_raw = RUN_ROOT / "btc_cases" / case / "final" / "raw_output"
        out[case] = {
            "init": load_array(RUN_ROOT / "pt_cases" / case / "raw_output" / "DFN_init.txt"),
            "final": load_array(RUN_ROOT / "pt_cases" / case / "raw_output" / "DFN.txt"),
            "delta": load_array(RUN_ROOT / "pt_cases" / case / "raw_output" / "DFN_aperture_delta.txt"),
            "cdf_initial": load_array(btc_curve_path(initial_raw, "cdf.txt")),
            "cdf_final": load_array(btc_curve_path(final_raw, "cdf.txt")),
            "pdf_initial": load_array(btc_curve_path(initial_raw, "pdf.txt")),
            "pdf_final": load_array(btc_curve_path(final_raw, "pdf.txt")),
        }
    return out


def btc_quantile(cdf: np.ndarray, q: float) -> float:
    return float(np.interp(q, cdf[:, 1], cdf[:, 0]))


def btc_l1_change(initial: np.ndarray, final: np.ndarray) -> float:
    tmin = max(float(initial[:, 0].min()), float(final[:, 0].min()))
    tmax = min(float(initial[:, 0].max()), float(final[:, 0].max()))
    grid = np.linspace(tmin, tmax, 1000)
    c0 = np.interp(grid, initial[:, 0], initial[:, 1])
    c1 = np.interp(grid, final[:, 0], final[:, 1])
    return float(np.trapezoid(np.abs(c1 - c0), grid) / (tmax - tmin))


def gini(values: np.ndarray) -> float:
    values = np.sort(values[np.isfinite(values) & (values >= 0.0)])
    if values.size == 0 or float(values.sum()) == 0.0:
        return 0.0
    n = values.size
    return float((2.0 * np.arange(1, n + 1) @ values) / (n * values.sum()) - (n + 1.0) / n)


def save(fig: plt.Figure, name: str) -> None:
    fig.savefig(OUT_DIR / f"{name}.png", dpi=300, facecolor="white", bbox_inches="tight")
    fig.savefig(OUT_DIR / f"{name}.pdf", facecolor="white", bbox_inches="tight")
    plt.close(fig)


def flow_norm(data_by_case: dict[str, dict[str, np.ndarray]]) -> Normalize:
    max_velocity_um_s = 0.0
    for case, _, _ in CASES:
        for key in ["init", "final"]:
            max_velocity_um_s = max(max_velocity_um_s, float(np.nanmax(np.abs(data_by_case[case][key][:, 5])) * 1.0e6))
    # Keep the legacy scale for low-pressure runs, but avoid saturation for high-pressure manuscript cases.
    vmax_um_s = max(18.0, float(np.ceil(max_velocity_um_s / 50.0) * 50.0))
    return Normalize(vmin=0.0, vmax=vmax_um_s * 1.0e-6)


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


def decade_ticks(xlim: tuple[float, float], step: int = 1) -> np.ndarray:
    lo = int(np.floor(np.log10(max(xlim[0], 1.0e-300))))
    hi = int(np.ceil(np.log10(max(xlim[1], 1.0e-300))))
    return 10.0 ** np.arange(lo, hi + 1, max(step, 1))


def decade_tick_formatter(x: float, _pos: int) -> str:
    if x <= 0.0:
        return ""
    exponent = int(np.round(np.log10(x)))
    if np.isclose(x, 10.0 ** exponent):
        return rf"$10^{{{exponent}}}$"
    return ""


def nice_log_upper(value: float) -> float:
    if not np.isfinite(value) or value <= 0.0:
        return 1.0
    exponent = np.floor(np.log10(value))
    decade = 10.0 ** exponent
    coefficient = value / decade
    if coefficient <= 1.0:
        return decade
    if coefficient <= 3.0:
        return 3.0 * decade
    return 10.0 * decade


def style_log_pdf_y_axis(ax: plt.Axes, ylim: tuple[float, float]) -> None:
    ax.set_yscale("log")
    ax.set_ylim(*ylim)
    ax.yaxis.set_major_locator(LogLocator(base=10.0))
    ax.yaxis.set_major_formatter(FuncFormatter(decade_tick_formatter))
    ax.yaxis.set_minor_locator(LogLocator(base=10.0, subs=np.arange(2.0, 10.0) * 0.1))
    ax.yaxis.set_minor_formatter(NullFormatter())


def style_btc_x_axis(ax: plt.Axes) -> None:
    ax.set_xscale("log")
    ax.set_xlim(*BTC_XLIM)
    ax.set_xticks(decade_ticks(BTC_XLIM, BTC_XTICK_DECADE_STEP))
    ax.xaxis.set_major_formatter(FuncFormatter(decade_tick_formatter))
    ax.tick_params(axis="x", labelsize=BTC_XTICK_LABELSIZE)


def style_btc_axis(ax: plt.Axes, data_by_case: dict[str, dict[str, np.ndarray]]) -> None:
    if BTC_KIND == "cdf":
        ax.set_ylim(0.0, 1.0)
        ax.set_yticks(np.linspace(0.0, 1.0, 6))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda y, pos: f"{y:g}"))
        return

    style_log_pdf_y_axis(ax, pdf_log_axis_settings(data_by_case))


def pdf_log_axis_settings(data_by_case: dict[str, dict[str, np.ndarray]]) -> tuple[float, float]:
    if BTC_YMIN is not None and BTC_YMAX is not None:
        ymin = float(BTC_YMIN)
        ymax = float(BTC_YMAX)
        if ymin <= 0.0 or ymax <= ymin:
            raise ValueError(f"Invalid mechanism BTC log y limits: {(ymin, ymax)}")
        return ymin, ymax

    values = []
    for case, _, _ in CASES:
        for key in ["pdf_initial", "pdf_final"]:
            pdf = positive_pdf(data_by_case[case][key])
            visible = pdf[(pdf[:, 0] >= BTC_XLIM[0]) & (pdf[:, 0] <= BTC_XLIM[1]) & (pdf[:, 1] > 0.0)]
            if visible.size:
                values.append(visible[:, 1])
    if not values:
        ymin, ymax = 1.0e-8, 1.0e-3
    else:
        y = np.concatenate(values)
        ymin = 10.0 ** np.floor(np.log10(max(float(np.nanpercentile(y, 1.0)), 1.0e-300)))
        ymax = nice_log_upper(float(np.nanmax(y)) * 1.08)
    if BTC_YMIN is not None:
        ymin = float(BTC_YMIN)
    if BTC_YMAX is not None:
        ymax = float(BTC_YMAX)
    elif BTC_YMAX_SCALED is not None:
        ymax = float(BTC_YMAX_SCALED) * 1.0e-5
    if ymin <= 0.0 or ymax <= ymin:
        raise ValueError(f"Invalid mechanism BTC log y limits: {(ymin, ymax)}")
    return ymin, ymax


def btc_plot_inputs(data: dict[str, np.ndarray]) -> tuple[np.ndarray, np.ndarray, str, str, str]:
    if BTC_KIND == "cdf":
        return (
            positive_curve(data["cdf_initial"]),
            positive_curve(data["cdf_final"]),
            "BTC",
            "Cumulative probability",
            "_cdf",
        )
    return (
        positive_pdf(data["pdf_initial"]),
        positive_pdf(data["pdf_final"]),
        "BTC",
        "PDF",
        "",
    )


def plot_mechanism_overview_legacy(data_by_case: dict[str, dict[str, np.ndarray]]) -> None:
    v_norm = flow_norm(data_by_case)
    v_cmap = plt.get_cmap("coolwarm")

    r_norm = Normalize(vmin=0.0, vmax=12.0)
    r_cmap = plt.get_cmap("magma")
    deleted_color = "#2ca02c"

    _, _, btc_title, btc_ylabel, output_suffix = btc_plot_inputs(data_by_case[CASES[0][0]])

    fig, axes = plt.subplots(3, 3, figsize=(10.4, 8.9))
    fig.subplots_adjust(left=0.07, right=0.88, top=0.94, bottom=0.08, wspace=0.16, hspace=0.28)

    for col, (case, p, a) in enumerate(CASES):
        init = data_by_case[case]["init"]
        final = data_by_case[case]["final"]
        delta = data_by_case[case]["delta"]
        curve0, curve1, _, _, _ = btc_plot_inputs(data_by_case[case])

        ax = axes[0, col]
        lc = LineCollection(to_segments_cm(final), cmap=v_cmap, norm=v_norm, linewidths=1.0, capstyle="round")
        lc.set_array(np.abs(final[:, 5]))
        ax.add_collection(lc)
        style_xy(ax, ylabel=(col == 0))
        ax.set_title(case_label(case, p, a), fontsize=15, pad=8)
        if col == 0:
            ax.text(-0.30, 0.5, "Final flow", transform=ax.transAxes, rotation=90, ha="center", va="center", fontsize=14)

        ax = axes[1, col]
        delta_b, deleted = align_delta_to_initial(init, delta)
        normal = ~deleted
        lc = LineCollection(to_segments_cm(init[normal]), cmap=r_cmap, norm=r_norm, linewidths=1.0, capstyle="round")
        lc.set_array(np.maximum(-delta_b[normal] * 1.0e6, 0.0))
        ax.add_collection(lc)
        if np.any(deleted):
            deleted_lc = LineCollection(to_segments_cm(init[deleted]), colors=deleted_color, linewidths=1.8, capstyle="round", zorder=5)
            ax.add_collection(deleted_lc)
        style_xy(ax, ylabel=(col == 0))
        if col == 0:
            ax.text(-0.30, 0.5, "Aperture reduction", transform=ax.transAxes, rotation=90, ha="center", va="center", fontsize=14)

        ax = axes[2, col]
        ax.plot(curve0[:, 0], curve0[:, 1], color="#4C78A8", lw=2.1, label="Initial")
        ax.plot(curve1[:, 0], curve1[:, 1], color="#F28E2B", lw=2.1, ls="-", label="Final")
        style_btc_x_axis(ax)
        style_btc_axis(ax, data_by_case)
        ax.set_xlabel("Arrival time (s)", fontsize=12)
        if col == 0:
            ax.set_ylabel(btc_ylabel, fontsize=12)
            ax.text(-0.30, 0.5, btc_title, transform=ax.transAxes, rotation=90, ha="center", va="center", fontsize=14)
        ax.tick_params(labelsize=11, length=3, width=0.8)
        ax.grid(True, alpha=0.25)
        ax.legend(frameon=False, fontsize=10, loc="upper left" if BTC_KIND == "cdf" else "upper right")

    sm = ScalarMappable(norm=v_norm, cmap=v_cmap)
    cbar = fig.colorbar(sm, ax=axes[0, :], fraction=0.025, pad=0.015)
    cbar.set_ticks(np.linspace(0, v_norm.vmax, 5))
    cbar.ax.yaxis.set_major_formatter(FuncFormatter(lambda x, pos: f"{x / 1.0e-6:.0f}"))
    cbar.ax.tick_params(labelsize=11)
    cbar.ax.set_title(r"$\times10^{-6}$", fontsize=11, pad=4)
    cbar.set_label("u (m/s)", fontsize=12)
    sm = ScalarMappable(norm=r_norm, cmap=r_cmap)
    cbar = fig.colorbar(sm, ax=axes[1, :], fraction=0.025, pad=0.015)
    cbar.set_ticks(np.linspace(0.0, 12.0, 7))
    cbar.ax.tick_params(labelsize=11)
    cbar.set_label(r"$-\Delta b$ ($\mu$m)", fontsize=12)
    save(fig, f"paper_fig_mechanism_overview{output_suffix}")


def plot_mechanism_overview_vertical(data_by_case: dict[str, dict[str, np.ndarray]]) -> None:
    v_norm = flow_norm(data_by_case)
    v_cmap = plt.get_cmap("coolwarm")

    r_norm = Normalize(vmin=0.0, vmax=12.0)
    r_cmap = plt.get_cmap("magma")
    deleted_color = "#2ca02c"

    _, _, btc_title, btc_ylabel, output_suffix = btc_plot_inputs(data_by_case[CASES[0][0]])

    fig, axes = plt.subplots(3, 4, figsize=(11.8, 8.7))
    fig.subplots_adjust(left=0.13, right=0.97, top=0.91, bottom=0.15, wspace=0.06, hspace=0.20)
    for ax in axes[:, 3]:
        pos = ax.get_position()
        ax.set_position([pos.x0 + 0.045, pos.y0, pos.width - 0.025, pos.height])

    column_titles = ["Initial flow", "Final flow", "Aperture reduction", btc_title]
    for col, title in enumerate(column_titles):
        axes[0, col].set_title(title, fontsize=15, pad=10)

    for row, (case, p, a) in enumerate(CASES):
        init = data_by_case[case]["init"]
        final = data_by_case[case]["final"]
        delta = data_by_case[case]["delta"]
        curve0, curve1, _, _, _ = btc_plot_inputs(data_by_case[case])

        ax = axes[row, 0]
        lc = LineCollection(to_segments_cm(init), cmap=v_cmap, norm=v_norm, linewidths=1.0, capstyle="round")
        lc.set_array(np.abs(init[:, 5]))
        ax.add_collection(lc)
        style_xy(ax, ylabel=False)
        if row < len(CASES) - 1:
            ax.set_xlabel("")

        ax = axes[row, 1]
        lc = LineCollection(to_segments_cm(final), cmap=v_cmap, norm=v_norm, linewidths=1.0, capstyle="round")
        lc.set_array(np.abs(final[:, 5]))
        ax.add_collection(lc)
        style_xy(ax, ylabel=False)
        if row < len(CASES) - 1:
            ax.set_xlabel("")

        ax = axes[row, 2]
        delta_b, deleted = align_delta_to_initial(init, delta)
        normal = ~deleted
        lc = LineCollection(to_segments_cm(init[normal]), cmap=r_cmap, norm=r_norm, linewidths=1.0, capstyle="round")
        lc.set_array(np.maximum(-delta_b[normal] * 1.0e6, 0.0))
        ax.add_collection(lc)
        if np.any(deleted):
            deleted_lc = LineCollection(to_segments_cm(init[deleted]), colors=deleted_color, linewidths=1.8, capstyle="round", zorder=5)
            ax.add_collection(deleted_lc)
        style_xy(ax, ylabel=False)
        if row < len(CASES) - 1:
            ax.set_xlabel("")

        ax = axes[row, 3]
        ax.plot(curve0[:, 0], curve0[:, 1], color="#4C78A8", lw=2.1, label="Initial")
        ax.plot(curve1[:, 0], curve1[:, 1], color="#F28E2B", lw=2.1, ls="-", label="Final")
        style_btc_x_axis(ax)
        style_btc_axis(ax, data_by_case)
        ax.set_xlabel("Arrival time (s)", fontsize=12 if row == len(CASES) - 1 else 0)
        if row < len(CASES) - 1:
            ax.set_xlabel("")
        if row == 0:
            ax.legend(frameon=False, fontsize=10, loc="upper right")
        if row == 1:
            ax.set_ylabel(btc_ylabel, fontsize=12)
        ax.tick_params(labelsize=11, length=3, width=0.8)
        ax.grid(True, alpha=0.25)

    fig.canvas.draw()
    for row, (case, p, a) in enumerate(CASES):
        pos = axes[row, 0].get_position()
        fig.text(0.025, 0.5 * (pos.y0 + pos.y1), case_label(case, p, a),
                 ha="left", va="center", fontsize=15)
    fig.text(0.105, 0.5 * (axes[0, 0].get_position().y1 + axes[-1, 0].get_position().y0),
             "y (cm)", ha="center", va="center", rotation=90, fontsize=12)

    bottom_left = axes[-1, 0].get_position()
    bottom_second = axes[-1, 1].get_position()
    bottom_third = axes[-1, 2].get_position()
    cbar_width = bottom_left.width
    cbar_height = 0.018
    cbar_y = 0.055
    flow_center = 0.5 * (bottom_left.x0 + bottom_left.x1 + bottom_second.x0 + bottom_second.x1) / 2.0
    reduction_center = 0.5 * (bottom_third.x0 + bottom_third.x1)

    sm = ScalarMappable(norm=v_norm, cmap=v_cmap)
    cax = fig.add_axes([flow_center - 0.5 * cbar_width, cbar_y, cbar_width, cbar_height])
    cbar = fig.colorbar(sm, cax=cax, orientation="horizontal")
    cbar.set_ticks(np.linspace(0, v_norm.vmax, 5))
    cbar.ax.xaxis.set_major_formatter(FuncFormatter(lambda x, pos: f"{x / 1.0e-6:.0f}"))
    cbar.ax.tick_params(labelsize=11)
    cbar.ax.set_title(r"Flow velocity, $u$ ($\times10^{-6}$ m/s)", fontsize=12, pad=6)
    sm = ScalarMappable(norm=r_norm, cmap=r_cmap)
    cax = fig.add_axes([reduction_center - 0.5 * cbar_width, cbar_y, cbar_width, cbar_height])
    cbar = fig.colorbar(sm, cax=cax, orientation="horizontal")
    cbar.set_ticks(np.linspace(0.0, 12.0, 7))
    cbar.ax.tick_params(labelsize=11)
    cbar.ax.set_title(r"Aperture reduction, $-\Delta b$ ($\mu$m)", fontsize=12, pad=6)
    save(fig, f"paper_fig_mechanism_overview_vertical{output_suffix}")


def plot_heterogeneity_vs_btc(data_by_case: dict[str, dict[str, np.ndarray]]) -> list[dict[str, float | str]]:
    metrics: list[dict[str, float | str]] = []
    for case, p, a in CASES:
        init = data_by_case[case]["init"]
        abs_v = np.abs(init[:, 5])
        cdf0 = data_by_case[case]["cdf_initial"]
        cdf1 = data_by_case[case]["cdf_final"]
        row = {
            "case": case,
            "p": p,
            "a": a,
            "velocity_cv": float(abs_v.std() / abs_v.mean()),
            "velocity_gini": gini(abs_v),
            "q90_q10": float(np.percentile(abs_v, 90) / np.percentile(abs_v, 10)),
            "btc_cdf_l1": btc_l1_change(cdf0, cdf1),
            "dt50_s": btc_quantile(cdf1, 0.5) - btc_quantile(cdf0, 0.5),
            "dt90_s": btc_quantile(cdf1, 0.9) - btc_quantile(cdf0, 0.9),
        }
        metrics.append(row)

    fig, ax = plt.subplots(figsize=(5.6, 4.3))
    for row in metrics:
        case = str(row["case"])
        ax.scatter(row["velocity_gini"], row["btc_cdf_l1"], s=90, color=CASE_COLORS[case], edgecolor="black", linewidth=0.8, zorder=3)
        ax.text(row["velocity_gini"] + 0.006, row["btc_cdf_l1"], display_case(case), fontsize=9, va="center")
    ax.set_xlabel("Initial velocity Gini coefficient")
    ax.set_ylabel(r"BTC sensitivity, $\langle |CDF_f-CDF_i| \rangle$")
    ax.grid(True, alpha=0.25)
    fig.tight_layout()
    save(fig, "paper_fig_heterogeneity_vs_btc_sensitivity")

    fig, ax = plt.subplots(figsize=(6.0, 4.3))
    x = np.arange(len(metrics))
    width = 0.25
    labels = [display_case(str(row["case"])) for row in metrics]
    ax.bar(x - width, [row["dt50_s"] / 86400.0 for row in metrics], width, color="#4C78A8", label=r"$\Delta t_{50}$")
    ax.bar(x, [row["dt90_s"] / 86400.0 for row in metrics], width, color="#F28E2B", label=r"$\Delta t_{90}$")
    ax.bar(x + width, [row["btc_cdf_l1"] * 10.0 for row in metrics], width, color="#C44E52", label=r"$10\langle |CDF_f-CDF_i| \rangle$")
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel("BTC change metrics")
    ax.grid(True, axis="y", alpha=0.25)
    ax.legend(frameon=False)
    fig.tight_layout()
    save(fig, "paper_fig_btc_moment_changes")

    with (OUT_DIR / "paper_mechanism_metrics.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(metrics[0].keys()))
        writer.writeheader()
        writer.writerows(metrics)
    return metrics


def plot_dominant_channel_overlay(data_by_case: dict[str, dict[str, np.ndarray]]) -> None:
    all_reduction = np.concatenate([np.maximum(-data_by_case[case]["delta"][:, 6] * 1.0e6, 0.0) for case, _, _ in CASES])
    r_max = max(1.0, float(np.ceil(np.max(all_reduction))))
    norm = Normalize(vmin=0.0, vmax=r_max)
    cmap = plt.get_cmap("magma")

    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.85))
    fig.subplots_adjust(left=0.08, right=0.90, top=0.83, bottom=0.22, wspace=0.18)
    for idx, (ax, (case, p, a)) in enumerate(zip(axes, CASES)):
        init, delta = paired_segments(data_by_case[case]["init"], data_by_case[case]["delta"])
        flux_proxy = np.abs(init[:, 5]) * init[:, 4]
        threshold = np.percentile(flux_proxy, 90)
        top = flux_proxy >= threshold
        base = LineCollection(to_segments_cm(init), colors="#d2d2d2", linewidths=0.55, capstyle="round")
        ax.add_collection(base)
        lc = LineCollection(to_segments_cm(delta[top]), cmap=cmap, norm=norm, linewidths=1.8, capstyle="round")
        lc.set_array(np.maximum(-delta[top, 6] * 1.0e6, 0.0))
        ax.add_collection(lc)
        style_xy(ax, ylabel=(idx == 0))
        ax.text(0.5, 1.04, case_label(case, p, a), transform=ax.transAxes, ha="center", va="bottom", fontsize=13)
    sm = ScalarMappable(norm=norm, cmap=cmap)
    cbar = fig.colorbar(sm, ax=axes, fraction=0.035, pad=0.02)
    cbar.set_label(r"Top-flow $-\Delta b$ ($\mu$m)", fontsize=10, labelpad=6)
    cbar.ax.tick_params(labelsize=10, length=3, width=0.8)
    save(fig, "paper_fig_dominant_channel_aperture_overlay")


def plot_velocity_aperture_scatter(data_by_case: dict[str, dict[str, np.ndarray]]) -> None:
    fig, ax = plt.subplots(figsize=(5.8, 4.4))
    for case, _, _ in CASES:
        init, delta = paired_segments(data_by_case[case]["init"], data_by_case[case]["delta"])
        x = np.abs(init[:, 5]) / 1.0e-7
        y = np.maximum(-delta[:, 6] * 1.0e6, 0.0)
        ax.scatter(x, y, s=16, color=CASE_COLORS[case], alpha=0.55, edgecolor="none", label=display_case(case))
    ax.set_xlabel(r"Initial $u$ ($\times10^{-7}$ m/s)")
    ax.set_ylabel(r"Aperture reduction, $-\Delta b$ ($\mu$m)")
    ax.grid(True, alpha=0.25)
    ax.legend(frameon=False)
    fig.tight_layout()
    save(fig, "paper_fig_velocity_vs_aperture_reduction_scatter")


def plot_lorenz_curves(data_by_case: dict[str, dict[str, np.ndarray]]) -> None:
    fig, ax = plt.subplots(figsize=(5.4, 4.4))
    for case, _, _ in CASES:
        init = data_by_case[case]["init"]
        lengths = np.sqrt((init[:, 2] - init[:, 0]) ** 2 + (init[:, 3] - init[:, 1]) ** 2)
        flux = np.abs(init[:, 5]) * init[:, 4]
        order = np.argsort(flux)
        length_frac = np.concatenate([[0.0], np.cumsum(lengths[order]) / lengths.sum()])
        flow_weight = flux[order] * lengths[order]
        flow_frac = np.concatenate([[0.0], np.cumsum(flow_weight) / flow_weight.sum()])
        ax.plot(length_frac, flow_frac, lw=2.4, color=CASE_COLORS[case], label=display_case(case))
    ax.plot([0, 1], [0, 1], color="#777777", lw=1.2, ls="--")
    ax.set_xlabel("Cumulative fracture length fraction")
    ax.set_ylabel("Cumulative flow fraction")
    ax.grid(True, alpha=0.25)
    ax.legend(frameon=False)
    fig.tight_layout()
    save(fig, "paper_fig_flow_lorenz_curves")


def plot_initial_flow_fields(data_by_case: dict[str, dict[str, np.ndarray]]) -> None:
    all_abs_v = np.concatenate([np.abs(data_by_case[case]["init"][:, 5]) for case, _, _ in CASES])
    norm = Normalize(vmin=0.0, vmax=18.0e-6)
    cmap = plt.get_cmap("coolwarm")

    fig, axes = plt.subplots(1, 3, figsize=(7.1, 2.7), constrained_layout=False)
    fig.subplots_adjust(left=0.08, right=0.90, top=0.82, bottom=0.22, wspace=0.16)
    for idx, (ax, (case, p, a)) in enumerate(zip(axes, CASES)):
        init = data_by_case[case]["init"]
        lc = LineCollection(to_segments_cm(init), cmap=cmap, norm=norm, linewidths=1.05, capstyle="round")
        lc.set_array(np.abs(init[:, 5]))
        ax.add_collection(lc)
        style_xy(ax, ylabel=(idx == 0))
        ax.text(0.5, 1.04, case_label(case, p, a), transform=ax.transAxes, ha="center", va="bottom", fontsize=15)
    sm = ScalarMappable(norm=norm, cmap=cmap)
    cbar = fig.colorbar(sm, ax=axes, fraction=0.035, pad=0.02)
    cbar.set_ticks(np.linspace(0.0, norm.vmax, 5))
    cbar.ax.yaxis.set_major_formatter(FuncFormatter(lambda x, pos: f"{x / 1.0e-6:.0f}"))
    cbar.ax.set_title(r"$\times10^{-6}$", fontsize=11, pad=4)
    cbar.set_label("u (m/s)", fontsize=12, labelpad=6)
    cbar.ax.tick_params(labelsize=11, length=3, width=0.8)
    save(fig, "fig_initial_flow_field_triptych")

    for case, p, a in CASES:
        init = data_by_case[case]["init"]
        fig, ax = plt.subplots(figsize=(3.2, 3.0))
        lc = LineCollection(to_segments_cm(init), cmap=cmap, norm=norm, linewidths=1.05, capstyle="round")
        lc.set_array(np.abs(init[:, 5]))
        ax.add_collection(lc)
        style_xy(ax, ylabel=True)
        ax.text(0.5, 1.04, case_label(case, p, a), transform=ax.transAxes, ha="center", va="bottom", fontsize=15)
        cbar = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), ax=ax, fraction=0.046, pad=0.035)
        cbar.set_ticks(np.linspace(0.0, norm.vmax, 5))
        cbar.ax.yaxis.set_major_formatter(FuncFormatter(lambda x, pos: f"{x / 1.0e-6:.0f}"))
        cbar.ax.set_title(r"$\times10^{-6}$", fontsize=11, pad=4)
        cbar.set_label("u (m/s)", fontsize=12, labelpad=6)
        cbar.ax.tick_params(labelsize=11, length=3, width=0.8)
        fig.tight_layout()
        save(fig, f"fig_initial_flow_field_{case}")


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
    data = load_case_data()
    plot_initial_flow_fields(data)
    plot_mechanism_overview_legacy(data)
    plot_mechanism_overview_vertical(data)
    plot_heterogeneity_vs_btc(data)
    plot_dominant_channel_overlay(data)
    plot_velocity_aperture_scatter(data)
    plot_lorenz_curves(data)
    print(OUT_DIR)


if __name__ == "__main__":
    main()
