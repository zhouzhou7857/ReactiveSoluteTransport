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

PRESSURE_RUNS = [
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
BASELINE_LABEL = "100 Pa"

PRESSURE_COLORS = {
    "50 Pa": "#4C78A8",
    "100 Pa": "#F28E2B",
    "200 Pa": "#C44E52",
}


def load_array(path: Path) -> np.ndarray:
    if not path.exists():
        raise FileNotFoundError(path)
    data = np.loadtxt(path, comments="#")
    if data.ndim == 1:
        data = data.reshape(1, -1)
    return data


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
                "pdf_final": load_array(root / "btc_cases" / case / "final" / "raw_output" / "pdf.txt"),
            }
            if label == BASELINE_LABEL:
                data[label][case]["pdf_initial"] = load_array(
                    root / "btc_cases" / case / "initial" / "raw_output" / "pdf.txt"
                )
    return data


def positive_pdf(pdf: np.ndarray) -> np.ndarray:
    return pdf[pdf[:, 0] > 0.0]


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

    pdf_scale = 1.0e-5
    row_pdf_ymax: dict[str, float] = {}
    pdf_xmin = np.inf
    pdf_xmax = 0.0
    for case, _ in CASES:
        case_ymax = 0.0
        for label, _, _ in PRESSURE_RUNS:
            final_pdf = positive_pdf(data[label][case]["pdf_final"])
            if final_pdf.size:
                case_ymax = max(case_ymax, float(np.nanmax(final_pdf[:, 1])))
                pdf_xmin = min(pdf_xmin, float(np.nanmin(final_pdf[:, 0])))
                pdf_xmax = max(pdf_xmax, float(np.nanmax(final_pdf[:, 0])))
        tick_top = max(2.0, np.ceil((case_ymax * 1.08) / pdf_scale / 2.0) * 2.0)
        row_pdf_ymax[case] = tick_top * pdf_scale
    row_pdf_ymax["p16_a2p5"] = 12.0 * pdf_scale
    if not np.isfinite(pdf_xmin):
        pdf_xmin = 1.0e3
    x_min_decade = max(1.0e3, 10.0 ** np.floor(np.log10(max(pdf_xmin, 1.0))))
    x_max_decade = 10.0 ** np.ceil(np.log10(max(pdf_xmax, 1.0e4)))

    fig, axes = plt.subplots(3, 4, figsize=(12.0, 8.7))
    fig.subplots_adjust(left=0.13, right=0.97, top=0.91, bottom=0.15, wspace=0.06, hspace=0.20)
    for ax in axes[:, 3]:
        pos = ax.get_position()
        ax.set_position([pos.x0 + 0.025, pos.y0, pos.width - 0.010, pos.height])

    for col, (label, _, _) in enumerate(PRESSURE_RUNS):
        axes[0, col].set_title(label, fontsize=15, pad=10)
    axes[0, 3].set_title("BTC response", fontsize=15, pad=10)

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
            final_pdf = positive_pdf(data[label][case]["pdf_final"])
            ax.plot(
                final_pdf[:, 0],
                final_pdf[:, 1],
                color=PRESSURE_COLORS[label],
                lw=2.1,
                ls="--",
                label=label,
            )
        ax.set_xscale("log")
        ax.set_xlim(x_min_decade, x_max_decade)
        ax.set_ylim(0.0, row_pdf_ymax[case])
        tick_top = row_pdf_ymax[case] / pdf_scale
        if case == "p12_a2p0":
            ax.set_yticks(np.arange(0.0, tick_top + 0.01, 0.5) * pdf_scale)
        else:
            ax.set_yticks(np.arange(0.0, tick_top + 0.1, 2.0) * pdf_scale)
        ax.yaxis.set_major_formatter(FuncFormatter(lambda y, pos: f"{y / pdf_scale:g}"))
        ax.text(
            0.0,
            1.035,
            r"$\times 10^{-5}$",
            transform=ax.transAxes,
            ha="center",
            va="bottom",
            fontsize=11,
            clip_on=False,
        )
        if row == len(CASES) - 1:
            ax.set_xlabel("Arrival time (s)", fontsize=12)
        if row == 1:
            ax.set_ylabel("PDF", fontsize=12)
        if row == 0:
            ax.legend(frameon=False, fontsize=9, loc="upper right")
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

    for name in ["paper_fig_pressure_comparison_vertical"]:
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
