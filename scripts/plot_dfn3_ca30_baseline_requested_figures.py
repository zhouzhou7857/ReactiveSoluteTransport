#!/usr/bin/env python3
from __future__ import annotations

import os
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter, NullLocator


REPO_ROOT = Path(__file__).resolve().parents[1]
RUN_ROOT = Path(
    os.environ.get(
        "RST_RUN_ROOT",
        REPO_ROOT / "Output" / "Manuscript_dfn3_baseline_ca30_dp100_n4_np1e5_rdt100_20260607",
    )
)
CASE = "p16_a2p5"
FIG_DIR = RUN_ROOT / "figures"

def load_curve(path: Path) -> np.ndarray:
    data = np.loadtxt(path)
    if data.ndim == 1:
        data = data.reshape(1, -1)
    return data


def decade_formatter(value: float, _pos: int) -> str:
    if value <= 0:
        return ""
    exponent = int(np.round(np.log10(value)))
    if not np.isclose(value, 10.0**exponent):
        return ""
    return rf"$10^{{{exponent}}}$"


def to_segments_cm(data: np.ndarray) -> np.ndarray:
    out = data[:, [0, 1, 2, 3]].copy()
    out[:, [0, 2]] = (out[:, [0, 2]] + 0.05) * 100.0
    out[:, [1, 3]] = (out[:, [1, 3]] + 0.05) * 100.0
    return out.reshape(-1, 2, 2)


def effective_time_limits(curves: list[np.ndarray]) -> tuple[float, float, list[float]]:
    active_times: list[np.ndarray] = []
    for curve in curves:
        finite = np.isfinite(curve[:, 0]) & np.isfinite(curve[:, 1]) & (curve[:, 0] > 0.0) & (curve[:, 1] > 0.0)
        if np.any(finite):
            active_times.append(curve[finite, 0])
    if not active_times:
        return 1.0e3, 1.0e7, [1.0e3, 1.0e4, 1.0e5, 1.0e6, 1.0e7]

    times = np.concatenate(active_times)
    xmin = max(float(np.nanmin(times)) * 0.75, 1.0e-12)
    xmax = float(np.nanmax(times)) * 1.25
    first_decade = int(np.ceil(np.log10(xmin)))
    last_decade = int(np.floor(np.log10(xmax)))
    ticks = [10.0**exp for exp in range(first_decade, last_decade + 1)]
    return xmin, xmax, ticks


def style_log_time_axis(ax: plt.Axes, xmin: float, xmax: float, ticks: list[float]) -> None:
    ax.set_xscale("log")
    ax.set_xlim(xmin, xmax)
    ax.xaxis.set_major_locator(FixedLocator(ticks))
    ax.xaxis.set_major_formatter(FuncFormatter(decade_formatter))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.grid(True, alpha=0.22)
    ax.set_xlabel("Arrival time (s)")


def plot_btc_logx() -> None:
    initial_pdf = load_curve(RUN_ROOT / "btc_cases" / CASE / "initial" / "raw_output" / "pdf.txt")
    initial_cdf = load_curve(RUN_ROOT / "btc_cases" / CASE / "initial" / "raw_output" / "cdf.txt")
    final_pdf = load_curve(RUN_ROOT / "btc_cases" / CASE / "final" / "raw_output" / "pdf.txt")
    final_cdf = load_curve(RUN_ROOT / "btc_cases" / CASE / "final" / "raw_output" / "cdf.txt")

    initial_pdf = initial_pdf[initial_pdf[:, 0] > 0.0]
    final_pdf = final_pdf[final_pdf[:, 0] > 0.0]
    initial_cdf = initial_cdf[initial_cdf[:, 0] > 0.0]
    final_cdf = final_cdf[final_cdf[:, 0] > 0.0]
    xmin, xmax, ticks = effective_time_limits([initial_pdf, final_pdf])

    plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "stix"})
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.0))
    axes[0].plot(initial_pdf[:, 0], initial_pdf[:, 1], color="#4C78A8", lw=1.7, label="Initial geometry")
    axes[0].plot(final_pdf[:, 0], final_pdf[:, 1], color="#F28E2B", lw=1.7, ls="--", label="Final geometry")
    axes[1].plot(initial_cdf[:, 0], initial_cdf[:, 1], color="#4C78A8", lw=1.7, label="Initial geometry")
    axes[1].plot(final_cdf[:, 0], final_cdf[:, 1], color="#F28E2B", lw=1.7, ls="--", label="Final geometry")

    for ax in axes:
        style_log_time_axis(ax, xmin, xmax, ticks)
        ax.tick_params(axis="both", labelsize=9, length=3, width=0.7)
        for spine in ax.spines.values():
            spine.set_linewidth(0.7)

    axes[0].set_ylabel("PDF")
    axes[1].set_ylabel("CDF")
    axes[1].set_ylim(-0.02, 1.02)
    axes[0].legend(loc="upper right", frameon=False, fontsize=8, handlelength=2.8)
    fig.tight_layout(w_pad=1.0)

    names = [
        "fig_btc_initial_vs_final_geometry_cdf_pdf_p16_a2p5",
        "fig_btc_initial_vs_final_geometry_cdf_pdf",
        "fig_btc_initial_vs_final_geometry_cdf_pdf_logx_p16_a2p5",
    ]
    for name in names:
        fig.savefig(FIG_DIR / f"{name}.png", dpi=300, facecolor="white")
        fig.savefig(FIG_DIR / f"{name}.pdf", facecolor="white")
    plt.close(fig)


def plot_aperture_difference_map() -> None:
    data = np.loadtxt(RUN_ROOT / "pt_cases" / CASE / "raw_output" / "DFN_aperture_delta.txt", comments="#")
    if data.ndim == 1:
        data = data.reshape(1, -1)
    reduction_um = np.maximum(-data[:, 6] * 1.0e6, 0.0)
    vmax = max(1.0, float(np.ceil(np.nanmax(reduction_um))))
    norm = Normalize(vmin=0.0, vmax=vmax)

    plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "stix"})
    fig, ax = plt.subplots(figsize=(4.2, 4.0))
    lc = LineCollection(to_segments_cm(data), cmap=plt.get_cmap("magma"), norm=norm, linewidths=1.05, capstyle="round")
    lc.set_array(reduction_um)
    ax.add_collection(lc)
    ax.set_xlim(0.0, 10.0)
    ax.set_ylim(0.0, 10.0)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("x (cm)")
    ax.set_ylabel("y (cm)")
    ax.set_title("Aperture difference map")
    ax.tick_params(axis="both", labelsize=10, length=3, width=0.8)
    for spine in ax.spines.values():
        spine.set_linewidth(0.8)
    cbar = fig.colorbar(lc, ax=ax, orientation="horizontal", fraction=0.08, pad=0.14)
    cbar.set_label(r"Aperture reduction, $-\Delta b$ ($\mu$m)")
    fig.savefig(FIG_DIR / "fig_aperture_difference_map_p16_a2p5.png", dpi=300, facecolor="white", bbox_inches="tight")
    fig.savefig(FIG_DIR / "fig_aperture_difference_map_p16_a2p5.pdf", facecolor="white", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    plot_btc_logx()
    plot_aperture_difference_map()
    print(f"[done] wrote requested figures to {FIG_DIR}")


if __name__ == "__main__":
    main()
