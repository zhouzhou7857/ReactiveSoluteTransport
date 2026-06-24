#!/usr/bin/env python3
from __future__ import annotations

import csv
import os
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter, NullLocator


REPO_ROOT = Path(__file__).resolve().parents[1]
OUTPUT_DIR = REPO_ROOT / "Output"
CASE = "p16_a2p5"
CASE_LABEL = "DFN 3"
REFERENCE_NB_PART = 1_000_000
PDF_Y_SCALE = 1.0e-5
ARRIVAL_TIME_XLIM = (1.0e2, 1.0e7)
ARRIVAL_TIME_TICKS = [1.0e2, 1.0e3, 1.0e4, 1.0e5, 1.0e6, 1.0e7]
COLORS = ["#4C78A8", "#F28E2B", "#59A14F", "#C44E52", "#8A60B0", "#2F9C95"]
APERTURE_CMAP = plt.get_cmap("magma_r")


def find_latest_group() -> Path:
    matches = sorted(
        list(OUTPUT_DIR.glob("Manuscript_dfn3_particle_number_sensitivity_total_initial_AoverV_*"))
        + list(OUTPUT_DIR.glob("Manuscript_dfn3_particle_number_sensitivity_single_particle_*"))
    )
    groups = [path for path in matches if path.is_dir() and (path / "run_index.csv").exists()]
    if not groups:
        raise FileNotFoundError("No DFN3 particle-number sensitivity group with run_index.csv found")
    return groups[-1]


GROUP_DIR = Path(os.environ["RST_DFN3_NP_GROUP_DIR"]) if "RST_DFN3_NP_GROUP_DIR" in os.environ else find_latest_group()
FIG_DIR = GROUP_DIR / "figures"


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


def np_label(value: int) -> str:
    coeff, exponent = f"{value:.3g}".split("e")
    coeff = coeff.rstrip("0").rstrip(".")
    return f"{coeff}e{int(exponent)}"


def load_curve(path: Path) -> np.ndarray:
    data = np.loadtxt(path)
    if data.ndim == 1:
        data = data.reshape(1, -1)
    return data


def load_delta(path: Path) -> np.ndarray:
    data = np.loadtxt(path, comments="#")
    if data.ndim == 1:
        data = data.reshape(1, -1)
    return data


def load_summary(root: Path) -> dict[str, str]:
    with (root / "summary.csv").open(newline="", encoding="utf-8") as f:
        rows = [row for row in csv.DictReader(f) if row["case"] == CASE]
    if not rows:
        raise RuntimeError(f"No {CASE} row in {root / 'summary.csv'}")
    return rows[0]


def load_runs() -> list[dict[str, object]]:
    with (GROUP_DIR / "run_index.csv").open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    runs = []
    for row in rows:
        root = Path(row["run_folder"])
        nb_part = int(float(row["nb_part"]))
        summary = load_summary(root)
        final_cdf = load_curve(root / "btc_cases" / CASE / "final" / "raw_output" / "cdf.txt")
        final_pdf = load_curve(root / "btc_cases" / CASE / "final" / "raw_output" / "pdf.txt")
        final_pdf = final_pdf[final_pdf[:, 0] > 0.0]
        delta = load_delta(root / "pt_cases" / CASE / "raw_output" / "DFN_aperture_delta.txt")
        runs.append(
            {
                "nb_part": nb_part,
                "label": np_label(nb_part),
                "root": root,
                "summary": summary,
                "cdf": final_cdf,
                "pdf": final_pdf,
                "delta": delta,
            }
        )
    return sorted(runs, key=lambda item: int(item["nb_part"]))


def quantile(cdf: np.ndarray, q: float) -> float:
    return float(np.interp(q, cdf[:, 1], cdf[:, 0]))


def cdf_l1(reference: np.ndarray, other: np.ndarray) -> float:
    tmin = max(float(reference[:, 0].min()), float(other[:, 0].min()))
    tmax = min(float(reference[:, 0].max()), float(other[:, 0].max()))
    grid = np.linspace(tmin, tmax, 1600)
    c0 = np.interp(grid, reference[:, 0], reference[:, 1])
    c1 = np.interp(grid, other[:, 0], other[:, 1])
    return float(np.trapezoid(np.abs(c1 - c0), grid) / (tmax - tmin))


def to_segments_cm(data: np.ndarray) -> np.ndarray:
    out = data[:, [0, 1, 2, 3]].copy()
    out[:, [0, 2]] = (out[:, [0, 2]] + 0.05) * 100.0
    out[:, [1, 3]] = (out[:, [1, 3]] + 0.05) * 100.0
    return out.reshape(-1, 2, 2)


def style_time_axis(ax: plt.Axes) -> None:
    ax.set_xscale("log")
    ax.set_xlim(*ARRIVAL_TIME_XLIM)
    ax.xaxis.set_major_locator(FixedLocator(ARRIVAL_TIME_TICKS))
    ax.xaxis.set_major_formatter(FuncFormatter(decade_formatter))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.grid(True, alpha=0.22)
    ax.set_xlabel("Arrival time (s)", fontsize=11)
    ax.tick_params(axis="both", labelsize=9, length=3, width=0.7)
    for spine in ax.spines.values():
        spine.set_linewidth(0.7)


def write_metrics(runs: list[dict[str, object]]) -> list[dict[str, object]]:
    reference = next((run for run in runs if int(run["nb_part"]) == REFERENCE_NB_PART), runs[-1])
    reference_cdf = reference["cdf"]
    assert isinstance(reference_cdf, np.ndarray)
    rows = []
    for run in runs:
        cdf = run["cdf"]
        delta = run["delta"]
        summary = run["summary"]
        assert isinstance(cdf, np.ndarray)
        assert isinstance(delta, np.ndarray)
        assert isinstance(summary, dict)
        rows.append(
            {
                "nb_part": int(run["nb_part"]),
                "label": str(run["label"]),
                "result_folder": str(run["root"]),
                "reaction_dt_s": float(summary["reaction_dt_s"]),
                "particle_volume_m3": float(summary["particle_volume_m3"]),
                "particle_surface_area_m2": float(summary["particle_surface_area_m2"]),
                "sum_particle_volume_m3": float(summary["sum_particle_volume_m3"]),
                "precipitated_volume_m3": float(summary["precipitated_volume_m3"]),
                "min_delta_aperture_um": float(summary["min_delta_aperture_um"]),
                "mean_delta_aperture_um": float(summary["mean_delta_aperture_um"]),
                "t50_s": quantile(cdf, 0.5),
                "t90_s": quantile(cdf, 0.9),
                "cdf_l1_vs_1e6_final": cdf_l1(reference_cdf, cdf),
                "max_aperture_reduction_um": float(np.nanmax(np.maximum(-delta[:, 6] * 1.0e6, 0.0))),
            }
        )
    with (GROUP_DIR / "dfn3_particle_number_sensitivity_metrics.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    return rows


def plot_btc(runs: list[dict[str, object]]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.0))
    pdf_ymax = 0.0
    for run, color in zip(runs, COLORS):
        pdf = run["pdf"]
        cdf = run["cdf"]
        assert isinstance(pdf, np.ndarray)
        assert isinstance(cdf, np.ndarray)
        if pdf.size:
            visible = (pdf[:, 0] >= ARRIVAL_TIME_XLIM[0]) & (pdf[:, 0] <= ARRIVAL_TIME_XLIM[1])
            values = pdf[visible, 1] if np.any(visible) else pdf[:, 1]
            pdf_ymax = max(pdf_ymax, float(np.nanmax(values)))
        axes[0].plot(pdf[:, 0], pdf[:, 1], lw=1.5, color=color, label=str(run["label"]))
        axes[1].plot(cdf[:, 0], cdf[:, 1], lw=1.5, color=color, label=str(run["label"]))

    for ax in axes:
        style_time_axis(ax)
    axes[0].set_ylabel("PDF", fontsize=11)
    tick_step = 1.5 * PDF_Y_SCALE
    pdf_ylim_top = max(3.0 * PDF_Y_SCALE, np.ceil(pdf_ymax / tick_step) * tick_step)
    axes[0].set_ylim(0.0, pdf_ylim_top)
    axes[0].yaxis.set_major_locator(FixedLocator(np.arange(0.0, pdf_ylim_top + 0.5 * tick_step, tick_step)))
    axes[0].yaxis.set_major_formatter(FuncFormatter(pdf_y_formatter))
    axes[0].text(0.01, 1.015, r"$\times 10^{-5}$", transform=axes[0].transAxes, ha="left", va="bottom", fontsize=8)
    axes[1].set_ylabel("CDF", fontsize=11)
    axes[1].set_ylim(-0.02, 1.02)
    axes[0].legend(
        loc="upper right",
        frameon=False,
        fontsize=7,
        handlelength=2.4,
        handletextpad=0.35,
        labelspacing=0.18,
        borderaxespad=0.2,
    )
    fig.tight_layout(w_pad=1.0)
    fig.savefig(FIG_DIR / "dfn3_particle_number_final_btc_cdf_pdf.png", dpi=300, facecolor="white")
    fig.savefig(FIG_DIR / "dfn3_particle_number_final_btc_cdf_pdf.pdf", facecolor="white")
    plt.close(fig)


def plot_metrics(metrics: list[dict[str, object]]) -> None:
    labels = [str(row["label"]) for row in metrics]
    colors = COLORS[: len(metrics)]
    x = np.arange(len(metrics))
    fig, axes = plt.subplots(2, 3, figsize=(12.0, 6.2))
    panels = [
        ("particle_volume_m3", r"Particle volume (m$^3$)"),
        ("particle_surface_area_m2", r"Particle area (m$^2$)"),
        ("precipitated_volume_m3", r"Precipitated volume (m$^3$)"),
        ("min_delta_aperture_um", r"Minimum $\Delta b$ ($\mu$m)"),
        ("t50_s", r"$t_{50}$ (s)"),
        ("cdf_l1_vs_1e6_final", r"$\langle |CDF-CDF_{1e6}| \rangle$"),
    ]
    for ax, (key, ylabel) in zip(axes.ravel(), panels):
        ax.bar(x, [float(row[key]) for row in metrics], color=colors)
        ax.set_xticks(x)
        ax.set_xticklabels(labels)
        ax.set_xlabel("particle number")
        ax.set_ylabel(ylabel)
        ax.grid(True, axis="y", alpha=0.25)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "dfn3_particle_number_sensitivity_metrics.png", dpi=300, facecolor="white")
    fig.savefig(FIG_DIR / "dfn3_particle_number_sensitivity_metrics.pdf", facecolor="white")
    plt.close(fig)


def plot_aperture_maps(runs: list[dict[str, object]]) -> None:
    max_value = 0.0
    for run in runs:
        delta = run["delta"]
        assert isinstance(delta, np.ndarray)
        max_value = max(max_value, float(np.nanmax(np.maximum(-delta[:, 6] * 1.0e6, 0.0))))
    vmax = max(1.0, np.ceil(max_value))
    norm = Normalize(vmin=0.0, vmax=vmax)

    fig, axes = plt.subplots(1, len(runs), figsize=(3.2 * len(runs), 4.05), sharex=True, sharey=True)
    if len(runs) == 1:
        axes = [axes]
    for ax, run in zip(axes, runs):
        delta = run["delta"]
        assert isinstance(delta, np.ndarray)
        values = np.maximum(-delta[:, 6] * 1.0e6, 0.0)
        lc = LineCollection(to_segments_cm(delta), cmap=APERTURE_CMAP, norm=norm, linewidths=1.05, capstyle="round")
        lc.set_array(values)
        ax.add_collection(lc)
        ax.set_xlim(0.0, 10.0)
        ax.set_ylim(0.0, 10.0)
        ax.set_aspect("equal", adjustable="box")
        ax.set_title(str(run["label"]), fontsize=13)
        ax.set_xlabel("x (cm)")
        ax.grid(False)
        ax.tick_params(axis="both", labelsize=10, length=3, width=0.8)
    axes[0].set_ylabel("y (cm)")
    cbar = fig.colorbar(lc, ax=axes, orientation="horizontal", fraction=0.08, pad=0.15)
    cbar.set_label(r"Aperture reduction, $-\Delta b$ ($\mu$m)")
    fig.savefig(FIG_DIR / "dfn3_particle_number_aperture_reduction_maps.png", dpi=300, facecolor="white", bbox_inches="tight")
    fig.savefig(FIG_DIR / "dfn3_particle_number_aperture_reduction_maps.pdf", facecolor="white", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update(
        {
            "font.family": "serif",
            "mathtext.fontset": "stix",
        }
    )
    runs = load_runs()
    metrics = write_metrics(runs)
    plot_btc(runs)
    plot_metrics(metrics)
    plot_aperture_maps(runs)
    print(f"[done] wrote {FIG_DIR}")


if __name__ == "__main__":
    main()
