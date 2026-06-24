#!/usr/bin/env python3
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter, NullLocator


REPO_ROOT = Path(__file__).resolve().parents[1]
OUTPUT_DIR = REPO_ROOT / "Output"
FIG_DIR = REPO_ROOT / "local_publish_artifacts" / "Figure"
CASE = "p16_a2p5"
PDF_Y_SCALE = 1.0e-5
ARRIVAL_TIME_XLIM = (1.0e2, 1.0e7)
ARRIVAL_TIME_TICKS = [1.0e2, 1.0e3, 1.0e4, 1.0e5, 1.0e6, 1.0e7]

GROUPS = [
    {
        "kind": "reaction_dt",
        "title": r"Geometry update interval $t_{\mathrm{geo}}$",
        "path": OUTPUT_DIR / "Manuscript2_dfn3_reaction_dt_sensitivity_ca25_dp1500_np1e6_n4_20260607 （反应时间间隔敏感性测试）",
    },
    {
        "kind": "particle_number",
        "title": r"Particle number $N_p$",
        "path": OUTPUT_DIR / "Manuscript2_dfn3_particle_number_sensitivity_ca25_dp1500_rdt100_n4_20260607 （粒子数敏感性测试）",
    },
    {
        "kind": "segmentation",
        "title": r"Segmentation number $n$",
        "path": OUTPUT_DIR / "Manuscript2_dfn3_segmentation_number_sensitivity_ca25_dp1500_np1e6_rdt100_20260607 （网格分割敏感性测试）",
    },
]

COLORS = ["#4C78A8", "#F28E2B", "#59A14F", "#C44E52", "#8A60B0", "#9D7660", "#4D4D4D", "#76B7B2"]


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
    return f"{scaled:g}"


def cdf_y_formatter(value: float, _pos: int) -> str:
    return f"{value:g}"


def load_curve(path: Path) -> np.ndarray:
    data = np.loadtxt(path)
    if data.ndim == 1:
        data = data.reshape(1, -1)
    return data


def np_label(value: int) -> str:
    if value == 10_000:
        return r"$10^4$"
    if value == 100_000:
        return r"$10^5$"
    if value == 1_000_000:
        return r"$10^6$"
    if value == 1_500_000:
        return r"$1.5\times10^6$"
    coeff, exponent = f"{value:.3g}".split("e")
    coeff = coeff.rstrip("0").rstrip(".")
    return rf"${coeff}\times10^{{{int(exponent)}}}$"


def load_group(group: dict[str, object]) -> list[dict[str, object]]:
    group_dir = Path(group["path"])
    kind = str(group["kind"])
    with (group_dir / "run_index.csv").open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    runs: list[dict[str, object]] = []
    for row in rows:
        root = Path(row["run_folder"])
        raw = root / "btc_cases" / CASE / "final" / "raw_output"
        if kind == "reaction_dt":
            value = float(row["reaction_dt_s"])
            label = f"{value:g} s"
            sort_key = value
        elif kind == "particle_number":
            value = int(float(row["nb_part"]))
            label = np_label(value)
            sort_key = value
        else:
            value = int(float(row["segmentation_n"]))
            label = f"n={value}"
            sort_key = value
        pdf = load_curve(raw / "pdf.txt")
        cdf = load_curve(raw / "cdf.txt")
        runs.append(
            {
                "label": label,
                "sort_key": sort_key,
                "pdf": pdf[pdf[:, 0] > 0.0],
                "cdf": cdf[cdf[:, 0] > 0.0],
            }
        )
    return sorted(runs, key=lambda item: float(item["sort_key"]))


def style_time_axis(ax: plt.Axes) -> None:
    ax.set_xscale("log")
    ax.set_xlim(*ARRIVAL_TIME_XLIM)
    ax.xaxis.set_major_locator(FixedLocator(ARRIVAL_TIME_TICKS))
    ax.xaxis.set_major_formatter(FuncFormatter(decade_formatter))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.grid(True, alpha=0.22)
    ax.tick_params(axis="both", labelsize=11, length=3.4, width=0.75)
    for spine in ax.spines.values():
        spine.set_linewidth(0.75)


def pdf_axis_top(runs: list[dict[str, object]]) -> float:
    ymax = 0.0
    for run in runs:
        pdf = run["pdf"]
        assert isinstance(pdf, np.ndarray)
        visible = (pdf[:, 0] >= ARRIVAL_TIME_XLIM[0]) & (pdf[:, 0] <= ARRIVAL_TIME_XLIM[1])
        if np.any(visible):
            ymax = max(ymax, float(np.nanmax(pdf[visible, 1])))
    tick_step = 1.5 * PDF_Y_SCALE
    return max(3.0 * PDF_Y_SCALE, np.ceil(ymax / tick_step) * tick_step)


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update(
        {
            "font.family": "serif",
            "mathtext.fontset": "stix",
            "axes.linewidth": 0.75,
            "xtick.direction": "out",
            "ytick.direction": "out",
        }
    )
    fig, axes = plt.subplots(2, 3, figsize=(10.8, 5.3), sharex=False)
    fig.subplots_adjust(left=0.075, right=0.99, top=0.86, bottom=0.13, wspace=0.28, hspace=0.30)

    for col, group in enumerate(GROUPS):
        runs = load_group(group)
        axes[0, col].set_title(str(group["title"]), fontsize=13, pad=24)
        pdf_top = pdf_axis_top(runs)
        pdf_ticks = np.arange(0.0, pdf_top + 0.75 * PDF_Y_SCALE, 1.5 * PDF_Y_SCALE)

        for run, color in zip(runs, COLORS):
            pdf = run["pdf"]
            cdf = run["cdf"]
            assert isinstance(pdf, np.ndarray)
            assert isinstance(cdf, np.ndarray)
            axes[0, col].plot(pdf[:, 0], pdf[:, 1], lw=1.55, color=color, label=str(run["label"]))
            axes[1, col].plot(cdf[:, 0], cdf[:, 1], lw=1.55, color=color)

        for row in range(2):
            style_time_axis(axes[row, col])
        if str(group["kind"]) == "particle_number":
            pdf_top = 15.0 * PDF_Y_SCALE
            pdf_ticks = np.arange(0.0, 15.0 + 0.1, 3.0) * PDF_Y_SCALE
        axes[0, col].set_ylim(0.0, pdf_top)
        axes[0, col].yaxis.set_major_locator(FixedLocator(pdf_ticks))
        axes[0, col].yaxis.set_major_formatter(FuncFormatter(pdf_y_formatter))
        axes[0, col].text(0.01, 1.015, r"$\times 10^{-5}$", transform=axes[0, col].transAxes, ha="left", va="bottom", fontsize=10)
        axes[1, col].set_ylim(-0.02, 1.02)
        axes[1, col].yaxis.set_major_formatter(FuncFormatter(cdf_y_formatter))
        axes[1, col].set_xlabel("Arrival time (s)", fontsize=12)
        axes[0, col].legend(
            loc="upper right",
            frameon=False,
            fontsize=9.5,
            handlelength=3.0,
            handletextpad=0.45,
            labelspacing=0.22,
            borderaxespad=0.2,
        )

    axes[0, 0].set_ylabel("PDF", fontsize=12)
    axes[1, 0].set_ylabel("CDF", fontsize=12)

    out_png = FIG_DIR / "fig_sensitivity_btc_pdf_cdf_2x3.png"
    out_pdf = FIG_DIR / "fig_sensitivity_btc_pdf_cdf_2x3.pdf"
    fig.savefig(out_png, dpi=300, facecolor="white")
    fig.savefig(out_pdf, facecolor="white")
    plt.close(fig)
    print(out_png)
    print(out_pdf)


if __name__ == "__main__":
    main()
