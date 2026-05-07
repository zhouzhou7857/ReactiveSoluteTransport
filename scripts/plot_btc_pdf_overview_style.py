#!/usr/bin/env python3
from __future__ import annotations

import csv
import os
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


REPO_ROOT = Path(__file__).resolve().parents[1]
RUN_ROOT = Path(
    os.environ.get(
        "RST_RUN_ROOT",
        REPO_ROOT
        / "Output"
        / "song_selected_10cm_total_injection_reference_volume_precipitation_dp100Pa_tinj1e07_ca150mmol_s6150mmol_np1e06_20260504_dp100Pa_clean_rdt1e03",
    )
).resolve()
FIG_DIR = RUN_ROOT / "figures"

CASE_DISPLAY_NAMES = {
    "p9_a1p5": "DFN 1",
    "p12_a2p0": "DFN 2",
    "p16_a2p5": "DFN 3",
}
INITIAL_COLOR = "#4C78A8"
FINAL_COLOR = "#F28E2B"


def load_pdf(case: str, label: str) -> np.ndarray:
    path = RUN_ROOT / "btc_cases" / case / label / "raw_output" / "pdf.txt"
    data = np.loadtxt(path)
    if data.ndim == 1:
        data = data.reshape(1, -1)
    return data[data[:, 0] > 0.0]


def save(fig: plt.Figure, name: str) -> None:
    fig.savefig(FIG_DIR / f"{name}.png", dpi=240, facecolor="white", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    with (RUN_ROOT / "summary.csv").open(newline="", encoding="utf-8") as f:
        cases = [row["case"] for row in csv.DictReader(f)]
    cases = sorted(cases)

    pdf_data = {
        case: {
            "initial": load_pdf(case, "initial"),
            "final": load_pdf(case, "final"),
        }
        for case in cases
    }
    ymax = 0.0
    for case in cases:
        for label in ["initial", "final"]:
            data = pdf_data[case][label]
            if data.size:
                ymax = max(ymax, float(np.nanmax(data[:, 1])))
    ymax *= 1.08

    plt.rcParams.update(
        {
            "font.family": "serif",
            "mathtext.fontset": "stix",
            "axes.labelsize": 14,
            "xtick.labelsize": 12,
            "ytick.labelsize": 12,
            "legend.fontsize": 11,
        }
    )

    fig, axes = plt.subplots(1, len(cases), figsize=(11.5, 3.8), sharey=True)
    if len(cases) == 1:
        axes = [axes]
    for idx, (ax, case) in enumerate(zip(axes, cases)):
        pdf0 = pdf_data[case]["initial"]
        pdf1 = pdf_data[case]["final"]
        ax.plot(pdf0[:, 0], pdf0[:, 1], color=INITIAL_COLOR, lw=2.3, label="Initial")
        ax.plot(pdf1[:, 0], pdf1[:, 1], color=FINAL_COLOR, lw=2.3, ls="--", label="Final")
        ax.set_xscale("log")
        ax.set_xlim(left=1.0)
        ax.set_ylim(0.0, ymax)
        ax.set_title(CASE_DISPLAY_NAMES.get(case, case), fontsize=15, pad=8)
        ax.set_xlabel("Arrival time (s)")
        if idx == 0:
            ax.set_ylabel("PDF")
        ax.grid(True, alpha=0.25)
        ax.legend(frameon=False, loc="upper right")
    fig.tight_layout()
    save(fig, "fig_btc_initial_vs_final_geometry_pdf_log")

    for case in cases:
        fig, ax = plt.subplots(figsize=(5.0, 3.8))
        pdf0 = pdf_data[case]["initial"]
        pdf1 = pdf_data[case]["final"]
        ax.plot(pdf0[:, 0], pdf0[:, 1], color=INITIAL_COLOR, lw=2.3, label="Initial")
        ax.plot(pdf1[:, 0], pdf1[:, 1], color=FINAL_COLOR, lw=2.3, ls="--", label="Final")
        ax.set_xscale("log")
        ax.set_xlim(left=1.0)
        ax.set_ylim(0.0, ymax)
        ax.set_title(CASE_DISPLAY_NAMES.get(case, case), fontsize=15, pad=8)
        ax.set_xlabel("Arrival time (s)")
        ax.set_ylabel("PDF")
        ax.grid(True, alpha=0.25)
        ax.legend(frameon=False, loc="upper right")
        fig.tight_layout()
        save(fig, f"fig_btc_initial_vs_final_geometry_pdf_log_{case}")

    print(FIG_DIR)


if __name__ == "__main__":
    main()
