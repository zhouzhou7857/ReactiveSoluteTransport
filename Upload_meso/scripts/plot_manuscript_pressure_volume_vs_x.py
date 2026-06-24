#!/usr/bin/env python3
from __future__ import annotations

import csv
import os
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


REPO_ROOT = Path(__file__).resolve().parents[1]
OUTPUT_DIR = REPO_ROOT / "Output"

def parse_pressure_runs() -> list[tuple[str, Path]]:
    spec = os.environ.get("RST_PRESSURE_RUNS")
    if spec:
        runs = []
        for item in spec.split(";"):
            if not item.strip():
                continue
            parts = item.split("|", 2)
            if len(parts) == 3:
                label, _pressure, root = parts
            else:
                label, root = parts
            runs.append((label.strip(), Path(root.strip())))
        return runs
    return [
        (
            "50 Pa",
            OUTPUT_DIR / "Manuscript_single_particle_seg_n4_rdt100_dp50Pa_20260603_compare",
        ),
        (
            "100 Pa",
            OUTPUT_DIR / "Manuscript_single_particle_seg_n4_rdt100_20260602_100916",
        ),
        (
            "200 Pa",
            OUTPUT_DIR / "Manuscript_single_particle_seg_n4_rdt100_dp200Pa_20260603_compare",
        ),
    ]


PRESSURE_RUNS = parse_pressure_runs()

CASES = [
    ("p9_a1p5", "DFN 1"),
    ("p12_a2p0", "DFN 2"),
    ("p16_a2p5", "DFN 3"),
]

CASE_COLORS = {
    "p9_a1p5": "#4C78A8",
    "p12_a2p0": "#F28E2B",
    "p16_a2p5": "#C44E52",
}

OUT_DIR = Path(
    os.environ.get(
        "RST_PRESSURE_COMPARE_OUT",
        OUTPUT_DIR / "Manuscript_pressure_comparison_dp50_100_200_20260603" / "figures",
    )
)

THICKNESS_M = 1.0
LOCAL_BINS = np.linspace(0.0, 10.0, 51)
MAIN_YLIM = (0.0, 20.0)
MAIN_YTICKS = [0, 4, 8, 12, 16, 20]
LOCAL_YLIM = (0.0, 5.0)
LOCAL_YTICKS = [0, 1, 2, 3, 4, 5]


def load_delta(path: Path) -> np.ndarray:
    if not path.exists():
        raise FileNotFoundError(path)
    data = np.loadtxt(path, comments="#")
    if data.ndim == 1:
        data = data.reshape(1, -1)
    return data


def volume_profiles(delta: np.ndarray) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    x_mid_m = 0.5 * (delta[:, 0] + delta[:, 2])
    lengths_m = np.hypot(delta[:, 2] - delta[:, 0], delta[:, 3] - delta[:, 1])
    delta_b_m = delta[:, 6]
    volume_m3 = np.maximum(-2.0 * delta_b_m * lengths_m * THICKNESS_M, 0.0)

    order = np.argsort(x_mid_m)
    x_cm = (x_mid_m[order] + 0.05) * 100.0
    volume_cm3 = volume_m3[order] * 1.0e6
    cumulative_cm3 = np.cumsum(volume_cm3)

    # Include the inlet point so curves start at zero.
    x_profile = np.concatenate(([0.0], x_cm))
    v_profile = np.concatenate(([0.0], cumulative_cm3))

    local_cm3, bin_edges = np.histogram(x_cm, bins=LOCAL_BINS, weights=volume_cm3)
    bin_widths = np.diff(bin_edges)
    local_density_cm3_per_cm = local_cm3 / bin_widths
    local_x_cm = 0.5 * (bin_edges[:-1] + bin_edges[1:])

    return {
        "cumulative": (x_profile, v_profile),
        "local": (local_x_cm, local_density_cm3_per_cm),
    }


def collect_profiles() -> dict[str, dict[str, dict[str, tuple[np.ndarray, np.ndarray]]]]:
    profiles: dict[str, dict[str, dict[str, tuple[np.ndarray, np.ndarray]]]] = {}
    for pressure_label, root in PRESSURE_RUNS:
        profiles[pressure_label] = {}
        for case, _ in CASES:
            delta = load_delta(root / "pt_cases" / case / "raw_output" / "DFN_aperture_delta.txt")
            profiles[pressure_label][case] = volume_profiles(delta)
    return profiles


def write_profile_csv(profiles: dict[str, dict[str, dict[str, tuple[np.ndarray, np.ndarray]]]]) -> None:
    path = OUT_DIR / "pressure_cumulative_volume_vs_x_profiles.csv"
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["pressure_label", "case", "dfn_label", "profile_type", "x_cm", "value"])
        for pressure_label, case_profiles in profiles.items():
            for case, dfn_label in CASES:
                x_cm, volume_cm3 = case_profiles[case]["cumulative"]
                for x, v in zip(x_cm, volume_cm3):
                    writer.writerow([pressure_label, case, dfn_label, "cumulative_cm3", f"{x:.12e}", f"{v:.12e}"])
                x_cm, local_density = case_profiles[case]["local"]
                for x, v in zip(x_cm, local_density):
                    writer.writerow(
                        [pressure_label, case, dfn_label, "local_cm3_per_cm", f"{x:.12e}", f"{v:.12e}"]
                    )


def style_axis(ax: plt.Axes, title: str | None = None) -> None:
    if title:
        ax.set_title(title, fontsize=14, pad=8)
    ax.set_xlim(0.0, 10.0)
    ax.set_xlabel("x (cm)", fontsize=12)
    ax.grid(True, alpha=0.25)
    ax.tick_params(axis="both", labelsize=11, length=3, width=0.8)
    for spine in ax.spines.values():
        spine.set_linewidth(0.9)


def plot_individual(profiles: dict[str, dict[str, dict[str, tuple[np.ndarray, np.ndarray]]]]) -> None:
    for pressure_label, case_profiles in profiles.items():
        fig, ax = plt.subplots(figsize=(4.2, 3.4))
        ax_local = ax.twinx()
        for case, dfn_label in CASES:
            x_cm, volume_cm3 = case_profiles[case]["cumulative"]
            ax.plot(
                x_cm,
                volume_cm3,
                lw=2.0,
                color=CASE_COLORS[case],
                label=dfn_label,
            )
            local_x_cm, local_density = case_profiles[case]["local"]
            ax_local.plot(
                local_x_cm,
                local_density,
                lw=1.8,
                ls="-.",
                color=CASE_COLORS[case],
                alpha=0.65,
            )
        style_axis(ax, pressure_label)
        ax.set_ylim(*MAIN_YLIM)
        ax.set_yticks(MAIN_YTICKS)
        ax.set_ylabel("Cumulative volume change (cm$^3$)", fontsize=12)
        ax_local.set_ylim(*LOCAL_YLIM)
        ax_local.set_yticks(LOCAL_YTICKS)
        ax_local.set_ylabel("Local volume change (cm$^3$/cm)", fontsize=12)
        ax_local.tick_params(axis="y", labelsize=11, length=3, width=0.8)
        ax.legend(frameon=False, fontsize=10, loc="upper right")
        fig.tight_layout()
        slug = pressure_label.replace(" ", "")
        fig.savefig(OUT_DIR / f"paper_fig_cumulative_volume_vs_x_{slug}.png", dpi=300, facecolor="white")
        fig.savefig(OUT_DIR / f"paper_fig_cumulative_volume_vs_x_{slug}.pdf", facecolor="white")
        plt.close(fig)


def plot_combined(profiles: dict[str, dict[str, dict[str, tuple[np.ndarray, np.ndarray]]]]) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(10.8, 3.35), sharey=True)
    local_axes = []
    for ax, (pressure_label, case_profiles) in zip(axes, profiles.items()):
        ax_local = ax.twinx()
        local_axes.append(ax_local)
        for case, dfn_label in CASES:
            x_cm, volume_cm3 = case_profiles[case]["cumulative"]
            ax.plot(
                x_cm,
                volume_cm3,
                lw=2.0,
                color=CASE_COLORS[case],
                label=dfn_label,
            )
            local_x_cm, local_density = case_profiles[case]["local"]
            ax_local.plot(
                local_x_cm,
                local_density,
                lw=1.8,
                ls="-.",
                color=CASE_COLORS[case],
                alpha=0.65,
            )
        style_axis(ax, pressure_label)
        ax.set_ylim(*MAIN_YLIM)
        ax.set_yticks(MAIN_YTICKS)
        ax_local.set_ylim(*LOCAL_YLIM)
        ax_local.set_yticks(LOCAL_YTICKS)
        ax_local.tick_params(axis="y", labelsize=10, length=3, width=0.8)
        if ax is not axes[-1]:
            ax_local.set_yticklabels([])
    axes[0].set_ylabel("Cumulative volume change (cm$^3$)", fontsize=12)
    local_axes[-1].set_ylabel("Local volume change (cm$^3$/cm)", fontsize=12)
    axes[0].legend(frameon=False, fontsize=10, loc="upper right")
    fig.tight_layout(w_pad=1.3)
    fig.savefig(OUT_DIR / "paper_fig_cumulative_volume_vs_x_pressure_panels.png", dpi=300, facecolor="white")
    fig.savefig(OUT_DIR / "paper_fig_cumulative_volume_vs_x_pressure_panels.pdf", facecolor="white")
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
        }
    )
    profiles = collect_profiles()
    write_profile_csv(profiles)
    plot_individual(profiles)
    plot_combined(profiles)
    print(f"[done] wrote {OUT_DIR}")


if __name__ == "__main__":
    main()
