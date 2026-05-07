#!/usr/bin/env python3
from __future__ import annotations

import os
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.cm import ScalarMappable
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize


REPO_ROOT = Path(__file__).resolve().parents[1]
RUN_ROOT = Path(
    os.environ.get(
        "RST_RUN_ROOT",
        REPO_ROOT
        / "Output"
        / "song_selected_10cm_total_injection_reference_volume_precipitation_u1em07_tinj1e07_ca150mmol_s6150mmol_np1e6_20260429_114739_rdt1e03",
    )
).resolve()
OUT_DIR = RUN_ROOT / "figures" / "correct_aperture_difference_maps"

CASES = [
    ("p9_a1p5", "DFN 1"),
    ("p12_a2p0", "DFN 2"),
    ("p16_a2p5", "DFN 3"),
]

DELETED_COLOR = "#ffff00"


def load_array(path: Path) -> np.ndarray:
    data = np.loadtxt(path, comments="#")
    if data.ndim == 1:
        data = data.reshape(1, -1)
    return data


def segment_key(row: np.ndarray) -> tuple[float, float, float, float]:
    pts = [
        (round(float(row[0]), 12), round(float(row[1]), 12)),
        (round(float(row[2]), 12), round(float(row[3]), 12)),
    ]
    pts = sorted(pts)
    return tuple(pts[0] + pts[1])


def align_delta_to_initial(init: np.ndarray, final: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    buckets: dict[tuple[float, float, float, float], list[int]] = defaultdict(list)
    for idx, row in enumerate(final):
        buckets[segment_key(row)].append(idx)

    delta_b = np.full(init.shape[0], np.nan)
    deleted = np.zeros(init.shape[0], dtype=bool)
    for idx, row in enumerate(init):
        matches = buckets.get(segment_key(row), [])
        if matches:
            final_row = final[matches.pop(0)]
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


def style_xy(ax: plt.Axes, ylabel: bool = False) -> None:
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


def load_case(case: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    raw_dir = RUN_ROOT / "pt_cases" / case / "raw_output"
    init = load_array(raw_dir / "DFN_init.txt")
    final = load_array(raw_dir / "DFN_aperture_delta.txt")
    delta_b, deleted = align_delta_to_initial(init, final)
    return init, delta_b, deleted


def draw_map(ax: plt.Axes, init: np.ndarray, delta_b: np.ndarray, deleted: np.ndarray, norm: Normalize, cmap) -> None:
    normal = ~deleted
    if np.any(normal):
        lc = LineCollection(to_segments_cm(init[normal]), cmap=cmap, norm=norm, linewidths=1.0, capstyle="round")
        lc.set_array(delta_b[normal] * 1.0e6)
        ax.add_collection(lc)
    if np.any(deleted):
        ax.add_collection(
            LineCollection(to_segments_cm(init[deleted]), colors=DELETED_COLOR, linewidths=1.8, capstyle="round", zorder=5)
        )


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update(
        {
            "font.family": "serif",
            "mathtext.fontset": "stix",
            "axes.labelsize": 13,
            "xtick.labelsize": 11,
            "ytick.labelsize": 11,
        }
    )

    case_data = [(case, label, *load_case(case)) for case, label in CASES]
    norm = Normalize(vmin=-5.0, vmax=0.0)
    cmap = plt.get_cmap("coolwarm").copy()

    fig, axes = plt.subplots(1, 3, figsize=(8.0, 3.05))
    fig.subplots_adjust(left=0.075, right=0.89, bottom=0.19, top=0.82, wspace=0.16)
    for idx, (ax, (_, label, init, delta_b, deleted)) in enumerate(zip(axes, case_data)):
        draw_map(ax, init, delta_b, deleted, norm, cmap)
        style_xy(ax, ylabel=(idx == 0))
        ax.set_title(label, fontsize=13, pad=7)
    cbar = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), ax=axes, fraction=0.035, pad=0.02)
    cbar.set_label(r"Aperture difference, $\Delta b$ [$\mu$m]", fontsize=11)
    fig.savefig(OUT_DIR / "correct_aperture_difference_map_triptych.png", dpi=300, bbox_inches="tight")
    fig.savefig(OUT_DIR / "correct_aperture_difference_map_triptych.pdf", bbox_inches="tight")
    plt.close(fig)

    for case, label, init, delta_b, deleted in case_data:
        fig, ax = plt.subplots(figsize=(3.6, 3.25))
        draw_map(ax, init, delta_b, deleted, norm, cmap)
        style_xy(ax, ylabel=True)
        ax.set_title(label, fontsize=13, pad=7)
        cbar = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), ax=ax, fraction=0.046, pad=0.035)
        cbar.set_label(r"$\Delta b$ [$\mu$m]", fontsize=11)
        fig.tight_layout()
        fig.savefig(OUT_DIR / f"correct_aperture_difference_map_{case}.png", dpi=300)
        fig.savefig(OUT_DIR / f"correct_aperture_difference_map_{case}.pdf")
        plt.close(fig)

    print(OUT_DIR)


if __name__ == "__main__":
    main()
