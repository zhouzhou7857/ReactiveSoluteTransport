#!/usr/bin/env python3
from __future__ import annotations

from io import BytesIO
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection
from PIL import Image


REPO_ROOT = Path(__file__).resolve().parents[1]
RUN_ROOT = (
    REPO_ROOT
    / "Output"
    / "song_selected_10cm_total_injection_reference_volume_precipitation_dp100Pa_tinj1e07_ca150mmol_s6150mmol_np1e06_sensitivity_dfn2_dp100Pa_rdt1e03_rdt1e03"
)
RAW_DIR = RUN_ROOT / "pt_cases" / "p12_a2p0" / "raw_output"
OUT_DIR = REPO_ROOT / "Output" / "dfn2_particle_transport_gif"
OUT_GIF = OUT_DIR / "dfn2_particle_transport_yellow_particles.gif"
OUT_PREVIEW = OUT_DIR / "dfn2_particle_transport_preview.png"

MAX_PARTICLES_PER_FRAME = 4500
RNG_SEED = 42


def load_dfn(path: Path) -> np.ndarray:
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


def load_particles(path: Path, rng: np.random.Generator) -> tuple[float, np.ndarray]:
    if path.stat().st_size <= len("time,particle_id,x,y,mesh_index,mesh_index_original\n"):
        return 0.0, np.empty((0, 2))
    data = np.genfromtxt(path, delimiter=",", names=True)
    if data.size == 0:
        return 0.0, np.empty((0, 2))
    if data.ndim == 0:
        data = np.array([data])
    time_s = float(data["time"][0])
    xy = np.column_stack([(data["x"] + 0.05) * 100.0, (data["y"] + 0.05) * 100.0])
    if xy.shape[0] > MAX_PARTICLES_PER_FRAME:
        keep = rng.choice(xy.shape[0], size=MAX_PARTICLES_PER_FRAME, replace=False)
        xy = xy[keep]
    return time_s, xy


def render_frame(
    dfn: np.ndarray,
    current: np.ndarray,
    previous: list[np.ndarray],
    time_s: float,
    save_preview: bool = False,
) -> Image.Image:
    fig, ax = plt.subplots(figsize=(7.2, 7.2), dpi=140)
    fig.patch.set_facecolor("#07111f")
    ax.set_facecolor("#07111f")

    base = LineCollection(to_segments_cm(dfn), colors="#86a4c2", linewidths=0.75, alpha=0.58, capstyle="round")
    ax.add_collection(base)

    trail_colors = ["#ff8a00", "#ffb000"]
    trail_alphas = [0.18, 0.30]
    trail_sizes = [7.0, 8.0]
    for pts, color, alpha, size in zip(previous[-2:], trail_colors, trail_alphas, trail_sizes):
        if pts.size:
            ax.scatter(pts[:, 0], pts[:, 1], s=size, c=color, alpha=alpha, edgecolors="none", zorder=3)

    if current.size:
        ax.scatter(current[:, 0], current[:, 1], s=10.5, c="#ffd21f", alpha=0.92, edgecolors="none", zorder=4)
        ax.scatter(current[:, 0], current[:, 1], s=24.0, c="#ffd21f", alpha=0.12, edgecolors="none", zorder=2)

    ax.text(
        0.045,
        0.955,
        f"t = {time_s / 1.0e6:.0f} x 10$^6$ s",
        transform=ax.transAxes,
        ha="left",
        va="top",
        color="#dfe9f3",
        fontsize=15,
        family="serif",
    )
    ax.text(
        0.955,
        0.045,
        "DFN 2",
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        color="#dfe9f3",
        fontsize=16,
        family="serif",
        weight="semibold",
    )

    ax.set_xlim(0.0, 10.0)
    ax.set_ylim(0.0, 10.0)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)
    fig.subplots_adjust(left=0, right=1, bottom=0, top=1)

    buffer = BytesIO()
    fig.savefig(buffer, format="png", dpi=140, facecolor=fig.get_facecolor())
    if save_preview:
        fig.savefig(OUT_PREVIEW, dpi=220, facecolor=fig.get_facecolor())
    plt.close(fig)
    buffer.seek(0)
    return Image.open(buffer).convert("P", palette=Image.Palette.ADAPTIVE)


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    dfn = load_dfn(RAW_DIR / "DFN_init.txt")
    particle_files = sorted(RAW_DIR.glob("particle_positions_t*.csv"))
    rng = np.random.default_rng(RNG_SEED)

    frames: list[Image.Image] = []
    previous: list[np.ndarray] = []
    for path in particle_files:
        time_s, points = load_particles(path, rng)
        if points.shape[0] == 0:
            continue
        frame = render_frame(dfn, points, previous, time_s, save_preview=(len(frames) == 4))
        frames.append(frame)
        previous.append(points)

    if not frames:
        raise RuntimeError(f"No particle frames found in {RAW_DIR}")

    frames[0].save(
        OUT_GIF,
        save_all=True,
        append_images=frames[1:] + [frames[-1]] * 3,
        duration=260,
        loop=0,
        optimize=True,
        disposal=2,
    )
    print(OUT_GIF)
    print(OUT_PREVIEW)


if __name__ == "__main__":
    main()
