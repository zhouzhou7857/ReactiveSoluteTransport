#!/usr/bin/env python3
from __future__ import annotations

import shutil
import subprocess
from io import BytesIO
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection
from PIL import Image


REPO_ROOT = Path(__file__).resolve().parents[1]
INPUT_DIR = REPO_ROOT / "Input"
OUTPUT_DIR = REPO_ROOT / "Output"
EXECUTABLE = REPO_ROOT / "Code" / "Release" / "ReactiveTransportPart"
EXEC_CWD = REPO_ROOT / "Code" / "Release"

OUT_DIR = OUTPUT_DIR / "dfn2_particle_transport_gif_pulse_0_1e5_100frames"
RAW_DIR = OUT_DIR / "raw_output"
INPUT_COPY_DIR = OUT_DIR / "input"
GIF_PATH = OUT_DIR / "dfn2_particles_pulse_0_1e5_100frames.gif"
PREVIEW_PATH = OUT_DIR / "dfn2_particles_pulse_0_1e5_preview.png"

DFN_REL = "song_selected_10cm/p12_a2p0/p12_a2p0_raw_filemode.txt"
DOMAIN_NAME = "dfn2_particle_gif_pulse_demo_domain_100Pa.txt"
SIM_NAME = "dfn2_particle_gif_pulse_demo_sim_t1e5_100frames.txt"
FILE_NAMES = OUT_DIR / "dfn2_particle_gif_pulse_demo_file_names.txt"

NB_PART = 1800
T_MAX = 1.0e5
N_FRAMES = 100
OUTPUT_INTERVAL = T_MAX / N_FRAMES
T_INJECTION = 1.0e4
PRESSURE_DROP_PA = 100.0
HEAD_DROP_M = PRESSURE_DROP_PA / (1000.0 * 9.81)


def clean_main_output() -> None:
    for pattern in [
        "DFN*.txt",
        "cdf.txt",
        "pdf.txt",
        "particle_positions_t*.csv",
        "initial_transport_diagnostics.txt",
        "mineral_volume_timeseries.csv",
    ]:
        for path in OUTPUT_DIR.glob(pattern):
            if path.is_file():
                path.unlink()


def copy_main_output() -> None:
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    for pattern in [
        "DFN*.txt",
        "cdf.txt",
        "pdf.txt",
        "particle_positions_t*.csv",
        "initial_transport_diagnostics.txt",
        "mineral_volume_timeseries.csv",
    ]:
        for path in OUTPUT_DIR.glob(pattern):
            if path.is_file():
                shutil.copy2(path, RAW_DIR / path.name)


def write_inputs() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    INPUT_COPY_DIR.mkdir(parents=True, exist_ok=True)

    domain_path = INPUT_DIR / "Domain_files" / DOMAIN_NAME
    domain_path.write_text(
        "1.000000000000e-01 1.000000000000e-01\n"
        "1.000000000000e-10 1.000000000000e+00\n"
        f"{HEAD_DROP_M:.12e} 0.0\n",
        encoding="ascii",
    )

    sim_path = INPUT_DIR / "Simulation_files" / SIM_NAME
    sim_path.write_text(
        f"{NB_PART}\n"
        "5.000000000000e-02\n"
        "0\n"
        "1.000000000000e-01\n"
        f"{T_MAX:.12e}\n"
        "200\n"
        "1\n"
        f"{T_INJECTION:.12e}\n"
        f"{OUTPUT_INTERVAL:.12e}\n"
        f"{OUTPUT_INTERVAL:.12e}\n"
        "1.000000000000e+00\n"
        "1.000000000000e+00\n"
        "2\n",
        encoding="ascii",
    )

    FILE_NAMES.write_text("\n".join([DOMAIN_NAME, SIM_NAME, DFN_REL]) + "\n", encoding="ascii")
    shutil.copy2(domain_path, INPUT_COPY_DIR / DOMAIN_NAME)
    shutil.copy2(sim_path, INPUT_COPY_DIR / SIM_NAME)
    shutil.copy2(INPUT_DIR / "DFN_files" / DFN_REL, INPUT_COPY_DIR / Path(DFN_REL).name)
    shutil.copy2(FILE_NAMES, INPUT_COPY_DIR / "File_names.txt")


def run_transport() -> None:
    clean_main_output()
    env = {
        **dict(__import__("os").environ),
        "RST_CHEM_MODE": "custom_delta_v",
        "RST_DELTA_V_A1": "0.0",
        "RST_DELTA_V_K1": "0.0",
        "RST_DELTA_V_A2": "0.0",
        "RST_DELTA_V_K2": "0.0",
        "RST_DELTA_V_L": "0.0",
        "RST_DELTA_V_VREF": "1.0",
        "RST_USE_VP_WIDTH_CORRECTION": "0",
        "RST_USE_EFFECTIVE_DIFFUSION_HEIGHT_FACTOR": "0",
    }
    completed = subprocess.run(
        [str(EXECUTABLE), str(FILE_NAMES)],
        cwd=EXEC_CWD,
        text=True,
        capture_output=True,
        check=False,
        env=env,
    )
    (OUT_DIR / "run.log").write_text(completed.stdout + "\n\n[stderr]\n" + completed.stderr, encoding="utf-8")
    if completed.returncode != 0:
        raise RuntimeError(f"ReactiveTransportPart failed; see {OUT_DIR / 'run.log'}")
    copy_main_output()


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


def load_particles(path: Path) -> tuple[float, np.ndarray]:
    if not path.exists() or path.stat().st_size <= len("time,particle_id,x,y,mesh_index,mesh_index_original\n"):
        frame_idx = int(path.stem.split("_t")[-1])
        return frame_idx * OUTPUT_INTERVAL, np.empty((0, 2))
    data = np.genfromtxt(path, delimiter=",", names=True)
    if data.size == 0:
        return 0.0, np.empty((0, 2))
    if data.ndim == 0:
        data = np.array([data])
    time_s = float(data["time"][0])
    points = np.column_stack([(data["x"] + 0.05) * 100.0, (data["y"] + 0.05) * 100.0])
    return time_s, points


def render_frame(dfn: np.ndarray, current: np.ndarray, previous: list[np.ndarray], time_s: float) -> Image.Image:
    fig, ax = plt.subplots(figsize=(7.2, 7.2), dpi=130)
    fig.patch.set_facecolor("#07111f")
    ax.set_facecolor("#07111f")

    ax.add_collection(LineCollection(to_segments_cm(dfn), colors="#7f9fbd", linewidths=0.85, alpha=0.62, capstyle="round"))

    for pts, alpha, size in zip(previous[-3:], [0.10, 0.17, 0.26], [7.0, 8.0, 9.0]):
        if pts.size:
            ax.scatter(pts[:, 0], pts[:, 1], s=size, c="#ff9d00", alpha=alpha, edgecolors="none", zorder=2)
    if current.size:
        ax.scatter(current[:, 0], current[:, 1], s=15.0, c="#ffd21f", alpha=0.94, edgecolors="none", zorder=4)
        ax.scatter(current[:, 0], current[:, 1], s=34.0, c="#ffd21f", alpha=0.12, edgecolors="none", zorder=3)

    ax.text(0.045, 0.955, f"t = {time_s / 1.0e6:.2f} x 10$^6$ s", transform=ax.transAxes, ha="left", va="top", color="#dfe9f3", fontsize=15, family="serif")
    ax.text(0.955, 0.045, "DFN 2", transform=ax.transAxes, ha="right", va="bottom", color="#dfe9f3", fontsize=16, family="serif", weight="semibold")

    ax.set_xlim(0.0, 10.0)
    ax.set_ylim(0.0, 10.0)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)
    fig.subplots_adjust(left=0, right=1, bottom=0, top=1)

    buffer = BytesIO()
    fig.savefig(buffer, format="png", facecolor=fig.get_facecolor())
    plt.close(fig)
    buffer.seek(0)
    return Image.open(buffer).convert("P", palette=Image.Palette.ADAPTIVE)


def make_gif() -> None:
    dfn = load_dfn(RAW_DIR / "DFN_init.txt")
    frames: list[Image.Image] = []
    previous: list[np.ndarray] = []
    for frame_idx in range(1, N_FRAMES + 1):
        path = RAW_DIR / f"particle_positions_t{frame_idx:06d}.csv"
        time_s, points = load_particles(path)
        frames.append(render_frame(dfn, points, previous, time_s))
        previous.append(points)

    frames[0].save(
        GIF_PATH,
        save_all=True,
        append_images=frames[1:],
        duration=55,
        loop=0,
        optimize=True,
        disposal=2,
    )
    frames[min(49, len(frames) - 1)].save(PREVIEW_PATH)


def main() -> None:
    write_inputs()
    run_transport()
    make_gif()
    print(GIF_PATH)
    print(PREVIEW_PATH)


if __name__ == "__main__":
    main()
