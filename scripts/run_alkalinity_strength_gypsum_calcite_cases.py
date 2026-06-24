#!/usr/bin/env python3
from __future__ import annotations

import csv
import math
import os
import shutil
import subprocess
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Dict, Iterable, List

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize, TwoSlopeNorm
from matplotlib.ticker import FuncFormatter


REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_EXECUTABLE = REPO_ROOT / "Code" / "Release" / "ReactiveTransportPart"
DEFAULT_FILE_NAMES = REPO_ROOT / "Input" / "File_names.txt"
OUTPUT_ROOT = REPO_ROOT / "Output" / (
    "alkalinity_strength_gypsum_calcite_" + datetime.now().strftime("%Y%m%d_%H%M%S")
)
SEGMENTATION_N = max(1, int(float(os.environ.get("RST_ALK_CASE_SEGMENTATION_N", "1"))))
REACTION_DT_OVERRIDE = os.environ.get("RST_ALK_CASE_REACTION_DT")
CASE_BY_NAME: dict[str, "AlkCase"] = {}


@dataclass(frozen=True)
class AlkCase:
    name: str
    label: str
    ph: float
    alkalinity_mmol_per_kgw: float


CASES = [
    AlkCase("mild", "Mild\npH 8.2, Alk 5", 8.2, 5.0),
    AlkCase("baseline", "Baseline\npH 8.5, Alk 10", 8.5, 10.0),
    AlkCase("strong", "Strong\npH 9.0, Alk 20", 9.0, 20.0),
]
CASE_BY_NAME = {case.name: case for case in CASES}


def run(cmd: List[str], cwd: Path | None = None, env: Dict[str, str] | None = None, log_path: Path | None = None) -> str:
    log_file = None
    if log_path:
        log_path.parent.mkdir(parents=True, exist_ok=True)
        log_file = log_path.open("w", encoding="utf-8")
    with subprocess.Popen(
        cmd,
        cwd=str(cwd) if cwd else None,
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        bufsize=1,
    ) as proc:
        lines: List[str] = []
        assert proc.stdout is not None
        for line in proc.stdout:
            lines.append(line)
            if log_file:
                log_file.write(line)
                log_file.flush()
            print(line, end="")
        rc = proc.wait()
    if log_file:
        log_file.close()
    text = "".join(lines)
    if rc != 0:
        raise subprocess.CalledProcessError(rc, cmd, output=text)
    return text


def read_file_names(path: Path) -> tuple[str, str, str]:
    lines = [line.strip() for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
    if len(lines) < 3:
        raise ValueError(f"File_names file must contain at least 3 non-empty lines: {path}")
    return lines[0], lines[1], lines[2]


def read_simulation(path: Path) -> list[float]:
    values: list[float] = []
    for token in path.read_text(encoding="utf-8").split():
        values.append(float(token))
    if len(values) < 12:
        raise ValueError(f"Simulation file has too few numeric values: {path}")
    if len(values) < 13:
        values.append(2.0)
    return values[:13]


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="ascii")


def write_simulation(path: Path, values: list[float], nb_part: int | None = None, simulation_mode: int = 2) -> None:
    out = list(values)
    if nb_part is not None:
        out[0] = float(nb_part)
    out[12] = float(simulation_mode)
    text = (
        f"{int(out[0])}\n"
        f"{out[1]:.12e}\n"
        f"{int(out[2])}\n"
        f"{out[3]:.12e}\n"
        f"{out[4]:.12e}\n"
        f"{int(out[5])}\n"
        f"{int(out[6])}\n"
        f"{out[7]:.12e}\n"
        f"{out[8]:.12e}\n"
        f"{out[9]:.12e}\n"
        f"{out[10]:.12e}\n"
        f"{out[11]:.12e}\n"
        f"{int(out[12])}\n"
    )
    write_text(path, text)


def setup_case_tree(case_dir: Path, domain_name: str, simulation_name: str, dfn_name: str, executable: Path, dfn_source: Path | None = None) -> None:
    for sub in ["Domain_files", "Simulation_files", "DFN_files"]:
        (case_dir / "Input" / sub).mkdir(parents=True, exist_ok=True)
    (case_dir / "Code" / "Release").mkdir(parents=True, exist_ok=True)
    (case_dir / "Output").mkdir(parents=True, exist_ok=True)
    shutil.copy2(REPO_ROOT / "Input" / "Domain_files" / domain_name, case_dir / "Input" / "Domain_files" / domain_name)
    source = dfn_source if dfn_source is not None else REPO_ROOT / "Input" / "DFN_files" / dfn_name
    dfn_target = case_dir / "Input" / "DFN_files" / dfn_name
    dfn_target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source, dfn_target)
    shutil.copy2(executable, case_dir / "Code" / "Release" / executable.name)


def create_fixed_dfn_from_precheck(group_dir: Path, domain_name: str, sim_values: list[float], dfn_name: str, executable: Path) -> tuple[Path, float]:
    precheck_dir = group_dir / "precheck_geometry"
    setup_case_tree(precheck_dir, domain_name, "precheck_sim.txt", dfn_name, executable)
    write_simulation(precheck_dir / "Input" / "Simulation_files" / "precheck_sim.txt", sim_values, nb_part=1000, simulation_mode=1)
    write_text(precheck_dir / "Input" / "File_names.txt", f"{domain_name}\nprecheck_sim.txt\n{dfn_name}\n")
    run([str((precheck_dir / "Code" / "Release" / executable.name).resolve())], cwd=precheck_dir / "Code" / "Release", log_path=precheck_dir / "precheck.log")
    active = precheck_dir / "Output" / "DFN_aperture_delta.txt"
    raw = precheck_dir / "Output" / "DFN_raw.txt"
    source = active if active.exists() else raw
    rows = read_numeric_rows(source, min_cols=5)
    if rows.size == 0:
        raise RuntimeError(f"Precheck did not create numeric active DFN rows: {source}")
    rows = segment_rows(rows[:, :5], SEGMENTATION_N)
    fixed = group_dir / "fixed_dfn_from_precheck.txt"
    write_fixed_dfn(fixed, rows)
    area = two_wall_area(rows, thickness=sim_values[11])
    write_text(group_dir / "fixed_reactive_area_m2.txt", f"{area:.12e}\n")
    return fixed, area


def read_numeric_rows(path: Path, min_cols: int = 1) -> np.ndarray:
    rows: list[list[float]] = []
    for line in path.read_text(errors="ignore").splitlines():
        if line.startswith("#"):
            continue
        parts = line.replace(",", " ").split()
        vals: list[float] = []
        ok = True
        for part in parts:
            try:
                vals.append(float(part))
            except ValueError:
                ok = False
                break
        if ok and len(vals) >= min_cols:
            rows.append(vals)
    return np.asarray(rows, dtype=float) if rows else np.empty((0, 0), dtype=float)


def two_wall_area(rows: np.ndarray, thickness: float) -> float:
    if rows.size == 0:
        return 0.0
    lengths = np.hypot(rows[:, 2] - rows[:, 0], rows[:, 3] - rows[:, 1])
    return float(np.sum(2.0 * lengths * thickness))


def segment_rows(rows: np.ndarray, n_segments: int) -> np.ndarray:
    if n_segments <= 1 or rows.size == 0:
        return rows
    segmented: list[list[float]] = []
    for row in rows:
        x0, y0, x1, y1, aperture = [float(value) for value in row[:5]]
        for i in range(n_segments):
            f0 = i / n_segments
            f1 = (i + 1) / n_segments
            segmented.append(
                [
                    x0 + (x1 - x0) * f0,
                    y0 + (y1 - y0) * f0,
                    x0 + (x1 - x0) * f1,
                    y0 + (y1 - y0) * f1,
                    aperture,
                ]
            )
    return np.asarray(segmented, dtype=float)


def write_fixed_dfn(path: Path, rows: np.ndarray) -> None:
    lines = ["file", str(rows.shape[0])]
    for row in rows:
        lines.append(" ".join(f"{float(value):.12e}" for value in row[:5]))
    write_text(path, "\n".join(lines) + "\n")


def parse_env_file(path: Path) -> Dict[str, str]:
    env: Dict[str, str] = {}
    for line in path.read_text(encoding="ascii").splitlines():
        line = line.strip()
        if not line.startswith("export "):
            continue
        key, value = line[len("export ") :].split("=", 1)
        env[key.strip()] = value.strip()
    return env


def run_phreeqc_functions(group_dir: Path, case: AlkCase, sim_values: list[float], area_m2: float) -> Dict[str, str]:
    out_dir = group_dir / "phreeqc_functions" / case.name
    cmd = [
        "python3",
        str(REPO_ROOT / "scripts" / "generate_gypsum_dissolution_calcite_precipitation_functions.py"),
        "--v-ref",
        f"{sim_values[10]:.12e}",
        "--fracture-thickness",
        f"{sim_values[11]:.12e}",
        "--gypsum-area",
        f"{area_m2:.12e}",
        "--calcite-area",
        f"{area_m2:.12e}",
        "--ph",
        f"{case.ph:.12g}",
        "--alkalinity-mmol-per-kgw",
        f"{case.alkalinity_mmol_per_kgw:.12g}",
        "--t-max",
        f"{sim_values[4]:.12e}",
        "--output-dir",
        str(out_dir),
    ]
    phreeqc_exe = os.environ.get("RST_PHREEQC_EXE")
    phreeqc_db = os.environ.get("RST_PHREEQC_DB")
    if phreeqc_exe:
        cmd.extend(["--phreeqc-exe", phreeqc_exe])
    if phreeqc_db:
        cmd.extend(["--phreeqc-db", phreeqc_db])
    run(cmd, cwd=REPO_ROOT, log_path=out_dir / "generate_functions.log")
    return parse_env_file(out_dir / "pt_environment_summary.txt")


def runtime_env(base_env: Dict[str, str]) -> Dict[str, str]:
    env = os.environ.copy()
    env.update(base_env)
    env.update(
        {
            "RST_ACTIVE_ONLY_PARTICLES": "1",
            "RST_RECORD_PARTICLE_POSITIONS": "0",
            "RST_STREAM_PARTICLE_POSITIONS": "0",
            "RST_RECORD_INITIAL_PARTICLE_POSITIONS": "0",
            "RST_WRITE_PARTICLE_CHEMISTRY_SNAPSHOTS": "0",
            "RST_RECORD_PARTICLE_HISTORIES": "0",
            "RST_RECORD_SEGMENT_TIMES": "0",
            "RST_STORE_ARRIVAL_TIMES": "0",
            "RST_USE_PROJECTION_CACHE": "0",
        }
    )
    return env


def run_pt_case(group_dir: Path, case: AlkCase, domain_name: str, sim_values: list[float], fixed_dfn: Path, executable: Path, chem_env: Dict[str, str]) -> Path:
    case_dir = group_dir / "cases" / case.name
    sim_name = f"{case.name}_simulation.txt"
    dfn_name = "fixed_dfn_from_precheck.txt"
    setup_case_tree(case_dir, domain_name, sim_name, dfn_name, executable, dfn_source=fixed_dfn)
    nb_override = os.environ.get("RST_ALK_CASE_NPART")
    nb_part = int(float(nb_override)) if nb_override else None
    write_simulation(case_dir / "Input" / "Simulation_files" / sim_name, sim_values, nb_part=nb_part, simulation_mode=2)
    write_text(case_dir / "Input" / "File_names.txt", f"{domain_name}\n{sim_name}\n{dfn_name}\n")
    env = runtime_env(chem_env)
    run([str((case_dir / "Code" / "Release" / executable.name).resolve())], cwd=case_dir / "Code" / "Release", env=env, log_path=case_dir / "run.log")
    return case_dir


def read_segment_csv(path: Path) -> Dict[int, float]:
    result: Dict[int, float] = {}
    if not path.exists():
        return result
    with path.open(newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            try:
                result[int(float(row["mesh_index"]))] = float(row["cumulative_volume_change_m3"])
            except (KeyError, ValueError, TypeError):
                continue
    return result


def case_plot_data(case_dir: Path) -> dict[str, np.ndarray]:
    dfn = read_numeric_rows(case_dir / "Output" / "DFN_aperture_delta.txt", min_cols=4)
    if dfn.size == 0:
        raise RuntimeError(f"Missing DFN_aperture_delta numeric data for {case_dir}")
    n = dfn.shape[0]
    calcite_map = read_segment_csv(case_dir / "Output" / "segment_calcite_volume_change.csv")
    gypsum_map = read_segment_csv(case_dir / "Output" / "segment_gypsum_volume_change.csv")
    total_map = read_segment_csv(case_dir / "Output" / "segment_total_mineral_volume_change.csv")
    calcite = np.array([calcite_map.get(i, 0.0) for i in range(n)], dtype=float)
    gypsum = np.array([gypsum_map.get(i, 0.0) for i in range(n)], dtype=float)
    total = np.array([total_map.get(i, calcite[i] + gypsum[i]) for i in range(n)], dtype=float)
    lengths = np.hypot(dfn[:, 2] - dfn[:, 0], dfn[:, 3] - dfn[:, 1])
    aperture_scale_um = np.zeros_like(lengths)
    valid = lengths > 0.0
    aperture_scale_um[valid] = -1.0e6 / (2.0 * lengths[valid])
    centers_x = 0.5 * (dfn[:, 0] + dfn[:, 2])
    centers_y = 0.5 * (dfn[:, 1] + dfn[:, 3])
    distance = centers_x - float(np.nanmin(centers_x))
    segments_cm = np.stack([dfn[:, :2], dfn[:, 2:4]], axis=1)
    segments_cm[:, :, 0] = (segments_cm[:, :, 0] + 0.05) * 100.0
    segments_cm[:, :, 1] = (segments_cm[:, :, 1] + 0.05) * 100.0
    return {
        "dfn": dfn,
        "segments": np.stack([dfn[:, :2], dfn[:, 2:4]], axis=1),
        "segments_cm": segments_cm,
        "center_x": centers_x,
        "center_y": centers_y,
        "distance": distance,
        "calcite_raw": calcite,
        "calcite_precip": np.maximum(-calcite, 0.0),
        "gypsum_diss": np.maximum(gypsum, 0.0),
        "total": total,
        "gypsum_dissolution_aperture_um": np.maximum(-gypsum * aperture_scale_um, 0.0),
        "gypsum_aperture_reduction_um": gypsum * aperture_scale_um,
        "calcite_aperture_reduction_um": calcite * aperture_scale_um,
        "calcite_precipitation_aperture_um": -calcite * aperture_scale_um,
        "total_aperture_reduction_um": total * aperture_scale_um,
        "total_dissolution_positive_aperture_um": -total * aperture_scale_um,
    }


def positive_norm(values: Iterable[np.ndarray]) -> Normalize:
    vmax = max(float(np.nanmax(v)) if v.size else 0.0 for v in values)
    return Normalize(vmin=0.0, vmax=max(vmax, 1.0e-30))


def diverging_norm(values: Iterable[np.ndarray]) -> Normalize:
    vmax = max(float(np.nanmax(np.abs(v))) if v.size else 0.0 for v in values)
    return TwoSlopeNorm(vmin=-max(vmax, 1.0e-30), vcenter=0.0, vmax=max(vmax, 1.0e-30))


def trim_decimal_label(value: float) -> str:
    if abs(value) < 1.0e-15:
        return "0"
    return f"{value:g}".replace("-", "−")


def nice_upper(value: float) -> float:
    if not np.isfinite(value) or value <= 0.0:
        return 1.0
    exponent = math.floor(math.log10(value))
    base = 10.0 ** exponent
    scaled = value / base
    if scaled <= 1.0:
        nice = 1.0
    elif scaled <= 2.0:
        nice = 2.0
    elif scaled <= 5.0:
        nice = 5.0
    else:
        nice = 10.0
    return nice * base


def env_float(name: str, default: float) -> float:
    return float(os.environ.get(name, str(default)))


def style_dfn_axis(ax: plt.Axes, show_xlabel: bool, show_ylabel: bool) -> None:
    ax.set_xlim(0.0, 10.0)
    ax.set_ylim(0.0, 10.0)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xticks([0.0, 5.0, 10.0])
    ax.set_yticks([0.0, 5.0, 10.0])
    ax.tick_params(axis="both", labelsize=10, length=3, width=0.8, pad=4)
    ax.set_xlabel("x (cm)" if show_xlabel else "", fontsize=11, labelpad=2)
    ax.set_ylabel("")
    for spine in ax.spines.values():
        spine.set_color("#b9b9b9")
        spine.set_linewidth(0.8)


def plot_dfn_distributions(group_dir: Path, case_dirs: dict[str, Path]) -> None:
    plt.rcParams.update(
        {
            "font.family": "serif",
            "mathtext.fontset": "stix",
            "axes.linewidth": 0.9,
            "xtick.direction": "out",
            "ytick.direction": "out",
        }
    )
    data = {name: case_plot_data(path) for name, path in case_dirs.items()}
    auto_range = os.environ.get("RST_ALK_APERTURE_AUTO_RANGE", "0").strip().lower() in {"1", "true", "yes"}
    if auto_range:
        g_vmax = nice_upper(max(float(np.nanmax(item["gypsum_dissolution_aperture_um"])) for item in data.values()))
        c_abs = nice_upper(max(float(np.nanmax(np.abs(item["calcite_precipitation_aperture_um"]))) for item in data.values()))
        t_abs = nice_upper(max(float(np.nanmax(np.abs(item["total_dissolution_positive_aperture_um"]))) for item in data.values()))
    else:
        g_vmax = env_float("RST_ALK_GYPSUM_APERTURE_VMAX", 0.005)
        c_abs = abs(env_float("RST_ALK_CALCITE_APERTURE_VMIN", -0.003))
        t_abs = env_float("RST_ALK_TOTAL_APERTURE_ABS_MAX", 0.005)
    g_norm = Normalize(vmin=0.0, vmax=g_vmax, clip=True)
    c_norm = Normalize(vmin=-c_abs, vmax=0.0, clip=True)
    t_norm = TwoSlopeNorm(vmin=-t_abs, vcenter=0.0, vmax=t_abs)
    fig = plt.figure(figsize=(9.8, 8.9))
    gs = fig.add_gridspec(
        3,
        3,
        left=0.195,
        right=0.985,
        top=0.925,
        bottom=0.235,
        wspace=0.06,
        hspace=0.22,
    )
    axes = np.empty((len(CASES), 3), dtype=object)
    for row in range(len(CASES)):
        for col in range(3):
            axes[row, col] = fig.add_subplot(
                gs[row, col],
                sharex=axes[0, 0] if row or col else None,
                sharey=axes[0, 0] if row or col else None,
            )
    fig.text(0.165, 0.525, "y (cm)", rotation=90, ha="center", va="center", fontsize=11)
    col_defs = [
        ("gypsum_dissolution_aperture_um", "Gypsum dissolution", "viridis", g_norm),
        ("calcite_precipitation_aperture_um", "Calcite precipitation", "magma_r", c_norm),
        ("total_dissolution_positive_aperture_um", "Total aperture change", "coolwarm", t_norm),
    ]
    last_lc_by_col = []
    for row, case in enumerate(CASES):
        item = data[case.name]
        for col, (key, title, cmap, norm) in enumerate(col_defs):
            ax = axes[row, col]
            lc = LineCollection(item["segments_cm"], cmap=cmap, norm=norm, linewidths=0.82, capstyle="round")
            lc.set_array(item[key])
            ax.add_collection(lc)
            style_dfn_axis(ax, show_xlabel=(row == len(CASES) - 1), show_ylabel=(col == 0))
            if row == 0:
                ax.set_title(title, fontsize=13, pad=9)
            if row == len(CASES) - 1:
                last_lc_by_col.append((col, lc))
    for row, case in enumerate(CASES):
        pos = axes[row, 0].get_position()
        center_y = 0.5 * (pos.y0 + pos.y1)
        fig.text(
            0.085,
            center_y,
            rf"{case.alkalinity_mmol_per_kgw:g} mmol/kgw",
            ha="center",
            va="center",
            fontsize=13,
        )
    cbar_axes = []
    for col in range(3):
        pos = axes[-1, col].get_position()
        cbar_axes.append(fig.add_axes([pos.x0, 0.125, pos.width, 0.020]))
    for col, lc in last_lc_by_col:
        cbar = fig.colorbar(lc, cax=cbar_axes[col], orientation="horizontal")
        cbar.set_label(r"Aperture change ($\mu$m)", fontsize=12, labelpad=6)
        cbar.ax.xaxis.set_label_position("top")
        if col == 0:
            ticks = [0.0, 0.5 * g_vmax, g_vmax]
        elif col == 1:
            ticks = [-c_abs, -0.5 * c_abs, 0.0]
        else:
            ticks = [-t_abs, 0.0, t_abs]
        cbar.set_ticks(ticks)
        cbar.set_ticklabels([trim_decimal_label(value) for value in ticks])
        cbar.ax.tick_params(labelsize=10, length=3, width=0.8)
    fig.savefig(group_dir / "alkalinity_strength_dfn_distributions.png", dpi=300, facecolor="white")
    fig.savefig(group_dir / "alkalinity_strength_dfn_distributions.pdf", facecolor="white")
    plt.close(fig)


def bin_curve(x: np.ndarray, y: np.ndarray, bins: int = 80) -> tuple[np.ndarray, np.ndarray]:
    if x.size == 0:
        return x, y
    edges = np.linspace(float(np.nanmin(x)), float(np.nanmax(x)), bins + 1)
    centers = 0.5 * (edges[:-1] + edges[1:])
    out = np.full(bins, np.nan)
    for i in range(bins):
        mask = (x >= edges[i]) & (x < edges[i + 1] if i < bins - 1 else x <= edges[i + 1])
        if np.any(mask):
            out[i] = np.nansum(y[mask])
    return centers, out


def trim_tick_label(value: float, _pos: int | None = None) -> str:
    if abs(value) < 1.0e-15:
        return "0"
    text = f"{value:g}"
    return text.replace("-", "−")


def plot_distance_curves(group_dir: Path, case_dirs: dict[str, Path]) -> None:
    plt.rcParams.update(
        {
            "font.family": "serif",
            "mathtext.fontset": "stix",
            "axes.linewidth": 0.9,
            "xtick.direction": "out",
            "ytick.direction": "out",
        }
    )
    fig, axes = plt.subplots(1, len(CASES), figsize=(10.8, 3.35), sharey=True)
    global_y_max = 0.0
    for ax, case in zip(axes, CASES):
        item = case_plot_data(case_dirs[case.name])
        x = item["distance"] * 100.0
        curves = [
            ("Gypsum dissolution", np.abs(item["gypsum_diss"]) * 1.0e9, "#1b9e77"),
            ("Calcite precipitation", np.abs(item["calcite_precip"]) * 1.0e9, "#d95f02"),
            ("Total", np.abs(item["total"]) * 1.0e9, "#4c78a8"),
        ]
        for label, values, color in curves:
            bx, by = bin_curve(x, values)
            ax.plot(bx, by, label=label, color=color, lw=2.0)
            if by.size and np.any(np.isfinite(by)):
                global_y_max = max(global_y_max, float(np.nanmax(by)))
        ax.text(
            0.5,
            1.050,
            rf"{case.alkalinity_mmol_per_kgw:g} mmol/kgw",
            transform=ax.transAxes,
            ha="center",
            va="bottom",
            fontsize=14,
            clip_on=False,
        )
        ax.set_xlim(0.0, 10.0)
        ax.set_xticks([0, 2, 4, 6, 8, 10])
        ax.set_xlabel("x (cm)", fontsize=12)
        ax.grid(True, alpha=0.25)
        ax.tick_params(axis="both", labelsize=11, length=3, width=0.8)
        for spine in ax.spines.values():
            spine.set_linewidth(0.9)
        ax.xaxis.set_major_formatter(FuncFormatter(trim_tick_label))
        ax.yaxis.set_major_formatter(FuncFormatter(trim_tick_label))
        ax.margins(x=0.0, y=0.0)
    y_top = math.ceil((global_y_max * 1.05) / 0.1) * 0.1 if global_y_max > 0.0 else 1.0
    if y_top / 0.1 <= 80:
        y_ticks = np.arange(0.0, y_top + 0.05, 0.1)
    else:
        tick_step = 10.0 ** math.floor(math.log10(y_top))
        while y_top / tick_step < 4:
            tick_step /= 2.0
        while y_top / tick_step > 8:
            tick_step *= 2.0
        y_ticks = np.arange(0.0, y_top + 0.5 * tick_step, tick_step)
    for ax in axes:
        ax.set_ylim(0.0, y_top)
        ax.set_yticks(y_ticks)
    axes[0].set_ylabel(r"Absolute volume change (mm$^3$)", fontsize=12)
    axes[-1].legend(frameon=False, fontsize=10, loc="upper right")
    fig.subplots_adjust(left=0.075, right=0.990, bottom=0.200, top=0.800, wspace=0.110)
    fig.savefig(group_dir / "alkalinity_strength_mineral_volume_vs_distance.png", dpi=300, facecolor="white")
    fig.savefig(group_dir / "alkalinity_strength_mineral_volume_vs_distance.pdf", facecolor="white")
    plt.close(fig)


def write_index(group_dir: Path, case_dirs: dict[str, Path], fixed_area: float, fixed_dfn: Path) -> None:
    rows = []
    nb_override = os.environ.get("RST_ALK_CASE_NPART")
    nb_part = int(float(nb_override)) if nb_override else None
    for case in CASES:
        rows.append(
            {
                "case": case.name,
                "pH": case.ph,
                "alkalinity_mmol_per_kgw_as_HCO3": case.alkalinity_mmol_per_kgw,
                "nb_part_override": nb_part if nb_part is not None else "",
                "reaction_dt_s": REACTION_DT_OVERRIDE if REACTION_DT_OVERRIDE else "",
                "segmentation_n": SEGMENTATION_N,
                "case_dir": str(case_dirs[case.name]),
            }
        )
    with (group_dir / "run_index.csv").open("w", newline="", encoding="ascii") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    summary = [
        "# Alkalinity Strength Gypsum-Calcite Cases",
        "",
        f"- fixed DFN: `{fixed_dfn}`",
        f"- two-wall reactive area used for gypsum and calcite PHREEQC functions: `{fixed_area:.12e}` m2",
        f"- particle number override: `{nb_part if nb_part is not None else 'input simulation default'}`",
        f"- reaction/geometric update interval override: `{REACTION_DT_OVERRIDE if REACTION_DT_OVERRIDE else 'input simulation default'}` s",
        f"- segmentation number: `{SEGMENTATION_N}`",
        "- figures:",
        "  - `alkalinity_strength_dfn_distributions.png`",
        "  - `alkalinity_strength_mineral_volume_vs_distance.png`",
    ]
    (group_dir / "README.md").write_text("\n".join(summary) + "\n", encoding="ascii")


def load_common_inputs() -> tuple[Path, str, list[float], str, Path]:
    executable = Path(os.environ.get("RST_ALK_CASE_EXECUTABLE", str(DEFAULT_EXECUTABLE))).resolve()
    if not executable.exists():
        raise FileNotFoundError(f"Executable not found: {executable}")
    domain_name, sim_name, dfn_name = read_file_names(DEFAULT_FILE_NAMES)
    domain_name = os.environ.get("RST_ALK_CASE_DOMAIN_NAME", domain_name)
    sim_name = os.environ.get("RST_ALK_CASE_SIMULATION_NAME", sim_name)
    dfn_name = os.environ.get("RST_ALK_CASE_DFN_NAME", dfn_name)
    sim_path_override = os.environ.get("RST_ALK_CASE_SIMULATION_PATH")
    sim_path = Path(sim_path_override).resolve() if sim_path_override else REPO_ROOT / "Input" / "Simulation_files" / sim_name
    sim_values = read_simulation(sim_path)
    if REACTION_DT_OVERRIDE:
        sim_values[9] = float(REACTION_DT_OVERRIDE)
    group_dir = Path(os.environ.get("RST_ALK_CASE_OUTPUT_DIR", str(OUTPUT_ROOT))).resolve()
    group_dir.mkdir(parents=True, exist_ok=True)
    return executable, domain_name, sim_values, dfn_name, group_dir


def read_fixed_area(group_dir: Path) -> float:
    path = group_dir / "fixed_reactive_area_m2.txt"
    if not path.exists():
        raise FileNotFoundError(f"Fixed reactive area not found; run precheck first: {path}")
    return float(path.read_text(encoding="ascii").strip())


def select_parallel_case() -> AlkCase:
    case_name = os.environ.get("RST_ALK_CASE_NAME")
    if not case_name:
        task_id = os.environ.get("SLURM_ARRAY_TASK_ID")
        if task_id is not None:
            case_name = CASES[int(task_id)].name
    if not case_name:
        raise RuntimeError("Set RST_ALK_CASE_NAME or run as a Slurm array task")
    try:
        return CASE_BY_NAME[case_name]
    except KeyError as exc:
        allowed = ", ".join(case.name for case in CASES)
        raise ValueError(f"Unknown alkalinity case {case_name!r}; expected one of: {allowed}") from exc


def run_precheck_stage() -> int:
    executable, domain_name, sim_values, dfn_name, group_dir = load_common_inputs()
    fixed_dfn, fixed_area = create_fixed_dfn_from_precheck(group_dir, domain_name, sim_values, dfn_name, executable)
    print(f"[precheck done] fixed_dfn={fixed_dfn}")
    print(f"[precheck done] fixed_area_m2={fixed_area:.12e}")
    return 0


def run_case_stage() -> int:
    executable, domain_name, sim_values, _dfn_name, group_dir = load_common_inputs()
    case = select_parallel_case()
    fixed_dfn = group_dir / "fixed_dfn_from_precheck.txt"
    if not fixed_dfn.exists():
        raise FileNotFoundError(f"Fixed DFN not found; run precheck first: {fixed_dfn}")
    fixed_area = read_fixed_area(group_dir)
    print(f"[case start] {case.name}")
    chem_env = run_phreeqc_functions(group_dir, case, sim_values, fixed_area)
    case_dir = run_pt_case(group_dir, case, domain_name, sim_values, fixed_dfn, executable, chem_env)
    print(f"[case done] {case.name}: {case_dir}")
    return 0


def run_postprocess_stage() -> int:
    _executable, _domain_name, _sim_values, _dfn_name, group_dir = load_common_inputs()
    fixed_dfn = group_dir / "fixed_dfn_from_precheck.txt"
    fixed_area = read_fixed_area(group_dir)
    case_dirs = {case.name: group_dir / "cases" / case.name for case in CASES}
    for case in CASES:
        require_file = case_dirs[case.name] / "Output" / "DFN_aperture_delta.txt"
        if not require_file.exists():
            raise FileNotFoundError(f"Missing case output for {case.name}: {require_file}")
    plot_dfn_distributions(group_dir, case_dirs)
    plot_distance_curves(group_dir, case_dirs)
    write_index(group_dir, case_dirs, fixed_area, fixed_dfn)
    print(f"[postprocess done] group output: {group_dir}")
    return 0


def main() -> int:
    stage = os.environ.get("RST_ALK_PARALLEL_STAGE", "all").lower()
    if stage == "precheck":
        return run_precheck_stage()
    if stage == "case":
        return run_case_stage()
    if stage == "postprocess":
        return run_postprocess_stage()
    if stage != "all":
        raise ValueError("RST_ALK_PARALLEL_STAGE must be one of: all, precheck, case, postprocess")
    executable, domain_name, sim_values, dfn_name, group_dir = load_common_inputs()

    fixed_dfn, fixed_area = create_fixed_dfn_from_precheck(group_dir, domain_name, sim_values, dfn_name, executable)
    case_dirs: dict[str, Path] = {}
    for case in CASES:
        chem_env = run_phreeqc_functions(group_dir, case, sim_values, fixed_area)
        case_dirs[case.name] = run_pt_case(group_dir, case, domain_name, sim_values, fixed_dfn, executable, chem_env)
    plot_dfn_distributions(group_dir, case_dirs)
    plot_distance_curves(group_dir, case_dirs)
    write_index(group_dir, case_dirs, fixed_area, fixed_dfn)
    print(f"[done] group output: {group_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
