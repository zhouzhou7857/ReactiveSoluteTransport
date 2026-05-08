#!/usr/bin/env python3
"""Generate sensitivity-analysis plots for the calcite-gypsum co-scaling runs."""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

import numpy as np

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LogNorm, Normalize, SymLogNorm
from matplotlib.ticker import FormatStrFormatter, ScalarFormatter
from mpl_toolkits.axes_grid1 import make_axes_locatable


REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_RESPONSE_ROOT = REPO_ROOT / "Benchmark" / "calcite_gypsum_coscaling_formal_20260507_182342"
DEFAULT_PT_ROOT = DEFAULT_RESPONSE_ROOT / "PT_runs" / "results_PT_coscaling_formal_20260507_183857"

R_EPS = 1.0e-30
PLOT_DPI = 300
TITLE_SIZE = 20
LABEL_SIZE = 18
TICK_SIZE = 15
CBAR_LABEL_SIZE = 18
CBAR_TICK_SIZE = 15
LEGEND_SIZE = 14
AXIS_LINEWIDTH = 1.2
CBAR_SIZE = "4.2%"
CBAR_PAD = "3.5%"
VOLUME_TICK_SCALE_3D = 1.0e-5

plt.rcParams.update(
    {
        "font.family": "serif",
        "font.serif": ["Times New Roman", "Times", "DejaVu Serif"],
        "mathtext.fontset": "stix",
        "font.size": TICK_SIZE,
        "axes.titlesize": TITLE_SIZE,
        "axes.labelsize": LABEL_SIZE,
        "xtick.labelsize": TICK_SIZE,
        "ytick.labelsize": TICK_SIZE,
        "legend.fontsize": LEGEND_SIZE,
        "figure.titlesize": TITLE_SIZE + 2,
        "axes.linewidth": AXIS_LINEWIDTH,
        "xtick.major.width": AXIS_LINEWIDTH,
        "ytick.major.width": AXIS_LINEWIDTH,
        "xtick.major.size": 5.5,
        "ytick.major.size": 5.5,
        "savefig.dpi": PLOT_DPI,
    }
)

COLORS = {
    "calcite": "#1f77b4",
    "calcite_cmap": "viridis",
    "gypsum": "#ff7f0e",
    "gypsum_cmap": "viridis",
    "total": "#2ca02c",
    "total_cmap": "viridis",
    "precip_cmap": "viridis",
    "precip_cmap_r": "viridis_r",
    "aperture": "#5e3c99",
    "r": "#6a3d9a",
}


def style_axis(ax) -> None:
    ax.tick_params(axis="both", which="major", labelsize=TICK_SIZE, width=AXIS_LINEWIDTH, length=5.5)
    ax.tick_params(axis="both", which="minor", width=AXIS_LINEWIDTH * 0.8, length=3.5)
    for spine in ax.spines.values():
        spine.set_linewidth(AXIS_LINEWIDTH)
        spine.set_color("#b8b8b8")


def log_colorbar_ticks(norm, count: int = 5) -> Optional[np.ndarray]:
    if isinstance(norm, LogNorm) and norm.vmin is not None and norm.vmax is not None and norm.vmin > 0 and norm.vmax > norm.vmin:
        min_exp = int(math.floor(math.log10(norm.vmin)))
        max_exp = int(math.ceil(math.log10(norm.vmax)))
        exponents = np.arange(min_exp, max_exp + 1)
        if exponents.size > 8:
            step = int(math.ceil(exponents.size / 8.0))
            exponents = exponents[::step]
            if exponents[-1] != max_exp:
                exponents = np.append(exponents, max_exp)
        return np.power(10.0, exponents)
    return None


def format_log_tick(value: float) -> str:
    exponent = int(round(math.log10(value)))
    return rf"$10^{{{exponent}}}$"


def apply_log_colorbar_ticks(cb, norm, count: int = 5) -> None:
    ticks = log_colorbar_ticks(norm, count=count)
    if ticks is None:
        return
    cb.set_ticks(ticks)
    cb.ax.set_yticklabels([format_log_tick(tick) for tick in ticks])


def add_paper_colorbar(fig, ax, mappable, label: str, *, fixed_log_ticks: bool = False):
    divider = make_axes_locatable(ax)
    cax = divider.append_axes("right", size=CBAR_SIZE, pad=CBAR_PAD)
    cb = fig.colorbar(mappable, cax=cax)
    cb.set_label(label, fontsize=CBAR_LABEL_SIZE)
    if fixed_log_ticks:
        apply_log_colorbar_ticks(cb, getattr(mappable, "norm", None))
    cb.ax.tick_params(labelsize=CBAR_TICK_SIZE, width=AXIS_LINEWIDTH, length=5.5)
    cb.outline.set_linewidth(AXIS_LINEWIDTH)
    return cb


def style_colorbar(cb) -> None:
    cb.ax.tick_params(labelsize=CBAR_TICK_SIZE, width=AXIS_LINEWIDTH, length=5.5)
    cb.outline.set_linewidth(AXIS_LINEWIDTH)


def save_figure(fig, path: Path, *, tight: bool = True) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if tight:
        fig.tight_layout()
    fig.savefig(path, dpi=PLOT_DPI, bbox_inches="tight")


def segments_to_plot_cm(segments: np.ndarray) -> np.ndarray:
    coords = np.asarray(segments, dtype=float).copy()
    finite_x = coords[:, [0, 2]][np.isfinite(coords[:, [0, 2]])]
    finite_y = coords[:, [1, 3]][np.isfinite(coords[:, [1, 3]])]
    x0 = float(np.nanmin(finite_x)) if finite_x.size else 0.0
    y0 = float(np.nanmin(finite_y)) if finite_y.size else 0.0
    coords[:, [0, 2]] = (coords[:, [0, 2]] - x0) * 100.0
    coords[:, [1, 3]] = (coords[:, [1, 3]] - y0) * 100.0
    return coords


def style_dfn_cm_axis(ax) -> None:
    ax.set_xlim(0.0, 10.0)
    ax.set_ylim(0.0, 10.0)
    ax.set_xticks([0.0, 5.0, 10.0])
    ax.set_yticks([0.0, 5.0, 10.0])
    ax.set_xlabel("x [cm]")
    ax.set_ylabel("y [cm]")
    style_axis(ax)


def sci_tick_label(value: float) -> str:
    return f"{value:.0e}"


def power10_tick_label(exponent: float) -> str:
    return rf"$10^{{{int(round(exponent))}}}$"


def offset_sci_formatter() -> ScalarFormatter:
    formatter = ScalarFormatter(useMathText=False)
    formatter.set_scientific(True)
    formatter.set_powerlimits((0, 0))
    return formatter


def scaled_volume_ticks(z_max: float) -> Tuple[np.ndarray, List[str]]:
    upper_unit = max(1, int(math.ceil(z_max / VOLUME_TICK_SCALE_3D)))
    step = max(1, int(math.ceil(upper_unit / 5.0)))
    units = np.arange(0, upper_unit + step, step, dtype=float)
    return units * VOLUME_TICK_SCALE_3D, [f"{int(unit)}" for unit in units]


def read_csv_dicts(path: Path) -> List[Dict[str, str]]:
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def read_response_surface(path: Path) -> List[Dict[str, float]]:
    rows = []
    for row in read_csv_dicts(path):
        rows.append({key: float(value) for key, value in row.items()})
    rows.sort(key=lambda r: r["R"])
    return rows


def read_numeric(path: Path) -> np.ndarray:
    rows = []
    for line in path.read_text(errors="ignore").splitlines():
        parts = line.replace(",", " ").split()
        if not parts:
            continue
        try:
            rows.append([float(p) for p in parts])
        except ValueError:
            continue
    if not rows:
        return np.empty((0, 0))
    width = max(len(r) for r in rows)
    return np.asarray([r + [np.nan] * (width - len(r)) for r in rows], dtype=float)


def read_table_float(path: Path) -> Dict[str, np.ndarray]:
    rows = read_csv_dicts(path)
    if not rows:
        return {}
    keys = list(rows[0].keys())
    result = {}
    for key in keys:
        values = []
        for row in rows:
            try:
                values.append(float(row[key]))
            except (TypeError, ValueError, KeyError):
                values.append(np.nan)
        result[key] = np.asarray(values, dtype=float)
    return result


def case_dirs(pt_root: Path) -> List[Tuple[float, Path]]:
    result = []
    for path in sorted(pt_root.glob("R_*")):
        if not path.is_dir():
            continue
        try:
            r_value = float(path.name.split("_", 1)[1])
        except (IndexError, ValueError):
            continue
        if (path / "segment_summary.csv").exists():
            result.append((r_value, path))
    return result


def load_segments(case_dir: Path) -> Dict[str, np.ndarray]:
    dfn = read_numeric(case_dir / "Output" / "DFN_aperture_delta.txt")
    seg_rows = read_csv_dicts(case_dir / "segment_summary.csv")
    if dfn.size == 0 or not seg_rows:
        raise RuntimeError(f"Missing segment data in {case_dir}")

    n = min(len(seg_rows), dfn.shape[0])
    dfn = dfn[:n, :]
    data = {
        "segments": np.stack([dfn[:, 0], dfn[:, 1], dfn[:, 2], dfn[:, 3]], axis=1),
        "xmid": 0.5 * (dfn[:, 0] + dfn[:, 2]),
        "ymid": 0.5 * (dfn[:, 1] + dfn[:, 3]),
        "final_aperture": dfn[:, 4],
        "aperture_change": dfn[:, 6],
        "initial_aperture": dfn[:, 4] - dfn[:, 6],
        "calcite": np.array([float(r["calcite_volume_change_m3"]) for r in seg_rows[:n]]),
        "gypsum": np.array([float(r["gypsum_volume_change_m3"]) for r in seg_rows[:n]]),
        "total": np.array([float(r["total_mineral_volume_change_m3"]) for r in seg_rows[:n]]),
        "length": np.array([float(r["segment_length_m"]) for r in seg_rows[:n]]),
    }
    denom = np.abs(data["calcite"]) + np.abs(data["gypsum"])
    data["calcite_fraction"] = np.divide(np.abs(data["calcite"]), denom, out=np.zeros_like(denom), where=denom > 0)
    data["gypsum_fraction"] = np.divide(np.abs(data["gypsum"]), denom, out=np.zeros_like(denom), where=denom > 0)
    return data


def signed_values(values: np.ndarray) -> np.ndarray:
    return values.copy()


def precip_magnitude(values: np.ndarray) -> np.ndarray:
    return np.maximum(-values, 0.0)


def segment_plot(
    path: Path,
    segments: np.ndarray,
    values: np.ndarray,
    title: str,
    cbar_label: str,
    cmap: str = "viridis",
    log: bool = False,
    signed: bool = False,
    linewidth: float = 2.2,
    norm=None,
) -> None:
    fig, ax = plt.subplots(figsize=(7.7, 6.1))
    plot_segments = segments_to_plot_cm(segments)
    segs = plot_segments.reshape((-1, 2, 2))
    finite = np.isfinite(values)
    vals = values[finite]
    segs = segs[finite]
    if vals.size == 0:
        vals = np.zeros(1)
    if norm is not None:
        pass
    elif log:
        positive = vals[vals > 0]
        if positive.size:
            norm = LogNorm(vmin=max(float(np.nanmin(positive)), 1e-18), vmax=float(np.nanmax(positive)))
        else:
            norm = Normalize(vmin=0.0, vmax=1.0)
    elif signed:
        vmax = float(np.nanmax(np.abs(vals))) if vals.size else 1.0
        norm = SymLogNorm(linthresh=max(vmax * 1e-4, 1e-18), vmin=-vmax, vmax=vmax)
    else:
        vmin = float(np.nanmin(vals)) if vals.size else 0.0
        vmax = float(np.nanmax(vals)) if vals.size else 1.0
        if abs(vmax - vmin) < 1e-30:
            vmax = vmin + 1.0
        norm = Normalize(vmin=vmin, vmax=vmax)
    lc = LineCollection(segs, cmap=cmap, norm=norm, linewidths=linewidth, capstyle="round")
    lc.set_array(vals)
    ax.add_collection(lc)
    ax.set_aspect("equal", adjustable="box")
    ax.set_title(title)
    style_dfn_cm_axis(ax)
    add_paper_colorbar(fig, ax, lc, cbar_label, fixed_log_ticks=log or isinstance(norm, LogNorm))
    save_figure(fig, path)
    plt.close(fig)


def interpolate_param(rows: List[Dict[str, float]], mineral: str, param: str, r_value: float) -> float:
    r_values = np.array([r["R"] for r in rows])
    x_values = np.log(np.maximum(r_values, R_EPS))
    x = math.log(max(min(max(r_value, r_values[0]), r_values[-1]), R_EPS))
    key = f"{mineral}_{param}"
    vals = np.array([r[key] for r in rows])
    if param == "w":
        return float(np.clip(np.interp(x, x_values, vals), 0.0, 1.0))
    if param == "Pinf":
        mags = np.maximum(np.abs(vals), R_EPS)
        signs = np.sign(vals)
        sign = float(np.interp(x, x_values, signs))
        sign = -1.0 if sign < 0 else 1.0
        mag = math.exp(float(np.interp(x, x_values, np.log(mags))))
        return sign * mag
    mags = np.maximum(vals, R_EPS)
    return math.exp(float(np.interp(x, x_values, np.log(mags))))


def rational_law(t: np.ndarray, pinf: float, w: float, a10: float, a2: float) -> np.ndarray:
    return pinf * (1.0 - w * np.power(1.0 + a10 * t, -1.0 / 9.0) - (1.0 - w) * np.power(1.0 + a2 * t, -1.0))


def response_surface_grid(rows: List[Dict[str, float]], mineral: str, r_grid: np.ndarray, t_grid: np.ndarray) -> np.ndarray:
    out = np.zeros((len(r_grid), len(t_grid)))
    for i, r_value in enumerate(r_grid):
        pinf = interpolate_param(rows, mineral, "Pinf", float(r_value))
        w = interpolate_param(rows, mineral, "w", float(r_value))
        a10 = interpolate_param(rows, mineral, "a10", float(r_value))
        a2 = interpolate_param(rows, mineral, "a2", float(r_value))
        out[i, :] = rational_law(t_grid, pinf, w, a10, a2)
    return out


def heatmap(path: Path, r_grid: np.ndarray, t_grid: np.ndarray, z: np.ndarray, title: str, label: str, cmap: str) -> None:
    fig, ax = plt.subplots(figsize=(8.2, 5.8))
    x = np.log10(np.maximum(t_grid, 1.0))
    y = np.log10(r_grid)
    mesh = ax.pcolormesh(x, y, z, shading="auto", cmap=cmap)
    ax.set_xlabel("log10(time s)")
    ax.set_ylabel("log10(R)")
    ax.set_title(title)
    style_axis(ax)
    add_paper_colorbar(fig, ax, mesh, label)
    save_figure(fig, path)
    plt.close(fig)


def contour(path: Path, r_grid: np.ndarray, t_grid: np.ndarray, z: np.ndarray, title: str, label: str, cmap: str) -> None:
    fig, ax = plt.subplots(figsize=(8.2, 5.8))
    x = np.log10(np.maximum(t_grid, 1.0))
    y = np.log10(r_grid)
    levels = 24
    cs = ax.contourf(x, y, z, levels=levels, cmap=cmap)
    ax.contour(x, y, z, levels=10, colors="k", linewidths=0.25, alpha=0.45)
    ax.set_xlabel("log10(time s)")
    ax.set_ylabel("log10(R)")
    ax.set_title(title)
    style_axis(ax)
    add_paper_colorbar(fig, ax, cs, label)
    save_figure(fig, path)
    plt.close(fig)


def log_norm_from_arrays(arrays: Iterable[np.ndarray]) -> LogNorm:
    positive_parts = [np.asarray(values)[np.asarray(values) > 0] for values in arrays]
    positive = np.concatenate([part for part in positive_parts if part.size]) if any(part.size for part in positive_parts) else np.array([])
    if positive.size == 0:
        return LogNorm(vmin=1.0e-18, vmax=1.0)
    vmin = 10.0 ** math.floor(math.log10(max(float(np.nanmin(positive)), 1.0e-18)))
    vmax = 10.0 ** math.ceil(math.log10(float(np.nanmax(positive))))
    return LogNorm(vmin=vmin, vmax=vmax)


def compute_2d_precipitation_norms(cases: List[Tuple[float, Path]]) -> Dict[str, LogNorm]:
    calcite_values = []
    gypsum_values = []
    total_values = []
    for _, case_dir in cases:
        data = load_segments(case_dir)
        calcite_values.append(precip_magnitude(data["calcite"]))
        gypsum_values.append(precip_magnitude(data["gypsum"]))
        total_values.append(precip_magnitude(data["total"]))
    mineral_norm = log_norm_from_arrays(calcite_values + gypsum_values)
    total_norm = log_norm_from_arrays(total_values)
    return {
        "calcite": mineral_norm,
        "gypsum": mineral_norm,
        "total": total_norm,
    }


def write_2d_colorbar_ranges(outdir: Path, norms: Dict[str, LogNorm]) -> None:
    rows = [
        {"map_group": "calcite_and_gypsum_shared", "vmin_m3": norms["calcite"].vmin, "vmax_m3": norms["calcite"].vmax},
        {"map_group": "total", "vmin_m3": norms["total"].vmin, "vmax_m3": norms["total"].vmax},
    ]
    with (outdir / "2D_DFN_precipitation_colorbar_ranges.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def plot_case_2d_maps(case_dir: Path, r_value: float, outdir: Path, precip_norms: Optional[Dict[str, LogNorm]] = None) -> None:
    data = load_segments(case_dir)
    label = f"R={r_value:g}"
    precip_norms = precip_norms or {}
    segment_plot(
        outdir / f"{case_dir.name}_2D_DFN_calcite_precipitation.png",
        data["segments"],
        precip_magnitude(data["calcite"]),
        f"Calcite precipitation, {label}",
        "|dV_calcite| (m3)",
        cmap=COLORS["calcite_cmap"],
        log=True,
        norm=precip_norms.get("calcite"),
    )
    segment_plot(
        outdir / f"{case_dir.name}_2D_DFN_gypsum_precipitation.png",
        data["segments"],
        precip_magnitude(data["gypsum"]),
        f"Gypsum precipitation, {label}",
        "|dV_gypsum| (m3)",
        cmap=COLORS["gypsum_cmap"],
        log=True,
        norm=precip_norms.get("gypsum"),
    )
    segment_plot(
        outdir / f"{case_dir.name}_2D_DFN_total_precipitation.png",
        data["segments"],
        precip_magnitude(data["total"]),
        f"Total precipitation, {label}",
        "|dV_total| (m3)",
        cmap=COLORS["total_cmap"],
        log=True,
        norm=precip_norms.get("total"),
    )
    segment_plot(
        outdir / f"{case_dir.name}_2D_DFN_calcite_fraction.png",
        data["segments"],
        data["calcite_fraction"],
        f"Calcite fraction, {label}",
        "|calcite| / (|calcite| + |gypsum|)",
        cmap="plasma",
    )
    segment_plot(
        outdir / f"{case_dir.name}_2D_DFN_aperture_change.png",
        data["segments"],
        data["aperture_change"],
        f"Aperture change, {label}",
        "db (m)",
        cmap="coolwarm",
        signed=True,
    )
    segment_plot(
        outdir / f"{case_dir.name}_2D_DFN_final_aperture.png",
        data["segments"],
        data["final_aperture"],
        f"Final aperture, {label}",
        "final aperture (m)",
        cmap="viridis",
    )


def plot_grid_maps(cases: List[Tuple[float, Path]], outdir: Path, component: str, title: str, label: str, cmap: str, norm=None) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(11.6, 10.2), constrained_layout=False)
    fig.subplots_adjust(left=0.075, right=0.82, top=0.88, bottom=0.08, wspace=0.28, hspace=0.34)
    axes = axes.ravel()
    all_values = []
    loaded = []
    for r_value, case_dir in cases:
        data = load_segments(case_dir)
        values = precip_magnitude(data[component]) if component in ("calcite", "gypsum", "total") else data[component]
        loaded.append((r_value, data, values))
        all_values.append(values)
    concat = np.concatenate(all_values)
    if norm is None:
        positive = concat[concat > 0]
        norm = LogNorm(vmin=max(float(np.min(positive)), 1e-18), vmax=float(np.max(positive))) if positive.size else Normalize(0, 1)
    for ax, (r_value, data, values) in zip(axes, loaded):
        segs = segments_to_plot_cm(data["segments"]).reshape((-1, 2, 2))
        lc = LineCollection(segs, cmap=cmap, norm=norm, linewidths=1.6, capstyle="round")
        lc.set_array(values)
        ax.add_collection(lc)
        ax.set_aspect("equal", adjustable="box")
        ax.set_title(f"R={r_value:g}")
        style_dfn_cm_axis(ax)
    fig.canvas.draw()
    positions = [ax.get_position() for ax in axes]
    image_height = positions[0].height
    y_center = (min(pos.y0 for pos in positions) + max(pos.y1 for pos in positions)) / 2.0
    x_right = max(pos.x1 for pos in positions)
    cax = fig.add_axes([x_right + 0.025, y_center - image_height / 2.0, 0.025, image_height])
    cb = fig.colorbar(axes[0].collections[0], cax=cax)
    cb.set_label(label, fontsize=CBAR_LABEL_SIZE)
    apply_log_colorbar_ticks(cb, norm)
    style_colorbar(cb)
    fig.suptitle(title)
    fig.savefig(outdir / f"comparison_2D_DFN_{component}_precipitation_grid.png", dpi=PLOT_DPI, bbox_inches="tight")
    plt.close(fig)


def plot_summary(pt_root: Path, outdir: Path) -> None:
    rows = read_csv_dicts(pt_root / "case_summary.csv")
    r = np.array([float(row["R"]) for row in rows])
    calcite = np.array([float(row["calcite_total_m3"]) for row in rows])
    gypsum = np.array([float(row["gypsum_total_m3"]) for row in rows])
    total = np.array([float(row["mineral_total_m3"]) for row in rows])
    min_ap = np.array([float(row["min_aperture_final_m"]) for row in rows])
    mean_reduction = np.array([float(row["mean_aperture_reduction_m"]) for row in rows])
    frac = np.abs(calcite) / (np.abs(calcite) + np.abs(gypsum))

    fig, ax = plt.subplots(figsize=(7.4, 5.4))
    ax.semilogx(r, -calcite, "o-", color=COLORS["calcite"], label="calcite")
    ax.semilogx(r, -gypsum, "s-", color=COLORS["gypsum"], label="gypsum")
    ax.semilogx(r, -total, "^-", color=COLORS["total"], label="total")
    ax.set_xlabel("initial R")
    ax.set_ylabel("precipitated volume (m3)")
    ax.set_title("Mineral precipitation sensitivity to initial R")
    ax.legend()
    style_axis(ax)
    save_figure(fig, outdir / "sensitivity_total_precipitation_by_component_vs_R.png")
    plt.close(fig)

    fig, ax1 = plt.subplots(figsize=(7.4, 5.4))
    ax1.semilogx(r, frac, "o-", color="tab:red")
    ax1.set_xlabel("initial R")
    ax1.set_ylabel("calcite fraction")
    ax1.set_ylim(0, 1)
    ax2 = ax1.twinx()
    ax2.semilogx(r, min_ap, "s--", color="tab:blue")
    ax2.set_ylabel("final minimum aperture (m)")
    ax1.set_title("Component competition and aperture sensitivity")
    style_axis(ax1)
    style_axis(ax2)
    save_figure(fig, outdir / "sensitivity_calcite_fraction_and_min_aperture_vs_R.png")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7.4, 5.4))
    ax.semilogx(r, mean_reduction, "o-", color="tab:purple")
    ax.set_xlabel("initial R")
    ax.set_ylabel("mean aperture reduction (m)")
    ax.set_title("Mean aperture reduction vs initial R")
    style_axis(ax)
    save_figure(fig, outdir / "sensitivity_mean_aperture_reduction_vs_R.png")
    plt.close(fig)


def plot_response_surfaces(response_csv: Path, outdir: Path) -> None:
    rows = read_response_surface(response_csv)
    r_min = rows[0]["R"]
    r_max = rows[-1]["R"]
    r_grid = np.logspace(math.log10(r_min), math.log10(r_max), 160)
    t_grid = np.logspace(0.0, 7.0, 220)
    calcite = response_surface_grid(rows, "calcite", r_grid, t_grid)
    gypsum = response_surface_grid(rows, "gypsum", r_grid, t_grid)
    total = calcite + gypsum
    denom = np.abs(calcite) + np.abs(gypsum)
    calcite_fraction = np.divide(np.abs(calcite), denom, out=np.zeros_like(denom), where=denom > 0)

    heatmap(outdir / "R_interpolation_plane_calcite_F_heatmap.png", r_grid, t_grid, calcite, "Interpolated F_calcite(t,R)", "F_calcite (m3)", COLORS["precip_cmap_r"])
    heatmap(outdir / "R_interpolation_plane_gypsum_F_heatmap.png", r_grid, t_grid, gypsum, "Interpolated F_gypsum(t,R)", "F_gypsum (m3)", COLORS["precip_cmap_r"])
    heatmap(outdir / "R_interpolation_plane_total_F_heatmap.png", r_grid, t_grid, total, "Interpolated total F(t,R)", "F_total (m3)", COLORS["precip_cmap_r"])
    heatmap(outdir / "R_interpolation_plane_calcite_fraction_heatmap.png", r_grid, t_grid, calcite_fraction, "Interpolated calcite fraction plane", "calcite fraction", "plasma")
    contour(outdir / "R_interpolation_plane_calcite_F_contour.png", r_grid, t_grid, calcite, "Contour plane of F_calcite(t,R)", "F_calcite (m3)", COLORS["precip_cmap_r"])
    contour(outdir / "R_interpolation_plane_gypsum_F_contour.png", r_grid, t_grid, gypsum, "Contour plane of F_gypsum(t,R)", "F_gypsum (m3)", COLORS["precip_cmap_r"])

    param_rows = []
    for r_value in r_grid:
        param_rows.append(
            {
                "R": r_value,
                "calcite_Pinf": interpolate_param(rows, "calcite", "Pinf", float(r_value)),
                "gypsum_Pinf": interpolate_param(rows, "gypsum", "Pinf", float(r_value)),
                "calcite_a10": interpolate_param(rows, "calcite", "a10", float(r_value)),
                "calcite_a2": interpolate_param(rows, "calcite", "a2", float(r_value)),
                "gypsum_a10": interpolate_param(rows, "gypsum", "a10", float(r_value)),
                "gypsum_a2": interpolate_param(rows, "gypsum", "a2", float(r_value)),
            }
        )
    with (outdir / "R_interpolated_parameter_plane_samples.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(param_rows[0].keys()))
        writer.writeheader()
        writer.writerows(param_rows)


def load_raw_curves(response_root: Path) -> Dict[float, Dict[str, np.ndarray]]:
    curves = {}
    for path in sorted((response_root / "phreeqc").glob("R_*/*_extracted_volume_curves.csv")):
        try:
            r_value = float(path.parent.name.split("_", 1)[1])
        except (IndexError, ValueError):
            continue
        table = read_table_float(path)
        if table:
            curves[r_value] = table
    return curves


def project_3d(log_t: np.ndarray, log_r: np.ndarray, z_scaled: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    # Manual oblique projection fallback used only if mplot3d is unavailable.
    u = log_t - 0.72 * log_r
    v = z_scaled + 0.38 * log_r
    return u, v


def pseudo_3d_surface_with_raw_curves(
    path: Path,
    r_grid: np.ndarray,
    t_grid: np.ndarray,
    z: np.ndarray,
    raw_curves: Dict[float, Dict[str, np.ndarray]],
    mineral: str,
    title: str,
    color: str,
) -> None:
    fig, ax = plt.subplots(figsize=(9.3, 7.0))
    log_t_grid = np.log10(np.maximum(t_grid, 1.0))
    log_r_grid = np.log10(r_grid)
    z_plot = -z
    z_max = float(np.nanmax(z_plot)) if np.isfinite(z_plot).any() else 1.0
    if z_max <= 0:
        z_max = 1.0
    z_scaled = z_plot / z_max * 2.4

    # Light surface wireframe: fitted response surface from interpolated R.
    for idx in np.linspace(0, len(r_grid) - 1, 18, dtype=int):
        x = log_t_grid
        y = np.full_like(x, log_r_grid[idx])
        u, v = project_3d(x, y, z_scaled[idx, :])
        ax.plot(u, v, color=color, alpha=0.22, linewidth=0.8)
    for jdx in np.linspace(0, len(t_grid) - 1, 18, dtype=int):
        x = np.full_like(log_r_grid, log_t_grid[jdx])
        y = log_r_grid
        u, v = project_3d(x, y, z_scaled[:, jdx])
        ax.plot(u, v, color=color, alpha=0.16, linewidth=0.6)

    # Dashed PHREEQC curves at tabulated R values.
    raw_key = {"calcite": "F_calcite_m3", "gypsum": "F_gypsum_m3", "total": None}[mineral]
    for r_value, table in sorted(raw_curves.items()):
        time = table.get("Time_s")
        if time is None:
            continue
        if raw_key is None:
            f_calc = table.get("F_calcite_m3")
            f_gyp = table.get("F_gypsum_m3")
            if f_calc is None or f_gyp is None:
                continue
            values = f_calc + f_gyp
        else:
            values = table.get(raw_key)
            if values is None:
                continue
        mask = np.isfinite(time) & np.isfinite(values) & (time >= 1.0)
        if not np.any(mask):
            continue
        x = np.log10(np.maximum(time[mask], 1.0))
        y = np.full_like(x, math.log10(r_value))
        z_line = -values[mask] / z_max * 2.4
        u, v = project_3d(x, y, z_line)
        ax.plot(u, v, "--", color=color, alpha=0.85, linewidth=1.45)

    # Projected axis guides.
    for rtick in [r_grid[0], math.sqrt(r_grid[0] * r_grid[-1]), r_grid[-1]]:
        y = math.log10(rtick)
        u0, v0 = project_3d(np.array([log_t_grid[0]]), np.array([y]), np.array([0.0]))
        ax.text(u0[0] - 0.1, v0[0], f"R={rtick:g}", fontsize=TICK_SIZE - 3, ha="right")
    for ttick in [1.0, 1e3, 1e5, 1e7]:
        x = math.log10(ttick)
        u0, v0 = project_3d(np.array([x]), np.array([log_r_grid[0]]), np.array([0.0]))
        ax.text(u0[0], v0[0] - 0.16, f"{ttick:.0e}s", fontsize=TICK_SIZE - 3, ha="center")

    ax.set_title(title)
    ax.set_xlabel("projected log10(time) axis")
    ax.set_ylabel("projected precipitation volume and log10(R)")
    ax.text(0.02, 0.98, "solid mesh: interpolated surface\n dashed curves: PHREEQC tabulated R", transform=ax.transAxes, va="top", fontsize=TICK_SIZE - 2)
    ax.grid(alpha=0.15)
    style_axis(ax)
    save_figure(fig, path)
    plt.close(fig)


def true_3d_surface_with_raw_curves(
    path: Path,
    r_grid: np.ndarray,
    t_grid: np.ndarray,
    z: np.ndarray,
    raw_curves: Dict[float, Dict[str, np.ndarray]],
    mineral: str,
    title: str,
) -> None:
    from mpl_toolkits.mplot3d import Axes3D  # noqa: F401

    log_t_grid = np.log10(np.maximum(t_grid, 1.0))
    log_r_grid = np.log10(r_grid)
    x_grid, y_grid = np.meshgrid(log_t_grid, log_r_grid)
    z_plot = -z
    z_max = float(np.nanmax(z_plot)) if np.isfinite(z_plot).any() else 1.0
    if z_max <= 0:
        z_max = 1.0
    z_norm = Normalize(vmin=0.0, vmax=z_max)

    fig = plt.figure(figsize=(9.5, 7.2))
    ax = fig.add_subplot(111, projection="3d")
    surface = ax.plot_surface(
        x_grid,
        y_grid,
        z_plot,
        cmap=COLORS["precip_cmap"],
        norm=z_norm,
        linewidth=0,
        antialiased=True,
        alpha=0.82,
        rstride=2,
        cstride=2,
    )

    raw_key = {"calcite": "F_calcite_m3", "gypsum": "F_gypsum_m3", "total": None}[mineral]
    for r_value, table in sorted(raw_curves.items()):
        time = table.get("Time_s")
        if time is None:
            continue
        if raw_key is None:
            f_calc = table.get("F_calcite_m3")
            f_gyp = table.get("F_gypsum_m3")
            if f_calc is None or f_gyp is None:
                continue
            values = f_calc + f_gyp
        else:
            values = table.get(raw_key)
            if values is None:
                continue
        mask = np.isfinite(time) & np.isfinite(values) & (time >= 1.0)
        if not np.any(mask):
            continue
        ax.plot(
            np.log10(np.maximum(time[mask], 1.0)),
            np.full(np.count_nonzero(mask), math.log10(r_value)),
            -values[mask],
            linestyle="--",
            color="black",
            linewidth=1.25,
            alpha=0.82,
        )

    ax.set_title(title, fontsize=TITLE_SIZE - 2, pad=14)
    time_ticks = np.arange(0.0, 8.0, 1.0)
    r_tick_exponents = np.array([-2.0, -1.0, 0.0])
    ax.set_xticks(time_ticks)
    ax.set_xticklabels([power10_tick_label(tick) for tick in time_ticks], fontsize=TICK_SIZE - 1)
    ax.set_yticks(r_tick_exponents)
    ax.set_yticklabels([power10_tick_label(tick) for tick in r_tick_exponents], fontsize=TICK_SIZE - 1)
    ax.set_xlabel("Time (s)", fontsize=LABEL_SIZE - 2, labelpad=8)
    ax.set_ylabel("R", fontsize=LABEL_SIZE - 2, labelpad=9)
    ax.set_zlabel("")
    ax.tick_params(axis="both", which="major", labelsize=TICK_SIZE - 1, width=AXIS_LINEWIDTH, length=4.5)
    ax.tick_params(axis="z", which="major", labelsize=TICK_SIZE - 1, width=AXIS_LINEWIDTH, length=4.5)
    ax.set_zlim(0.0, z_max * 1.05)
    z_ticks, z_tick_labels = scaled_volume_ticks(z_max)
    ax.set_zticks(z_ticks)
    ax.set_zticklabels(z_tick_labels, fontsize=TICK_SIZE - 1)
    ax.set_box_aspect((1.45, 1.05, 0.72))
    ax.view_init(elev=28, azim=-134)
    ax.text2D(
        0.03,
        0.96,
        "surface: log(R)-interpolated response\nblack dashed: PHREEQC curves at tabulated R",
        transform=ax.transAxes,
        fontsize=TICK_SIZE - 3,
        va="top",
    )
    ax.text2D(-0.015, 0.665, "1e-5", transform=ax.transAxes, fontsize=TICK_SIZE - 1, ha="left", va="bottom")
    surface.set_clim(0.0, z_max)
    cbar_ticks, cbar_tick_labels = scaled_volume_ticks(z_max)
    colorbar = fig.colorbar(surface, ax=ax, shrink=0.74, pad=0.08, fraction=0.035, aspect=30, ticks=cbar_ticks)
    colorbar.set_label("precip. volume, -F (m3)", fontsize=CBAR_LABEL_SIZE - 2)
    colorbar.ax.set_yticklabels(cbar_tick_labels)
    colorbar.ax.text(0.5, 1.015, "1e-5", transform=colorbar.ax.transAxes, fontsize=CBAR_TICK_SIZE - 2, ha="center", va="bottom")
    style_colorbar(colorbar)
    colorbar.ax.tick_params(labelsize=CBAR_TICK_SIZE, width=AXIS_LINEWIDTH, length=4.5)
    fig.subplots_adjust(left=0.10, right=0.84, top=0.88, bottom=0.04)
    save_figure(fig, path, tight=False)
    plt.close(fig)


def plot_response_surface_3d(response_root: Path, response_csv: Path, outdir: Path) -> None:
    rows = read_response_surface(response_csv)
    r_grid = np.logspace(math.log10(rows[0]["R"]), math.log10(rows[-1]["R"]), 100)
    t_grid = np.logspace(0.0, 7.0, 160)
    calcite = response_surface_grid(rows, "calcite", r_grid, t_grid)
    gypsum = response_surface_grid(rows, "gypsum", r_grid, t_grid)
    total = calcite + gypsum
    raw_curves = load_raw_curves(response_root)
    surfaces = [
        ("calcite", calcite, "3D F_calcite(t,R)", COLORS["calcite"]),
        ("gypsum", gypsum, "3D F_gypsum(t,R)", COLORS["gypsum"]),
        ("total", total, "3D F_total(t,R)", COLORS["total"]),
    ]
    for mineral, values, title, fallback_color in surfaces:
        path = outdir / f"R_interpolation_plane_3D_{mineral}_with_PHREEQC_dashed.png"
        try:
            true_3d_surface_with_raw_curves(path, r_grid, t_grid, values, raw_curves, mineral, title)
        except Exception as exc:
            print(f"WARNING: mplot3d failed for {mineral} surface ({exc}); using projected fallback.")
            pseudo_3d_surface_with_raw_curves(
                path,
                r_grid,
                t_grid,
                values,
                raw_curves,
                mineral,
                title.replace("3D ", "3D projected "),
                fallback_color,
            )


def aggregate_particle_r_by_mesh(case_dir: Path, n_segments: int) -> Tuple[np.ndarray, np.ndarray]:
    table = read_table_float(case_dir / "Output" / "particle_chemistry_state_snapshots.csv")
    mesh = table.get("mesh_index")
    r_values = table.get("chemistry_R")
    volume = table.get("representative_volume_m3")
    if mesh is None or r_values is None:
        return np.full(n_segments, np.nan), np.zeros(n_segments)
    if volume is None:
        volume = np.ones_like(r_values)
    weighted_sum = np.zeros(n_segments)
    weight = np.zeros(n_segments)
    for m, r, v in zip(mesh, r_values, volume):
        idx = int(m)
        if 0 <= idx < n_segments and np.isfinite(r) and np.isfinite(v):
            weighted_sum[idx] += r * max(v, 0.0)
            weight[idx] += max(v, 0.0)
    mean_r = np.divide(weighted_sum, weight, out=np.full(n_segments, np.nan), where=weight > 0)
    return mean_r, weight


def plot_dynamic_r(cases: List[Tuple[float, Path]], outdir: Path) -> None:
    stats_rows = []
    fig, ax = plt.subplots(figsize=(7.4, 5.2))
    fig2, ax2 = plt.subplots(figsize=(7.4, 5.2))
    for r0, case_dir in cases:
        table = read_table_float(case_dir / "Output" / "particle_chemistry_state_snapshots.csv")
        r_final = table.get("chemistry_R")
        volume = table.get("representative_volume_m3")
        age = table.get("particle_age_s")
        if r_final is None:
            continue
        r_final = r_final[np.isfinite(r_final)]
        if r_final.size == 0:
            continue
        stats_rows.append({
            "R_initial": r0,
            "R_final_min": float(np.min(r_final)),
            "R_final_p05": float(np.percentile(r_final, 5)),
            "R_final_mean": float(np.mean(r_final)),
            "R_final_median": float(np.median(r_final)),
            "R_final_p95": float(np.percentile(r_final, 95)),
            "R_final_max": float(np.max(r_final)),
            "R_final_delta_mean": float(np.mean(r_final - r0)),
        })
        bins = np.linspace(np.percentile(r_final, 0.5), np.percentile(r_final, 99.5), 80)
        if np.allclose(bins[0], bins[-1]):
            bins = 50
        ax.hist(r_final, bins=bins, histtype="step", density=True, linewidth=1.5, label=f"R0={r0:g}")
        ax2.hist(r_final - r0, bins=80, histtype="step", density=True, linewidth=1.5, label=f"R0={r0:g}")

        if age is not None:
            valid = np.isfinite(age) & np.isfinite(table["chemistry_R"])
            age_valid = age[valid]
            r_valid = table["chemistry_R"][valid]
            if age_valid.size:
                sample = np.linspace(0, age_valid.size - 1, min(20000, age_valid.size), dtype=int)
                fig_sc, ax_sc = plt.subplots(figsize=(7.4, 5.4))
                ax_sc.scatter(age_valid[sample], r_valid[sample], s=2, alpha=0.18, color=COLORS["r"])
                ax_sc.axhline(r0, color="black", linestyle="--", linewidth=1.0, label="initial R")
                ax_sc.set_xscale("log")
                ax_sc.set_xlabel("particle chemical age (s)")
                ax_sc.set_ylabel("final particle R")
                ax_sc.set_title(f"Particle R vs chemical age, R0={r0:g}")
                ax_sc.legend()
                style_axis(ax_sc)
                save_figure(fig_sc, outdir / f"{case_dir.name}_dynamic_R_vs_particle_age.png")
                plt.close(fig_sc)

        data = load_segments(case_dir)
        mean_r, weight = aggregate_particle_r_by_mesh(case_dir, len(data["segments"]))
        segment_plot(
            outdir / f"{case_dir.name}_2D_DFN_volume_weighted_final_particle_R.png",
            data["segments"],
            mean_r,
            f"2D DFN volume-weighted final particle R, R0={r0:g}",
            "volume-weighted final particle R",
            cmap="Purples",
        )
        segment_plot(
            outdir / f"{case_dir.name}_2D_DFN_particle_sample_weight.png",
            data["segments"],
            weight,
            f"2D DFN particle chemistry sample weight, R0={r0:g}",
            "sum representative volume (m3)",
            cmap="Greys",
            log=True,
        )

    ax.set_xlabel("final particle R")
    ax.set_ylabel("density")
    ax.set_title("Dynamic R: final particle R distributions")
    ax.legend()
    style_axis(ax)
    save_figure(fig, outdir / "dynamic_R_final_distribution_by_initial_R.png")
    plt.close(fig)

    ax2.set_xlabel("final R - initial R")
    ax2.set_ylabel("density")
    ax2.set_title("Dynamic R change from particle chemistry updates")
    ax2.legend()
    style_axis(ax2)
    save_figure(fig2, outdir / "dynamic_R_delta_distribution_by_initial_R.png")
    plt.close(fig2)

    if stats_rows:
        with (outdir / "dynamic_R_final_statistics.csv").open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(stats_rows[0].keys()))
            writer.writeheader()
            writer.writerows(stats_rows)
        r0 = np.array([row["R_initial"] for row in stats_rows])
        mean = np.array([row["R_final_mean"] for row in stats_rows])
        p05 = np.array([row["R_final_p05"] for row in stats_rows])
        p95 = np.array([row["R_final_p95"] for row in stats_rows])
        fig, ax = plt.subplots(figsize=(7.4, 5.4))
        ax.semilogx(r0, mean, "o-", color=COLORS["r"], label="mean final R")
        ax.fill_between(r0, p05, p95, color=COLORS["r"], alpha=0.2, label="5-95%")
        ax.semilogx(r0, r0, "k--", linewidth=1.0, label="R_final = R_initial")
        ax.set_xlabel("initial R")
        ax.set_ylabel("final particle R")
        ax.set_title("Dynamic R statistics after PT chemistry updates")
        ax.legend()
        style_axis(ax)
        save_figure(fig, outdir / "dynamic_R_final_stats_vs_initial_R.png")
        plt.close(fig)


def write_index(outdir: Path, pt_root: Path, response_root: Path) -> None:
    pngs = sorted(p.name for p in outdir.glob("*.png"))
    text = [
        "# Coscaling Sensitivity Analysis Figures",
        "",
        f"PT result root: `{pt_root}`",
        f"Response-surface root: `{response_root}`",
        "",
        "The figures include mineral-specific 2D DFN precipitation maps, aperture maps, cross-R sensitivity plots, dynamic particle-R diagnostics, and log(R)-interpolated response-surface planes.",
        "",
        "Color convention:",
        "",
        "- All mineral precipitation magnitude maps use the same `viridis` color scale, matching the final-aperture style.",
        "- 2D DFN calcite and gypsum precipitation maps share one fixed logarithmic colorbar range across all R cases.",
        "- 2D DFN total precipitation maps use a separate fixed logarithmic colorbar range across all R cases.",
        "- Calcite, gypsum, and total response-surface F-plane plots use true Matplotlib mplot3d surfaces with the same `viridis` family for consistency.",
        "- Black dashed 3D curves are the tabulated PHREEQC curves used to fit the response surface.",
        "- Dynamic R diagnostics use purple.",
        "",
        "## Figure Files",
        "",
    ]
    text.extend(f"- `{name}`" for name in pngs)
    text.append("")
    text.append("## Data Files")
    text.append("")
    text.append("- `R_interpolated_parameter_plane_samples.csv`: sampled interpolated response-surface parameters over the log-spaced R grid.")
    text.append("- `dynamic_R_final_statistics.csv`: final particle R statistics for each initial-R PT case.")
    text.append("- `2D_DFN_precipitation_colorbar_ranges.csv`: fixed colorbar ranges used by the 2D DFN precipitation maps.")
    (outdir / "analysis_plot_index.md").write_text("\n".join(text))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--response-root", type=Path, default=DEFAULT_RESPONSE_ROOT)
    parser.add_argument("--pt-root", type=Path, default=DEFAULT_PT_ROOT)
    parser.add_argument("--output-dir", type=Path, default=None)
    args = parser.parse_args()

    response_csv = args.response_root / "coscaling_response_surface_params.csv"
    if not response_csv.exists():
        raise FileNotFoundError(response_csv)
    if not args.pt_root.exists():
        raise FileNotFoundError(args.pt_root)
    outdir = args.output_dir or (args.pt_root / "analysis_figures")
    outdir.mkdir(parents=True, exist_ok=True)

    cases = case_dirs(args.pt_root)
    if not cases:
        raise RuntimeError(f"No PT case directories found under {args.pt_root}")
    precip_norms = compute_2d_precipitation_norms(cases)
    write_2d_colorbar_ranges(outdir, precip_norms)
    for r_value, case_dir in cases:
        plot_case_2d_maps(case_dir, r_value, outdir, precip_norms)
    plot_grid_maps(cases, outdir, "calcite", "Calcite precipitation comparison", "|dV_calcite| (m3)", COLORS["precip_cmap"], norm=precip_norms["calcite"])
    plot_grid_maps(cases, outdir, "gypsum", "Gypsum precipitation comparison", "|dV_gypsum| (m3)", COLORS["precip_cmap"], norm=precip_norms["gypsum"])
    plot_grid_maps(cases, outdir, "total", "Total precipitation comparison", "|dV_total| (m3)", COLORS["precip_cmap"], norm=precip_norms["total"])
    plot_summary(args.pt_root, outdir)
    plot_response_surfaces(response_csv, outdir)
    plot_response_surface_3d(args.response_root, response_csv, outdir)
    plot_dynamic_r(cases, outdir)
    write_index(outdir, args.pt_root, args.response_root)
    print(f"Wrote analysis figures to {outdir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
