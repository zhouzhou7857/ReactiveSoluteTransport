#!/usr/bin/env python3
from __future__ import annotations

import csv
from pathlib import Path
import re
from zipfile import ZipFile
import xml.etree.ElementTree as ET

from matplotlib.legend import Legend
from matplotlib.lines import Line2D
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, MaxNLocator
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.ndimage import gaussian_filter1d


REPO = Path(__file__).resolve().parents[3]
FIG_DIR = Path(__file__).resolve().parent
DISSOLUTION_DIR = (
    REPO
    / "Output/Manuscript_gypsum_single_fracture_10cm_ap5mm_dissolution_total_reference_initial_AoverV_20260612_rdt10"
)
PRECIPITATION_DIR = (
    REPO
    / "Output/Manuscript_gypsum_single_fracture_10cm_ap5mm_precipitation_total_reference_initial_AoverV_20260612_rdt10_poro0"
)

INITIAL_APERTURE_M = 5.0e-3
LENGTH_CM = 10.0
LENGTH_M = LENGTH_CM / 100.0
SOURCE_THICKNESS_M = 0.1
THICKNESS_M = 1.0
VOLUME_SCALE_FROM_SOURCE = THICKNESS_M / SOURCE_THICKNESS_M
COMSOL_PRECIPITATION_DEPTH_M = THICKNESS_M
TOTAL_TIME_S = 1.0e5
GYPSUM_KS_MOL_M2_S = 4.0e-5
GYPSUM_VM_M3_MOL = 7.421e-5
GYPSUM_CEQ_MOL_M3 = 15.4
GYPSUM_PRECIPITATION_C0_MOL_M3 = 30.0
GYPSUM_PRECIPITATION_INITIAL_SR = 2.3835
GYPSUM_PRECIPITATION_KP_MOL_M2_S = 1.0e-7
GYPSUM_PRECIPITATION_ORDER = 2.0
GYPSUM_PRECIPITATION_K_M_S = (
    GYPSUM_PRECIPITATION_KP_MOL_M2_S
    * (GYPSUM_PRECIPITATION_INITIAL_SR - 1.0) ** GYPSUM_PRECIPITATION_ORDER
    / (GYPSUM_PRECIPITATION_C0_MOL_M3 - GYPSUM_CEQ_MOL_M3)
)
ANALYTICAL_RESULTS_DIR = FIG_DIR / "results"
COMSOL_XLSX = FIG_DIR / "1D_ref_COMSOL.xlsx"
COMSOL_RESULTS_CSV = ANALYTICAL_RESULTS_DIR / "comsol_1d_dissolution_profiles.csv"
COMSOL_VOLUME_SUMMARY_CSV = ANALYTICAL_RESULTS_DIR / "comsol_1d_dissolution_volume_summary.csv"
COMSOL_PRECIPITATION_RESULTS_CSV = ANALYTICAL_RESULTS_DIR / "comsol_1d_precipitation_profiles.csv"
COMSOL_PRECIPITATION_VOLUME_SUMMARY_CSV = ANALYTICAL_RESULTS_DIR / "comsol_1d_precipitation_volume_summary.csv"
COMSOL_PRECIPITATION_VOLUME_TIMESERIES_CSV = ANALYTICAL_RESULTS_DIR / "comsol_1d_precipitation_volume_timeseries.csv"
ANALYTICAL_PRECIPITATION_PROFILE_CSV = ANALYTICAL_RESULTS_DIR / "analytical_gypsum_precipitation_profiles_ca30_so4_30.csv"
ANALYTICAL_PRECIPITATION_VOLUME_TIMESERIES_CSV = ANALYTICAL_RESULTS_DIR / "analytical_gypsum_precipitated_volume_timeseries_ca30_so4_30.csv"
ANALYTICAL_PRECIPITATION_SUMMARY_CSV = ANALYTICAL_RESULTS_DIR / "analytical_gypsum_precipitation_summary_ca30_so4_30.csv"
COMSOL_LINESTYLE = "-."

DISSOLUTION_CASES = ["t1e03", "t1e04", "t5e04", "t1e05"]
DISSOLUTION_LABELS = {
    "t1e02": r"$u=10^{-3}$ m/s",
    "t1e03": r"$u=10^{-4}$ m/s",
    "t1e04": r"$u=10^{-5}$ m/s",
    "t5e04": r"$u=2\times10^{-6}$ m/s",
    "t1e05": r"$u=10^{-6}$ m/s",
}
DISSOLUTION_COLORS = {
    "t1e02": "#7F7F7F",
    "t1e03": "#C81D25",
    "t1e04": "#F28F3B",
    "t5e04": "#1F77B4",
    "t1e05": "#0B3954",
}

PRECIPITATION_COLORS = {
    1.0e-4: DISSOLUTION_COLORS["t1e03"],
    1.0e-5: DISSOLUTION_COLORS["t1e04"],
    2.0e-6: DISSOLUTION_COLORS["t5e04"],
    1.0e-6: DISSOLUTION_COLORS["t1e05"],
}
COMSOL_COLORS = {
    1.0e-4: DISSOLUTION_COLORS["t1e03"],
    1.0e-5: DISSOLUTION_COLORS["t1e04"],
    2.0e-6: DISSOLUTION_COLORS["t5e04"],
    1.0e-6: DISSOLUTION_COLORS["t1e05"],
}
PLOTTED_COMSOL_VELOCITIES = {1.0e-4, 1.0e-5, 2.0e-6, 1.0e-6}


plt.rcParams.update(
    {
        "font.family": "serif",
        "mathtext.fontset": "stix",
        "axes.labelsize": 22,
        "axes.titlesize": 22,
        "xtick.labelsize": 18,
        "ytick.labelsize": 18,
        "legend.fontsize": 18,
        "axes.linewidth": 1.2,
        "savefig.dpi": 600,
    }
)


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def xlsx_column_index(cell_reference: str) -> int:
    letters = "".join(character for character in cell_reference if character.isalpha())
    index = 0
    for character in letters:
        index = index * 26 + ord(character.upper()) - ord("A") + 1
    return index


def xlsx_row_index(cell_reference: str) -> int:
    return int("".join(character for character in cell_reference if character.isdigit()))


def parse_excel_float(value: object) -> float | None:
    if value is None:
        return None
    if isinstance(value, (int, float)):
        return float(value)
    text = str(value).strip()
    if not text:
        return None
    parts = text.split()
    if len(parts) != 1:
        return None
    try:
        return float(parts[0])
    except ValueError:
        return None


def read_xlsx_sheet_cells(path: Path, sheet_name: str) -> dict[tuple[int, int], object]:
    namespace = {
        "main": "http://schemas.openxmlformats.org/spreadsheetml/2006/main",
        "rel": "http://schemas.openxmlformats.org/officeDocument/2006/relationships",
    }
    with ZipFile(path) as archive:
        shared_strings: list[str] = []
        if "xl/sharedStrings.xml" in archive.namelist():
            shared_strings_root = ET.fromstring(archive.read("xl/sharedStrings.xml"))
            for shared_item in shared_strings_root.findall("main:si", namespace):
                text_parts = [
                    text.text or ""
                    for text in shared_item.findall(".//main:t", namespace)
                ]
                shared_strings.append("".join(text_parts))

        workbook = ET.fromstring(archive.read("xl/workbook.xml"))
        relationships_root = ET.fromstring(archive.read("xl/_rels/workbook.xml.rels"))
        relationships = {
            relationship.attrib["Id"]: relationship.attrib["Target"]
            for relationship in relationships_root
        }
        sheet_path: str | None = None
        for sheet in workbook.findall("main:sheets/main:sheet", namespace):
            if sheet.attrib.get("name") != sheet_name:
                continue
            relationship_id = sheet.attrib[
                "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
            ]
            target = relationships[relationship_id]
            sheet_path = target.lstrip("/") if target.startswith("/") else f"xl/{target}"
            break
        if sheet_path is None:
            raise ValueError(f"Sheet {sheet_name!r} not found in {path}")

        worksheet = ET.fromstring(archive.read(sheet_path))
        cells: dict[tuple[int, int], object] = {}
        for cell in worksheet.findall(".//main:sheetData/main:row/main:c", namespace):
            reference = cell.attrib["r"]
            value_node = cell.find("main:v", namespace)
            if value_node is None:
                continue
            value: object = value_node.text
            if cell.attrib.get("t") == "s" and value is not None:
                value = shared_strings[int(str(value))]
            cells[(xlsx_row_index(reference), xlsx_column_index(reference))] = value
    return cells


def read_comsol_dissolution_profiles() -> dict[float, tuple[np.ndarray, np.ndarray]]:
    if not COMSOL_XLSX.exists():
        return {}

    return read_comsol_profiles("Dissolution")


def read_comsol_precipitation_profiles() -> dict[float, tuple[np.ndarray, np.ndarray]]:
    if not COMSOL_XLSX.exists():
        return {}

    return read_comsol_profiles("Precipitation")


def read_comsol_precipitation_volume_timeseries() -> dict[float, tuple[np.ndarray, np.ndarray]]:
    if not COMSOL_XLSX.exists():
        return {}

    cells = read_xlsx_sheet_cells(COMSOL_XLSX, "Precipitation volume")
    profiles: dict[float, tuple[np.ndarray, np.ndarray]] = {}
    max_row = max(row for row, _ in cells)
    max_column = max(column for _, column in cells)
    for column in range(1, max_column):
        velocity = parse_excel_float(cells.get((2, column)))
        if velocity is None:
            continue

        time_values: list[float] = []
        volume_values: list[float] = []
        for data_row in range(3, max_row + 1):
            time_s = parse_excel_float(cells.get((data_row, column)))
            volume_m3 = parse_excel_float(cells.get((data_row, column + 1)))
            if time_s is None or volume_m3 is None:
                continue
            time_values.append(time_s)
            volume_values.append(volume_m3 * 1.0e9)
        if time_values:
            profiles[velocity] = (
                np.asarray(time_values, dtype=float),
                np.asarray(volume_values, dtype=float),
            )
    return profiles


def read_comsol_profiles(sheet_name: str) -> dict[float, tuple[np.ndarray, np.ndarray]]:
    cells = read_xlsx_sheet_cells(COMSOL_XLSX, sheet_name)
    profiles: dict[float, tuple[np.ndarray, np.ndarray]] = {}
    for (row, column), value in sorted(cells.items()):
        if row != 2 or column <= 1:
            continue
        velocity = parse_excel_float(value)
        if velocity is None:
            continue

        x_values: list[float] = []
        delta_values: list[float] = []
        for data_row in range(3, max(row_index for row_index, _ in cells) + 1):
            x_cm = parse_excel_float(cells.get((data_row, column)))
            delta_um = parse_excel_float(cells.get((data_row, column + 1)))
            if x_cm is None or delta_um is None:
                continue
            x_values.append(x_cm)
            delta_values.append(delta_um)
        if x_values:
            profiles[velocity] = (
                np.asarray(x_values, dtype=float),
                np.asarray(delta_values, dtype=float),
            )
    return profiles


def export_comsol_dissolution_profiles(profiles: dict[float, tuple[np.ndarray, np.ndarray]]) -> None:
    if not profiles:
        return

    ANALYTICAL_RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    with COMSOL_RESULTS_CSV.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["velocity_m_s", "x_cm", "delta_aperture_um"])
        for velocity in sorted(profiles, reverse=True):
            x_cm, delta_um = profiles[velocity]
            for x_value, delta_value in zip(x_cm, delta_um):
                writer.writerow([velocity, x_value, delta_value])

    with COMSOL_VOLUME_SUMMARY_CSV.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["velocity_m_s", "final_dissolved_volume_m3", "final_dissolved_volume_cm3"])
        for velocity in sorted(profiles, reverse=True):
            x_cm, delta_um = profiles[velocity]
            final_volume_m3 = integrate_delta_aperture_volume_m3(x_cm, delta_um)
            writer.writerow([velocity, final_volume_m3, final_volume_m3 * 1.0e6])


def export_comsol_precipitation_profiles(profiles: dict[float, tuple[np.ndarray, np.ndarray]]) -> None:
    if not profiles:
        return

    ANALYTICAL_RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    with COMSOL_PRECIPITATION_RESULTS_CSV.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["velocity_m_s", "x_cm", "delta_aperture_um"])
        for velocity in sorted(profiles, reverse=True):
            x_cm, delta_um = profiles[velocity]
            for x_value, delta_value in zip(x_cm, delta_um):
                writer.writerow([velocity, x_value, delta_value])

    with COMSOL_PRECIPITATION_VOLUME_SUMMARY_CSV.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["velocity_m_s", "depth_m", "final_precipitated_volume_m3", "final_precipitated_volume_mm3"])
        for velocity in sorted(profiles, reverse=True):
            x_cm, delta_um = profiles[velocity]
            final_volume_m3 = -integrate_delta_aperture_volume_m3(
                x_cm,
                delta_um,
                thickness_m=COMSOL_PRECIPITATION_DEPTH_M,
            )
            writer.writerow([velocity, COMSOL_PRECIPITATION_DEPTH_M, final_volume_m3, final_volume_m3 * 1.0e9])


def export_comsol_precipitation_volume_timeseries(
    profiles: dict[float, tuple[np.ndarray, np.ndarray]]
) -> None:
    if not profiles:
        return

    ANALYTICAL_RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    with COMSOL_PRECIPITATION_VOLUME_TIMESERIES_CSV.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["velocity_m_s", "time_s", "precipitated_volume_mm3"])
        for velocity in sorted(profiles, reverse=True):
            time_s, volume_mm3 = profiles[velocity]
            for time_value, volume_value in zip(time_s, volume_mm3):
                writer.writerow([velocity, time_value, volume_value])


def integrate_delta_aperture_volume_m3(
    x_cm: np.ndarray,
    delta_um: np.ndarray,
    *,
    thickness_m: float = THICKNESS_M,
) -> float:
    order = np.argsort(x_cm)
    x_m = np.asarray(x_cm, dtype=float)[order] / 100.0
    delta_m = np.asarray(delta_um, dtype=float)[order] / 1.0e6
    return 2.0 * thickness_m * float(np.trapezoid(delta_m, x_m))


def comsol_dissolved_volume_timeseries(
    time_s: np.ndarray,
    x_cm: np.ndarray,
    delta_um: np.ndarray,
) -> np.ndarray:
    final_volume_m3 = integrate_delta_aperture_volume_m3(x_cm, delta_um)
    return final_volume_m3 * np.asarray(time_s, dtype=float) / TOTAL_TIME_S


def cumulative_precipitated_volume_profile_mm3(
    x_cm: np.ndarray,
    delta_um: np.ndarray,
    *,
    thickness_m: float = THICKNESS_M,
) -> tuple[np.ndarray, np.ndarray]:
    order = np.argsort(x_cm)
    x_sorted_cm = np.asarray(x_cm, dtype=float)[order]
    x_m = x_sorted_cm / 100.0
    delta_m = np.asarray(delta_um, dtype=float)[order] / 1.0e6
    cumulative_m3 = np.zeros_like(x_m)
    if x_m.size > 1:
        dx = np.diff(x_m)
        segment_integrals = 0.5 * (delta_m[:-1] + delta_m[1:]) * dx
        cumulative_m3[1:] = -2.0 * thickness_m * np.cumsum(segment_integrals)
    return x_sorted_cm, cumulative_m3 * 1.0e9


def profile_position_to_simulation_time_s(x_cm: np.ndarray) -> np.ndarray:
    return np.asarray(x_cm, dtype=float) / LENGTH_CM * TOTAL_TIME_S


def setup_axis(ax: plt.Axes, *, xlabel: str, ylabel: str, title: str | None = None) -> None:
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    if title:
        ax.set_title(title, pad=12)
    ax.grid(True, alpha=0.25)
    for spine in ax.spines.values():
        spine.set_linewidth(1.2)


def add_legend(ax: plt.Axes, *, loc: str) -> None:
    ax.legend(
        frameon=False,
        ncol=1,
        loc=loc,
        handlelength=1.8,
        handletextpad=0.55,
        labelspacing=0.25,
        borderaxespad=0.25,
        columnspacing=0.8,
    )


def add_dissolution_comparison_legend(ax: plt.Axes, *, analytical_side: str) -> None:
    solid_handles = [
        Line2D([0], [0], color=DISSOLUTION_COLORS[case], lw=3.0)
        for case in DISSOLUTION_CASES
    ]
    solid_labels = [DISSOLUTION_LABELS[case] for case in DISSOLUTION_CASES]
    method_handles = [
        Line2D([0], [0], color="0.25", lw=2.4, ls="--"),
        Line2D([0], [0], color="0.25", lw=2.4, ls=COMSOL_LINESTYLE),
    ]
    method_labels = ["Analytical (Delphine, 2013)", "COMSOL (Szymczak, 2011)"]
    legend_kwargs = {
        "frameon": False,
        "handlelength": 1.8,
        "handletextpad": 0.55,
        "labelspacing": 0.25,
        "borderaxespad": 0.25,
    }

    if analytical_side == "left":
        method_legend = ax.legend(
            method_handles,
            method_labels,
            loc="upper right",
            bbox_to_anchor=(0.66, 1.02),
            **legend_kwargs,
        )
        ax.add_artist(method_legend)
        ax.legend(
            solid_handles,
            solid_labels,
            loc="upper right",
            bbox_to_anchor=(1.0, 1.02),
            **legend_kwargs,
        )
    elif analytical_side == "right":
        solid_legend = ax.legend(
            solid_handles,
            solid_labels,
            loc="upper left",
            bbox_to_anchor=(0.02, 1.02),
            **legend_kwargs,
        )
        ax.add_artist(solid_legend)
        ax.legend(
            method_handles,
            method_labels,
            loc="upper left",
            bbox_to_anchor=(0.38, 1.02),
            **legend_kwargs,
        )
    else:
        raise ValueError(f"Unknown analytical legend side: {analytical_side}")


def add_precipitation_comparison_legend(ax: plt.Axes, *, velocity_loc: str, method_loc: str) -> None:
    velocities = sorted(PRECIPITATION_COLORS, reverse=True)
    velocity_handles = [
        Line2D([0], [0], color=PRECIPITATION_COLORS[velocity], lw=3.0)
        for velocity in velocities
    ]
    velocity_labels = [velocity_label(velocity) for velocity in velocities]
    method_handles = [
        Line2D([0], [0], color="0.25", lw=3.0, ls="-"),
        Line2D([0], [0], color="0.25", lw=2.4, ls=COMSOL_LINESTYLE),
    ]
    legend_kwargs = {
        "frameon": False,
        "handlelength": 1.8,
        "handletextpad": 0.55,
        "labelspacing": 0.25,
        "borderaxespad": 0.25,
    }
    velocity_legend = ax.legend(
        velocity_handles,
        velocity_labels,
        loc=velocity_loc,
        **legend_kwargs,
    )
    ax.add_artist(velocity_legend)
    ax.legend(
        method_handles,
        ["PT-DFN", "COMSOL"],
        loc=method_loc,
        **legend_kwargs,
    )


def style_legends(ax: plt.Axes, *, fontsize: float, linewidth: float) -> None:
    for child in ax.get_children():
        if isinstance(child, Legend):
            for text in child.get_texts():
                text.set_fontsize(fontsize)
            for line in child.get_lines():
                line.set_linewidth(linewidth)


def remove_legends(ax: plt.Axes) -> None:
    for child in list(ax.get_children()):
        if isinstance(child, Legend):
            child.remove()


def clean_number_tick(value: float, _position: int) -> str:
    if abs(value) < 1.0e-12:
        return "0"
    nearest_integer = round(value)
    if abs(value - nearest_integer) < 1.0e-8:
        return f"{nearest_integer:d}"
    return f"{value:g}"


def save_single(fig: plt.Figure, name: str) -> None:
    fig.tight_layout()
    fig.savefig(FIG_DIR / name)
    fig.savefig(FIG_DIR / Path(name).with_suffix(".pdf"))
    plt.close(fig)


def velocity_label(value: float) -> str:
    exponent = int(np.floor(np.log10(value)))
    coefficient = value / 10.0**exponent
    if abs(coefficient - 1.0) < 1.0e-12:
        return rf"$u=10^{{{exponent}}}$ m/s"
    coefficient_text = f"{coefficient:g}"
    return rf"$u={coefficient_text}\times10^{{{exponent}}}$ m/s"


def velocity_token(value: float) -> str:
    mantissa, exponent = f"{value:.0e}".split("e")
    return f"{mantissa}e{int(exponent)}"


def case_velocity(case: str) -> float:
    return {
        "t1e02": 1.0e-3,
        "t1e03": 1.0e-4,
        "t1e04": 1.0e-5,
        "t5e04": 2.0e-6,
        "t1e05": 1.0e-6,
    }[case]


def gypsum_aperture_profile(
    x_m,
    velocity_m_s: float,
    L: float = LENGTH_M,
    H0: float = INITIAL_APERTURE_M,
    T_total: float = TOTAL_TIME_S,
    ks: float = GYPSUM_KS_MOL_M2_S,
    Vm: float = GYPSUM_VM_M3_MOL,
    ceq: float = GYPSUM_CEQ_MOL_M3,
) -> tuple[np.ndarray, np.ndarray, float, float, np.ndarray]:
    """
    Return analytical gypsum fracture aperture profile H(x).

    Parameters
    ----------
    x_m : array-like
        Distance from inlet, m.
    velocity_m_s : float
        Mean flow velocity through the fracture, m/s.
    L : float
        Fracture length, m.
    H0 : float
        Initial aperture, m.
    T_total : float
        Total injection / reaction time, s.
    ks : float
        Gypsum dissolution rate constant, mol/(m^2 s).
    Vm : float
        Gypsum molar volume, m^3/mol.
    ceq : float
        Gypsum equilibrium concentration, mol/m^3.

    Returns
    -------
    H_m : numpy.ndarray
        Final aperture profile, m.
    delta_H_m : numpy.ndarray
        Aperture increase, m.
    Da : float
        Damkohler number.
    t_cross : float
        Fracture crossing time, s.
    c_over_ceq : numpy.ndarray
        Local normalized concentration c(x)/ceq.
    """
    x_m = np.asarray(x_m, dtype=float)
    t_cross = L / velocity_m_s
    Da = 2.0 * ks * t_cross / (H0 * ceq)
    rate_factor = np.exp(-Da * x_m / L)
    delta_H_m = ks * Vm * T_total * rate_factor
    H_m = H0 + delta_H_m
    c_over_ceq = 1.0 - rate_factor
    return H_m, delta_H_m, Da, t_cross, c_over_ceq


def analytical_dissolved_volume_timeseries(
    time_s: np.ndarray,
    velocity_m_s: float,
    *,
    thickness_m: float = THICKNESS_M,
    L: float = LENGTH_M,
) -> np.ndarray:
    x_m = np.linspace(0.0, L, 2001)
    _, delta_H_at_total_m, _, _, _ = gypsum_aperture_profile(x_m, velocity_m_s, L=L)
    total_volume_m3 = 2.0 * thickness_m * np.trapezoid(delta_H_at_total_m, x_m)
    return total_volume_m3 * np.asarray(time_s, dtype=float) / TOTAL_TIME_S


def precipitation_fit_row(velocity_m_s: float) -> dict[str, str]:
    for row in precipitation_rows():
        if abs(float(row["velocity_m_per_s"]) - velocity_m_s) <= 1.0e-15:
            return row
    raise KeyError(f"No precipitation fit row found for velocity {velocity_m_s:g} m/s")


def precipitation_reference_change_m3(time_s: np.ndarray, row: dict[str, str]) -> np.ndarray:
    time_s = np.asarray(time_s, dtype=float)
    a1 = float(row["fit_a1_m3"])
    k1 = float(row["fit_k1_s_inv"])
    a2 = float(row["fit_a2_m3"])
    k2 = float(row["fit_k2_s_inv"])
    return a1 * (1.0 - np.exp(-k1 * time_s)) + a2 * (1.0 - np.exp(-k2 * time_s))


def precipitation_reference_rate_m3_s(time_s: np.ndarray, row: dict[str, str]) -> np.ndarray:
    time_s = np.asarray(time_s, dtype=float)
    a1 = float(row["fit_a1_m3"])
    k1 = float(row["fit_k1_s_inv"])
    a2 = float(row["fit_a2_m3"])
    k2 = float(row["fit_k2_s_inv"])
    return a1 * k1 * np.exp(-k1 * time_s) + a2 * k2 * np.exp(-k2 * time_s)


def analytical_precipitation_delta_b_m(
    x_m: np.ndarray,
    velocity_m_s: float,
    *,
    elapsed_time_s: float = TOTAL_TIME_S,
    thickness_m: float = SOURCE_THICKNESS_M,
) -> np.ndarray:
    x_m = np.asarray(x_m, dtype=float)
    excess_mol_m3 = max(GYPSUM_PRECIPITATION_C0_MOL_M3 - GYPSUM_CEQ_MOL_M3, 0.0)
    da = 2.0 * GYPSUM_PRECIPITATION_K_M_S * LENGTH_M / (INITIAL_APERTURE_M * velocity_m_s)
    arrival_time_s = x_m / velocity_m_s
    active_time_s = np.clip(elapsed_time_s - arrival_time_s, 0.0, None)
    local_excess_mol_m3 = excess_mol_m3 * np.exp(-da * x_m / LENGTH_M)
    return -GYPSUM_PRECIPITATION_K_M_S * GYPSUM_VM_M3_MOL * local_excess_mol_m3 * active_time_s


def analytical_precipitated_volume_timeseries(
    time_s: np.ndarray,
    velocity_m_s: float,
    *,
    thickness_m: float = SOURCE_THICKNESS_M,
    L: float = LENGTH_M,
) -> np.ndarray:
    x_m = np.linspace(0.0, L, 2001)
    volumes_m3: list[float] = []
    for elapsed_time_s in np.asarray(time_s, dtype=float):
        delta_b_m = analytical_precipitation_delta_b_m(
            x_m,
            velocity_m_s,
            elapsed_time_s=float(elapsed_time_s),
            thickness_m=thickness_m,
        )
        mineral_volume_change_m3 = 2.0 * thickness_m * np.trapezoid(delta_b_m, x_m)
        volumes_m3.append(-mineral_volume_change_m3)
    return np.asarray(volumes_m3, dtype=float) * VOLUME_SCALE_FROM_SOURCE


def export_analytical_profiles() -> None:
    ANALYTICAL_RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    x_m = np.linspace(0.0, LENGTH_M, 2001)
    rows: dict[str, np.ndarray] = {
        "x_m": x_m,
        "x_cm": x_m * 100.0,
    }
    for case in DISSOLUTION_CASES:
        velocity = case_velocity(case)
        H_m, delta_H_m, _, _, c_over_ceq = gypsum_aperture_profile(x_m, velocity)
        token = velocity_token(velocity)
        rows[f"H_v_{token}_m"] = H_m
        rows[f"H_v_{token}_mm"] = H_m * 1.0e3
        rows[f"deltaH_v_{token}_um"] = delta_H_m * 1.0e6
        rows[f"c_over_ceq_v_{token}"] = c_over_ceq

    with (ANALYTICAL_RESULTS_DIR / "analytical_gypsum_aperture_profiles.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        headers = list(rows)
        writer.writerow(headers)
        for row_values in zip(*(rows[header] for header in headers)):
            writer.writerow(row_values)


def export_analytical_precipitation_results() -> None:
    ANALYTICAL_RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    x_m = np.linspace(0.0, LENGTH_M, 2001)
    time_s = np.linspace(0.0, TOTAL_TIME_S, 501)

    with ANALYTICAL_PRECIPITATION_PROFILE_CSV.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["velocity_m_s", "x_cm", "delta_aperture_um"])
        for velocity in sorted(PRECIPITATION_COLORS, reverse=True):
            delta_um = analytical_precipitation_delta_b_m(x_m, velocity) * 1.0e6
            for x_value, delta_value in zip(x_m * 100.0, delta_um):
                writer.writerow([velocity, x_value, delta_value])

    final_rows: list[tuple[float, float, float, float]] = []
    with ANALYTICAL_PRECIPITATION_VOLUME_TIMESERIES_CSV.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["velocity_m_s", "time_s", "precipitated_volume_mm3"])
        for velocity in sorted(PRECIPITATION_COLORS, reverse=True):
            volume_mm3 = analytical_precipitated_volume_timeseries(time_s, velocity) * 1.0e9
            for time_value, volume_value in zip(time_s, volume_mm3):
                writer.writerow([velocity, time_value, volume_value])
            delta_um = analytical_precipitation_delta_b_m(x_m, velocity) * 1.0e6
            final_rows.append(
                (
                    velocity,
                    float(np.min(delta_um)),
                    float(np.mean(delta_um)),
                    float(volume_mm3[-1]),
                )
            )

    with ANALYTICAL_PRECIPITATION_SUMMARY_CSV.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            [
                "velocity_m_s",
                "ca_mmol_kgw",
                "so4_mmol_kgw",
                "effective_k_m_s",
                "initial_sr",
                "final_min_delta_aperture_um",
                "final_mean_delta_aperture_um",
                "final_precipitated_volume_mm3",
            ]
        )
        for velocity, min_delta_um, mean_delta_um, final_volume_mm3 in final_rows:
            writer.writerow(
                [
                    velocity,
                    30.0,
                    30.0,
                    GYPSUM_PRECIPITATION_K_M_S,
                    GYPSUM_PRECIPITATION_INITIAL_SR,
                    min_delta_um,
                    mean_delta_um,
                    final_volume_mm3,
                ]
            )


def plot_analytical_aperture_profiles(*, zoom_inlet: bool = False) -> None:
    x_m = np.linspace(0.0, LENGTH_M, 2001)
    fig, ax = plt.subplots(figsize=(8.0, 5.0))
    for case in DISSOLUTION_CASES:
        velocity = case_velocity(case)
        H_m, _, _, _, _ = gypsum_aperture_profile(x_m, velocity)
        ax.plot(x_m * 100.0, H_m * 1.0e3, color=DISSOLUTION_COLORS[case], lw=3.0, label=velocity_label(velocity))
    if zoom_inlet:
        ax.set_xlim(0.0, 1.0)
        name = "analytical_gypsum_aperture_profiles_inlet_zoom.png"
    else:
        ax.set_xlim(0.0, LENGTH_CM)
        name = "analytical_gypsum_aperture_profiles.png"
    setup_axis(
        ax,
        xlabel="Distance from inlet [cm]",
        ylabel="Final aperture [mm]",
        title="Analytical gypsum dissolution aperture profiles",
    )
    add_legend(ax, loc="upper right")
    fig.tight_layout()
    ANALYTICAL_RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(ANALYTICAL_RESULTS_DIR / name)
    fig.savefig(ANALYTICAL_RESULTS_DIR / Path(name).with_suffix(".pdf"))
    plt.close(fig)


def smooth_xy(x_values: np.ndarray, y_values: np.ndarray, *, points: int = 900, sigma: float = 5.0) -> tuple[np.ndarray, np.ndarray]:
    order = np.argsort(x_values)
    x = np.asarray(x_values, dtype=float)[order]
    y = np.asarray(y_values, dtype=float)[order]
    x_unique, unique_indices = np.unique(x, return_index=True)
    if x_unique.size < 4:
        return x_unique, y[unique_indices]
    y_unique = y[unique_indices]
    x_smooth = np.linspace(float(x_unique[0]), float(x_unique[-1]), max(points, x_unique.size))
    y_smooth = PchipInterpolator(x_unique, y_unique)(x_smooth)
    if sigma > 0.0:
        y_smooth = gaussian_filter1d(y_smooth, sigma=sigma, mode="nearest")
    return x_smooth, y_smooth


def plot_dissolution_aperture(ax: plt.Axes) -> None:
    rows = read_csv(DISSOLUTION_DIR / "analysis_tables/aperture_profile_t1e5_all_cases.csv")
    max_delta_um = 0.0
    for case in DISSOLUTION_CASES:
        case_rows = sorted([row for row in rows if row["case"] == case], key=lambda row: float(row["x_mid_cm"]))
        x_cm = np.array([float(row["x_mid_cm"]) + 5.0 for row in case_rows], dtype=float)
        delta_um = np.array([float(row["delta_aperture_um"]) for row in case_rows], dtype=float)
        max_delta_um = max(max_delta_um, float(np.max(delta_um)))
        ax.plot(x_cm, delta_um, color=DISSOLUTION_COLORS[case], lw=3.0, label=DISSOLUTION_LABELS[case])
    x_m = np.linspace(0.0, LENGTH_M, 2001)
    for index, case in enumerate(DISSOLUTION_CASES):
        velocity = case_velocity(case)
        _, delta_H_m, _, _, _ = gypsum_aperture_profile(x_m, velocity)
        delta_um = delta_H_m * 1.0e6
        max_delta_um = max(max_delta_um, float(np.max(delta_um)))
        ax.plot(
            x_m * 100.0,
            delta_um,
            color=DISSOLUTION_COLORS[case],
            lw=2.4,
            ls="--",
            label="_nolegend_",
        )
    for velocity, (x_cm, delta_um) in read_comsol_dissolution_profiles().items():
        if velocity not in PLOTTED_COMSOL_VELOCITIES:
            continue
        x_plot, delta_plot = smooth_xy(x_cm, delta_um, points=900, sigma=0.0)
        ax.plot(
            x_plot,
            delta_plot,
            color=COMSOL_COLORS.get(velocity, "0.2"),
            lw=2.2,
            ls=COMSOL_LINESTYLE,
            label="_nolegend_",
        )
    ax.axhline(0.0, color="0.35", ls="--", lw=1.8)
    ax.set_xlim(0.0, LENGTH_CM)
    ax.set_ylim(0.0, 500.0)
    setup_axis(
        ax,
        xlabel="Position along fracture [cm]",
        ylabel=r"$\Delta b$ [$\mu$m]",
        title=r"Dissolution: aperture change at $t=10^5$ s",
    )
    add_dissolution_comparison_legend(ax, analytical_side="right")


def plot_dissolution_volume(ax: plt.Axes) -> None:
    rows = read_csv(DISSOLUTION_DIR / "analysis_tables/cumulative_dissolved_volume_timeseries.csv")
    for case in DISSOLUTION_CASES:
        case_rows = sorted([row for row in rows if row["case"] == case], key=lambda row: float(row["time_s"]))
        time_s = np.array([float(row["time_s"]) for row in case_rows], dtype=float)
        volume = (
            np.array([float(row["cumulative_dissolved_volume_m3"]) for row in case_rows], dtype=float)
            * VOLUME_SCALE_FROM_SOURCE
            * 1.0e6
        )
        ax.plot(time_s, volume, color=DISSOLUTION_COLORS[case], lw=3.0, label=DISSOLUTION_LABELS[case])
    analytical_time_s = np.linspace(0.0, TOTAL_TIME_S, 501)
    for index, case in enumerate(DISSOLUTION_CASES):
        velocity = case_velocity(case)
        volume_cm3 = analytical_dissolved_volume_timeseries(analytical_time_s, velocity) * 1.0e6
        ax.plot(
            analytical_time_s,
            volume_cm3,
            color=DISSOLUTION_COLORS[case],
            lw=2.4,
            ls="--",
            label="_nolegend_",
        )
    for velocity, (x_cm, delta_um) in read_comsol_dissolution_profiles().items():
        if velocity not in PLOTTED_COMSOL_VELOCITIES:
            continue
        volume_cm3 = comsol_dissolved_volume_timeseries(analytical_time_s, x_cm, delta_um) * 1.0e6
        ax.plot(
            analytical_time_s,
            volume_cm3,
            color=COMSOL_COLORS.get(velocity, "0.2"),
            lw=2.2,
            ls=COMSOL_LINESTYLE,
            label="_nolegend_",
        )
    setup_axis(
        ax,
        xlabel="Simulation time [s]",
        ylabel=r"Dissolved volume [cm$^3$]",
        title="Cumulative gypsum dissolved volume",
    )
    add_dissolution_comparison_legend(ax, analytical_side="right")


def precipitation_rows() -> list[dict[str, str]]:
    rows = read_csv(PRECIPITATION_DIR / "summary.csv")
    return [
        row
        for row in rows
        if int(row["segments"]) == 100 and float(row["velocity_m_per_s"]) in PRECIPITATION_COLORS
    ]


def plot_precipitation_aperture(ax: plt.Axes) -> None:
    rows = sorted(precipitation_rows(), key=lambda row: float(row["velocity_m_per_s"]), reverse=True)
    min_delta_um = 0.0
    for row in rows:
        velocity = float(row["velocity_m_per_s"])
        data = np.loadtxt(Path(row["case_output_dir"]) / "raw_output/DFN_aperture_delta.txt")
        x_cm = 0.5 * (data[:, 0] + data[:, 2]) * 100.0 + 5.0
        delta_um = data[:, 6] * 1.0e6
        min_delta_um = min(min_delta_um, float(np.min(delta_um)))
        x_smooth, delta_smooth = smooth_xy(x_cm, delta_um, points=900, sigma=6.0)
        ax.plot(x_smooth, delta_smooth, color=PRECIPITATION_COLORS[velocity], lw=3.0, label=velocity_label(velocity))
    for velocity, (x_cm, delta_um) in read_comsol_precipitation_profiles().items():
        if velocity not in PRECIPITATION_COLORS:
            continue
        min_delta_um = min(min_delta_um, float(np.min(delta_um)))
        x_plot, delta_plot = smooth_xy(x_cm, delta_um, points=900, sigma=1.0)
        ax.plot(
            x_plot,
            delta_plot,
            color=COMSOL_COLORS.get(velocity, "0.2"),
            lw=2.2,
            ls=COMSOL_LINESTYLE,
            label="_nolegend_",
        )
    x_m = np.linspace(0.0, LENGTH_M, 2001)
    for velocity in sorted(PRECIPITATION_COLORS, reverse=True):
        delta_um = analytical_precipitation_delta_b_m(x_m, velocity) * 1.0e6
        min_delta_um = min(min_delta_um, float(np.min(delta_um)))
        ax.plot(
            x_m * 100.0,
            delta_um,
            color=PRECIPITATION_COLORS[velocity],
            lw=2.4,
            ls="--",
            label="_nolegend_",
        )
    ax.set_xlim(0.0, LENGTH_CM)
    ax.set_ylim(0.0, -1.6)
    ax.set_yticks([0.0, -0.4, -0.8, -1.2, -1.6])
    setup_axis(
        ax,
        xlabel="Position along fracture [cm]",
        ylabel=r"$\Delta b$ [$\mu$m]",
        title=r"Precipitation: aperture change at $t=10^5$ s",
    )
    add_precipitation_comparison_legend(ax, velocity_loc="lower left", method_loc="lower right")


def precipitation_volume_timeseries(case_output_dir: Path) -> tuple[np.ndarray, np.ndarray]:
    path = case_output_dir / "raw_output/mineral_volume_timeseries.csv"
    if path.exists():
        data = np.loadtxt(path, delimiter=",", skiprows=1)
        if data.ndim == 1:
            data = data.reshape(1, -1)
        return data[:, 0], data[:, 3] * VOLUME_SCALE_FROM_SOURCE * 1.0e9

    rows: list[tuple[float, float]] = []
    for snapshot in sorted((case_output_dir / "raw_output").glob("DFN_step*.txt")):
        first_line = snapshot.read_text(encoding="utf-8").splitlines()[0]
        match = re.search(r"time=([0-9eE+.\-]+)", first_line)
        if not match:
            continue
        time_s = float(match.group(1))
        data = np.loadtxt(snapshot, comments="#", skiprows=2)
        if data.ndim == 1:
            data = data.reshape(1, -1)
        lengths = np.sqrt((data[:, 2] - data[:, 0]) ** 2 + (data[:, 3] - data[:, 1]) ** 2)
        delta_b = data[:, 4] - INITIAL_APERTURE_M
        precipitated_volume_m3 = -float(np.sum(2.0 * delta_b * lengths * THICKNESS_M))
        rows.append((time_s, precipitated_volume_m3 * 1.0e9))
    if not rows:
        raise FileNotFoundError(f"No precipitation volume time series or DFN snapshots found in {case_output_dir}")
    rows.sort(key=lambda item: item[0])
    time_s = np.array([row[0] for row in rows], dtype=float)
    precipitated_volume_mm3 = np.array([row[1] for row in rows], dtype=float)
    return time_s, precipitated_volume_mm3


def plot_precipitation_volume(ax: plt.Axes) -> None:
    rows = sorted(precipitation_rows(), key=lambda row: float(row["velocity_m_per_s"]), reverse=True)
    for row in rows:
        velocity = float(row["velocity_m_per_s"])
        time_s, precipitated_volume_mm3 = precipitation_volume_timeseries(Path(row["case_output_dir"]))
        time_s, precipitated_volume_mm3 = smooth_xy(time_s, precipitated_volume_mm3, points=500, sigma=1.5)
        ax.plot(time_s, precipitated_volume_mm3, color=PRECIPITATION_COLORS[velocity], lw=3.0, label=velocity_label(velocity))
    analytical_time_s = np.linspace(0.0, TOTAL_TIME_S, 501)
    for velocity in sorted(PRECIPITATION_COLORS, reverse=True):
        precipitated_volume_mm3 = analytical_precipitated_volume_timeseries(
            analytical_time_s,
            velocity,
        ) * 1.0e9
        ax.plot(
            analytical_time_s,
            precipitated_volume_mm3,
            color=PRECIPITATION_COLORS[velocity],
            lw=2.4,
            ls="--",
            label="_nolegend_",
        )
    for velocity, (time_s, precipitated_volume_mm3) in read_comsol_precipitation_volume_timeseries().items():
        if velocity not in PRECIPITATION_COLORS:
            continue
        ax.plot(
            time_s,
            precipitated_volume_mm3,
            color=COMSOL_COLORS.get(velocity, "0.2"),
            lw=2.2,
            ls=COMSOL_LINESTYLE,
            label="_nolegend_",
        )
    setup_axis(
        ax,
        xlabel="Simulation time [s]",
        ylabel=r"Precipitated volume [mm$^3$]",
        title="Cumulative gypsum precipitated volume",
    )
    ax.set_xlim(0.0, TOTAL_TIME_S)
    ax.set_ylim(0.0, 300.0)
    ax.set_yticks(np.arange(0.0, 301.0, 50.0))
    ax.yaxis.set_major_formatter(FuncFormatter(clean_number_tick))
    add_precipitation_comparison_legend(ax, velocity_loc="upper left", method_loc="lower right")


def main() -> None:
    export_analytical_profiles()
    export_analytical_precipitation_results()
    export_comsol_dissolution_profiles(read_comsol_dissolution_profiles())
    export_comsol_precipitation_profiles(read_comsol_precipitation_profiles())
    export_comsol_precipitation_volume_timeseries(read_comsol_precipitation_volume_timeseries())
    plot_analytical_aperture_profiles()
    plot_analytical_aperture_profiles(zoom_inlet=True)

    single_plots = [
        ("fig_delta_aperture_profile_t1e5_all_cases.png", plot_dissolution_aperture),
        ("fig_cumulative_dissolved_volume_timeseries.png", plot_dissolution_volume),
        ("fig_aperture_profile_n100-gypsum-precipitated.png", plot_precipitation_aperture),
        ("fig_gypsum_precipitated_volume_by_velocity_n100.png", plot_precipitation_volume),
    ]
    for name, plotter in single_plots:
        fig, ax = plt.subplots(figsize=(8.0, 5.0))
        plotter(ax)
        save_single(fig, name)

    fig, axes = plt.subplots(2, 2, figsize=(14.0, 9.2), sharex="col")
    plot_dissolution_aperture(axes[0, 0])
    plot_dissolution_volume(axes[0, 1])
    plot_precipitation_aperture(axes[1, 0])
    plot_precipitation_volume(axes[1, 1])
    for ax in (axes[0, 1], axes[1, 0], axes[1, 1]):
        remove_legends(ax)
    for ax in axes[0, :]:
        ax.set_xlabel("")
        ax.tick_params(axis="x", labelbottom=True)
    for ax in axes.flat:
        ax.set_title(ax.get_title(), fontsize=17, pad=8)
        ax.xaxis.label.set_size(16)
        ax.yaxis.label.set_size(16)
        ax.tick_params(axis="both", labelsize=14)
        style_legends(ax, fontsize=12, linewidth=2.4)
    fig.tight_layout()
    fig.subplots_adjust(hspace=0.28)
    for label, ax in [("a", axes[0, 0]), ("b", axes[0, 1]), ("c", axes[1, 0]), ("d", axes[1, 1])]:
        bbox = ax.get_position()
        fig.text(
            bbox.x0 - 0.020,
            bbox.y1 + 0.018,
            label,
            ha="left",
            va="bottom",
            fontsize=24,
            fontweight="bold",
        )
    fig.savefig(FIG_DIR / "fig1_benchmark_test_2x2.png", dpi=600)
    fig.savefig(FIG_DIR / "fig1_benchmark_test_2x2.pdf")
    plt.close(fig)


if __name__ == "__main__":
    main()
