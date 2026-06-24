#!/usr/bin/env python3
from __future__ import annotations

import csv
import json
import math
import os
import re
import shutil
import subprocess
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import curve_fit


REPO_ROOT = Path(__file__).resolve().parents[1]
INPUT_DIR = REPO_ROOT / "Input"
OUTPUT_DIR = REPO_ROOT / "Output"
EXECUTABLE = REPO_ROOT / "Code" / "Release" / "ReactiveTransportPart"
EXEC_CWD = REPO_ROOT / "Code" / "Release"
PHREEQC_ROOT = Path(os.environ.get("RST_PHREEQC_ROOT", "/home/zhouw/Documents/Codes/phreeqc-3.8.6-17100"))
PHREEQC_EXE = Path(os.environ.get("RST_PHREEQC_EXE", "/usr/local/bin/phreeqc"))
PHREEQC_DB = Path(os.environ.get("RST_PHREEQC_DB", str(PHREEQC_ROOT / "database" / "phreeqc.dat")))

TARGET_U = float(os.environ.get("RST_TARGET_U", "1.0e-6"))
PRESSURE_DROP_PA_OVERRIDE = os.environ.get("RST_PRESSURE_DROP_PA")
T_INJECTION = float(os.environ.get("RST_T_INJECTION", "1.0e6"))
T_TOTAL = float(os.environ.get("RST_T_TOTAL", str(T_INJECTION)))
CA_MMOL_PER_KGW = float(os.environ.get("RST_CA_MMOL_PER_KGW", "30.0"))
S6_MMOL_PER_KGW = float(os.environ.get("RST_S6_MMOL_PER_KGW", "30.0"))
REACTION_DT_OVERRIDE = os.environ.get("RST_REACTION_DT")
NB_PART = int(float(os.environ.get("RST_NB_PART", "1000000")))
BTC_NB_PART = int(float(os.environ.get("RST_BTC_NB_PART", str(NB_PART))))
BTC_T_MAX = float(os.environ.get("RST_BTC_T_MAX", "2.0e5"))
BTC_REACTION_DT = float(os.environ.get("RST_BTC_REACTION_DT", "5000"))
BTC_NT = int(float(os.environ.get("RST_BTC_NT", "500")))
CASE_FILTER = [item.strip() for item in os.environ.get("RST_CASES", "").split(",") if item.strip()]
DFN_OVERRIDE = os.environ.get("RST_DFN_OVERRIDE")
SKIP_INITIAL_BTC = os.environ.get("RST_SKIP_INITIAL_BTC", "0") == "1"
RESUME_EXISTING = os.environ.get("RST_RESUME_EXISTING", "0") == "1"
PHREEQC_REFERENCE_MODE = os.environ.get("RST_PHREEQC_REFERENCE_MODE", "total_initial_aoverv").strip().lower()
if PHREEQC_REFERENCE_MODE not in {"single_particle", "total_initial_aoverv"}:
    raise ValueError(
        "RST_PHREEQC_REFERENCE_MODE must be 'single_particle' or 'total_initial_aoverv'"
    )
RUN_TIMESTAMP = os.environ.get("RST_RUN_TIMESTAMP", datetime.now().strftime("%Y%m%d_%H%M%S"))
RUN_TAG_OVERRIDE = os.environ.get("RST_RUN_TAG")
SEGMENTATION_N = int(os.environ.get("RST_SEGMENTATION_N", "4"))
TARGET_U_LABEL = f"{TARGET_U:.0e}".replace("-", "m").replace("+", "").replace(".", "p")
T_INJECTION_LABEL = f"{T_INJECTION:.0e}".replace("-", "m").replace("+", "").replace(".", "p")
CA_LABEL = f"{CA_MMOL_PER_KGW:.0f}mmol"
S6_LABEL = f"{S6_MMOL_PER_KGW:.0f}mmol"
NP_LABEL = f"{NB_PART:.0e}".replace("-", "m").replace("+", "").replace(".", "p")
RUN_TAG = f"song_selected_10cm_total_injection_reference_volume_precipitation_u{TARGET_U_LABEL}_tinj{T_INJECTION_LABEL}_ca{CA_LABEL}_s6{S6_LABEL}_np{NP_LABEL}_{RUN_TIMESTAMP}"
if PRESSURE_DROP_PA_OVERRIDE is not None:
    PRESSURE_DROP_LABEL = f"{float(PRESSURE_DROP_PA_OVERRIDE):.0f}Pa"
    RUN_TAG = f"song_selected_10cm_total_injection_reference_volume_precipitation_dp{PRESSURE_DROP_LABEL}_tinj{T_INJECTION_LABEL}_ca{CA_LABEL}_s6{S6_LABEL}_np{NP_LABEL}_{RUN_TIMESTAMP}"
if REACTION_DT_OVERRIDE is not None:
    REACTION_DT_LABEL = f"{float(REACTION_DT_OVERRIDE):.0e}".replace("-", "m").replace("+", "").replace(".", "p")
    RUN_TAG = f"{RUN_TAG}_rdt{REACTION_DT_LABEL}"
if RUN_TAG_OVERRIDE:
    RUN_TAG = RUN_TAG_OVERRIDE
RUN_ROOT = OUTPUT_DIR / RUN_TAG
PHREEQC_DIR = RUN_ROOT / "phreeqc"
PT_DIR = RUN_ROOT / "pt_cases"
BTC_DIR = RUN_ROOT / "btc_cases"
FIG_DIR = RUN_ROOT / "figures"
VALIDATION_DIR = RUN_ROOT / "validation"
NEW_INPUT_DIR = RUN_ROOT / "new_inputs"
ORIGINAL_INPUT_DIR = RUN_ROOT / "copied_original_inputs"
SNAPSHOT_DIR = RUN_ROOT / "scripts_snapshot"

CASES = {
    "p9_a1p5": "song_selected_10cm/p9_a1p5/p9_a1p5_raw_filemode.txt",
    "p12_a2p0": "song_selected_10cm/p12_a2p0/p12_a2p0_raw_filemode.txt",
    "p16_a2p5": "song_selected_10cm/p16_a2p5/p16_a2p5_raw_filemode.txt",
}
if CASE_FILTER:
    unknown_cases = sorted(set(CASE_FILTER) - set(CASES))
    if unknown_cases:
        raise ValueError(f"Unknown RST_CASES entries: {unknown_cases}")
    CASES = {case: CASES[case] for case in CASE_FILTER}
if DFN_OVERRIDE is not None:
    if len(CASES) != 1:
        raise ValueError("RST_DFN_OVERRIDE requires exactly one selected case via RST_CASES")
    only_case = next(iter(CASES))
    CASES[only_case] = DFN_OVERRIDE

CASE_DISPLAY_NAMES = {
    "p9_a1p5": "DFN 1",
    "p12_a2p0": "DFN 2",
    "p16_a2p5": "DFN 3",
}

BTC_INJECTION_TIME = 0.0
T_MIN = 1.0e-1
NT = 200
PROBA_TRANSFER = 0.05
SIMU_OPTION = 0
SEED = 1
BASE_HEAD_DROP = 1.0e-2
WATER_DENSITY_KG_PER_M3 = 1000.0
GRAVITY_M_PER_S2 = 9.81
LENGTH = 0.1
DOMAIN_LY = 0.1
DM = 1.0e-10
POROSITY = 0.05
THICKNESS = 1.0

GYPSUM_PRECIP_KP_MOL_PER_M2_PER_S = 1.0e-7
GYPSUM_PRECIP_ORDER = 2.0
GYPSUM_MOLAR_VOLUME_M3_PER_MOL = 7.39e-5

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


@dataclass
class CaseSetup:
    case: str
    dfn_rel: str
    domain_name: str
    sim_name: str
    precheck_file_names: Path
    run_file_names: Path
    head_drop: float
    diagnostics: dict[str, float]
    vref_m3: float
    q_in_m3_per_s: float
    a_ref_m2: float
    reaction_dt: float
    total_vref_m3: float
    particle_surface_area_m2: float
    initial_mean_aperture_m: float
    reference_mode: str


@dataclass
class FitResult:
    a1_m3: float
    k1_s_inv: float
    a2_m3: float
    k2_s_inv: float
    rmse_m3: float
    r2: float
    fit_curve_csv: Path
    pqi: Path
    pqo: Path
    sel: Path


def ensure_dirs() -> None:
    for path in [
        RUN_ROOT,
        PHREEQC_DIR,
        PT_DIR,
        BTC_DIR,
        FIG_DIR,
        VALIDATION_DIR,
        ORIGINAL_INPUT_DIR,
        SNAPSHOT_DIR,
        NEW_INPUT_DIR / "Domain_files",
        NEW_INPUT_DIR / "Simulation_files",
        NEW_INPUT_DIR / "DFN_files",
        NEW_INPUT_DIR / "file_names",
        INPUT_DIR / "Domain_files",
        INPUT_DIR / "Simulation_files",
    ]:
        path.mkdir(parents=True, exist_ok=True)


def clean_main_output() -> None:
    patterns = [
        "DFN_step*.txt",
        "particle_positions_t*.csv",
        "DFN.txt",
        "DFN_aperture_delta.txt",
        "DFN_init.txt",
        "DFN_raw.txt",
        "mineral_volume_timeseries.csv",
        "cdf.txt",
        "pdf.txt",
        "initial_transport_diagnostics.txt",
    ]
    for pattern in patterns:
        for path in OUTPUT_DIR.glob(pattern):
            path.unlink()


def copy_main_output(target_dir: Path) -> None:
    if target_dir.exists():
        shutil.rmtree(target_dir)
    target_dir.mkdir(parents=True, exist_ok=True)
    for pattern in [
        "DFN_step*.txt",
        "particle_positions_t*.csv",
        "DFN.txt",
        "DFN_aperture_delta.txt",
        "DFN_init.txt",
        "DFN_raw.txt",
        "mineral_volume_timeseries.csv",
        "cdf.txt",
        "pdf.txt",
        "initial_transport_diagnostics.txt",
    ]:
        for path in OUTPUT_DIR.glob(pattern):
            shutil.copy2(path, target_dir / path.name)


def copy_input_file(category: str, name: str, destination: Path) -> None:
    source = INPUT_DIR / category / name
    if not source.exists():
        source = NEW_INPUT_DIR / category / name
    shutil.copy2(source, destination)


def copy_context() -> None:
    shutil.copy2(__file__, SNAPSHOT_DIR / Path(__file__).name)
    for rel in [
        "Code/src/Transport/Transport.cpp",
        "Code/src/Chemistry/Chemistry.cpp",
        "Code/src/Chemistry/Chemistry.h",
        "Code/src/PERFORM.cpp",
    ]:
        shutil.copy2(REPO_ROOT / rel, SNAPSHOT_DIR / Path(rel).name)
    for rel in CASES.values():
        src = INPUT_DIR / "DFN_files" / rel
        dst = ORIGINAL_INPUT_DIR / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)


def read_filemode_dfn(path: Path) -> np.ndarray:
    data = np.loadtxt(path, skiprows=2)
    if data.ndim == 1:
        data = data.reshape(1, -1)
    return data


def length_weighted_mean_aperture(data: np.ndarray) -> float:
    lengths = np.sqrt((data[:, 2] - data[:, 0]) ** 2 + (data[:, 3] - data[:, 1]) ** 2)
    total_length = float(np.sum(lengths))
    if total_length <= 0.0:
        raise ValueError("Cannot compute mean aperture from zero-length DFN")
    return float(np.sum(lengths * data[:, 4]) / total_length)


def reference_volume_and_area(
    *,
    particle_vref: float,
    total_vref: float,
    mean_aperture_m: float,
) -> tuple[float, float, float]:
    particle_area = 2.0 * particle_vref ** (2.0 / 3.0)
    if PHREEQC_REFERENCE_MODE == "single_particle":
        return particle_vref, particle_area, particle_area
    if mean_aperture_m <= 0.0:
        raise ValueError(f"Initial mean aperture must be positive, got {mean_aperture_m}")
    return total_vref, total_vref * 2.0 / mean_aperture_m, particle_area


def write_filemode_dfn(path: Path, data: np.ndarray) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="ascii") as f:
        f.write("file\n")
        f.write(f"{data.shape[0]}\n")
        for row in data:
            f.write(
                f"{row[0]:.12e} {row[1]:.12e} {row[2]:.12e} "
                f"{row[3]:.12e} {row[4]:.12e}\n"
            )


def segment_dfn(data: np.ndarray, n: int) -> np.ndarray:
    if n <= 1:
        return data.copy()
    segmented: list[list[float]] = []
    for x1, y1, x2, y2, aperture in data[:, :5]:
        for i in range(n):
            left = i / n
            right = (i + 1) / n
            segmented.append(
                [
                    x1 + (x2 - x1) * left,
                    y1 + (y2 - y1) * left,
                    x1 + (x2 - x1) * right,
                    y1 + (y2 - y1) * right,
                    aperture,
                ]
            )
    return np.asarray(segmented, dtype=float)


def build_segmented_case_inputs() -> None:
    if SEGMENTATION_N <= 1:
        return
    generated_root_rel = Path("manuscript_generated") / RUN_TAG / f"seg_n{SEGMENTATION_N}"
    for case, dfn_rel in list(CASES.items()):
        src = INPUT_DIR / "DFN_files" / dfn_rel
        segmented = segment_dfn(read_filemode_dfn(src), SEGMENTATION_N)
        dst_rel = generated_root_rel / f"{case}_raw_filemode_seg_n{SEGMENTATION_N}.txt"
        dst = INPUT_DIR / "DFN_files" / dst_rel
        write_filemode_dfn(dst, segmented)
        CASES[case] = str(dst_rel)


def write_domain(name: str, head_drop: float) -> str:
    path = INPUT_DIR / "Domain_files" / name
    path.write_text(
        f"{LENGTH:.12e} {DOMAIN_LY:.12e}\n"
        f"{DM:.12e} {POROSITY:.12e}\n"
        f"{head_drop:.12e} 0.0\n",
        encoding="ascii",
    )
    shutil.copy2(path, NEW_INPUT_DIR / "Domain_files" / name)
    return name


def write_simulation(
    name: str,
    vref_m3: float,
    reaction_dt: float,
    mode: int,
    injection_time: float = T_INJECTION,
    nb_part: int = NB_PART,
    t_total: float = T_TOTAL,
    nt: int = NT,
) -> str:
    path = INPUT_DIR / "Simulation_files" / name
    output_interval = max(t_total / 10.0, 1.0)
    path.write_text(
        f"{nb_part}\n"
        f"{PROBA_TRANSFER}\n"
        f"{SIMU_OPTION}\n"
        f"{T_MIN:.12e}\n"
        f"{t_total:.12e}\n"
        f"{nt}\n"
        f"{SEED}\n"
        f"{injection_time:.12e}\n"
        f"{output_interval:.12e}\n"
        f"{reaction_dt:.12e}\n"
        f"{vref_m3:.12e}\n"
        f"{THICKNESS:.12e}\n"
        f"{mode}\n",
        encoding="ascii",
    )
    shutil.copy2(path, NEW_INPUT_DIR / "Simulation_files" / name)
    return name


def write_file_names(label: str, domain_name: str, sim_name: str, dfn_name: str) -> Path:
    path = NEW_INPUT_DIR / "file_names" / f"{label}.txt"
    path.write_text("\n".join([domain_name, sim_name, dfn_name]) + "\n", encoding="ascii")
    return path


def run_executable(file_names: Path, log_path: Path, env_updates: dict[str, str] | None = None) -> None:
    clean_main_output()
    env = dict(os.environ)
    env.update(env_updates or {})
    completed = subprocess.run(
        [str(EXECUTABLE), str(file_names)],
        cwd=EXEC_CWD,
        text=True,
        capture_output=True,
        check=False,
        env=env,
    )
    log_path.parent.mkdir(parents=True, exist_ok=True)
    log_path.write_text(completed.stdout + "\n\n[stderr]\n" + completed.stderr, encoding="utf-8")
    if completed.returncode != 0:
        raise RuntimeError(f"ReactiveTransportPart failed for {file_names}; see {log_path}")


def parse_diagnostics(path: Path) -> dict[str, float]:
    values: dict[str, float] = {}
    for line in path.read_text(encoding="ascii").splitlines():
        parts = line.split()
        if len(parts) == 2 and parts[0] != "initial_transport_diagnostics":
            values[parts[0]] = float(parts[1])
    return values


def calibrate_case(case: str, dfn_rel: str) -> CaseSetup:
    if PRESSURE_DROP_PA_OVERRIDE is not None:
        head_drop = float(PRESSURE_DROP_PA_OVERRIDE) / (WATER_DENSITY_KG_PER_M3 * GRAVITY_M_PER_S2)
        domain = write_domain(f"{RUN_TAG}_{case}_domain.txt", head_drop)
        precheck_sim = write_simulation(f"{RUN_TAG}_{case}_precheck_sim.txt", 1.0, 1.0e4, 1)
        precheck_names = write_file_names(f"{case}_precheck", domain, precheck_sim, dfn_rel)
        precheck_log = RUN_ROOT / "precheck" / case / "fixed_pressure_precheck.log"
        run_executable(
            precheck_names,
            precheck_log,
            {"RST_USE_VP_WIDTH_CORRECTION": "0", "RST_USE_EFFECTIVE_DIFFUSION_HEIGHT_FACTOR": "0"},
        )
        diag = parse_diagnostics(OUTPUT_DIR / "initial_transport_diagnostics.txt")
        total_vref = diag["inlet_flux_total"] * T_INJECTION
        particle_vref = diag["particle_volume"]
        q_in = diag["inlet_flux_total"]
        mean_aperture = length_weighted_mean_aperture(read_filemode_dfn(INPUT_DIR / "DFN_files" / dfn_rel))
        vref_m3, a_ref, particle_area = reference_volume_and_area(
            particle_vref=particle_vref,
            total_vref=total_vref,
            mean_aperture_m=mean_aperture,
        )
        if REACTION_DT_OVERRIDE is not None:
            reaction_dt = float(REACTION_DT_OVERRIDE)
        else:
            reaction_dt = max(diag["estimated_domain_crossing_time"] / 100.0, 1.0)
        sim = write_simulation(f"{RUN_TAG}_{case}_sim.txt", vref_m3, reaction_dt, 2)
        run_names = write_file_names(f"{case}_rtm", domain, sim, dfn_rel)
        return CaseSetup(
            case,
            dfn_rel,
            domain,
            sim,
            precheck_names,
            run_names,
            head_drop,
            diag,
            vref_m3,
            q_in,
            a_ref,
            reaction_dt,
            total_vref,
            particle_area,
            mean_aperture,
            PHREEQC_REFERENCE_MODE,
        )

    base_domain = write_domain(f"{RUN_TAG}_{case}_base_domain.txt", BASE_HEAD_DROP)
    base_sim = write_simulation(f"{RUN_TAG}_{case}_base_precheck_sim.txt", 1.0, 1.0e4, 1)
    base_names = write_file_names(f"{case}_base_precheck", base_domain, base_sim, dfn_rel)
    base_log = RUN_ROOT / "precheck" / case / "base_precheck.log"
    run_executable(
        base_names,
        base_log,
        {"RST_USE_VP_WIDTH_CORRECTION": "0", "RST_USE_EFFECTIVE_DIFFUSION_HEIGHT_FACTOR": "0"},
    )
    base_diag = parse_diagnostics(OUTPUT_DIR / "initial_transport_diagnostics.txt")
    base_mean_u = base_diag["length_weighted_mean_velocity"]
    if base_mean_u <= 0.0:
        raise RuntimeError(f"Non-positive base mean velocity for {case}")
    head_drop = BASE_HEAD_DROP * TARGET_U / base_mean_u

    domain = write_domain(f"{RUN_TAG}_{case}_domain.txt", head_drop)
    precheck_sim = write_simulation(f"{RUN_TAG}_{case}_precheck_sim.txt", 1.0, 1.0e4, 1)
    precheck_names = write_file_names(f"{case}_precheck", domain, precheck_sim, dfn_rel)
    precheck_log = RUN_ROOT / "precheck" / case / "calibrated_precheck.log"
    run_executable(
        precheck_names,
        precheck_log,
        {"RST_USE_VP_WIDTH_CORRECTION": "0", "RST_USE_EFFECTIVE_DIFFUSION_HEIGHT_FACTOR": "0"},
    )
    diag = parse_diagnostics(OUTPUT_DIR / "initial_transport_diagnostics.txt")
    total_vref = diag["inlet_flux_total"] * T_INJECTION
    particle_vref = diag["particle_volume"]
    q_in = diag["inlet_flux_total"]
    mean_aperture = length_weighted_mean_aperture(read_filemode_dfn(INPUT_DIR / "DFN_files" / dfn_rel))
    vref_m3, a_ref, particle_area = reference_volume_and_area(
        particle_vref=particle_vref,
        total_vref=total_vref,
        mean_aperture_m=mean_aperture,
    )
    if REACTION_DT_OVERRIDE is not None:
        reaction_dt = float(REACTION_DT_OVERRIDE)
    else:
        reaction_dt = max(diag["estimated_domain_crossing_time"] / 100.0, 1.0)
    sim = write_simulation(f"{RUN_TAG}_{case}_sim.txt", vref_m3, reaction_dt, 2)
    run_names = write_file_names(f"{case}_rtm", domain, sim, dfn_rel)
    return CaseSetup(
        case,
        dfn_rel,
        domain,
        sim,
        precheck_names,
        run_names,
        head_drop,
        diag,
        vref_m3,
        q_in,
        a_ref,
        reaction_dt,
        total_vref,
        particle_area,
        mean_aperture,
        PHREEQC_REFERENCE_MODE,
    )


def phreeqc_steps(max_time: float) -> list[float]:
    targets = [1, 2, 3, 5, 8]
    for exponent in range(1, 7):
        for coeff in [1, 2, 3, 5, 8]:
            targets.append(coeff * 10.0**exponent)
    targets.append(max_time)
    filtered = sorted({float(t) for t in targets if 0.0 < t <= max_time})
    increments: list[float] = []
    prev = 0.0
    for t in filtered:
        increments.append(t - prev)
        prev = t
    return increments


def generate_phreeqc_input(setup: CaseSetup) -> tuple[Path, Path, Path]:
    case_dir = PHREEQC_DIR / setup.case
    case_dir.mkdir(parents=True, exist_ok=True)
    pqi = case_dir / f"{setup.case}.pqi"
    pqo = case_dir / f"{setup.case}.pqo"
    sel = case_dir / f"{setup.case}.sel"
    steps = " ".join(f"{step:g}" for step in phreeqc_steps(T_TOTAL))
    water_kg = setup.vref_m3 * 1000.0
    a_ref_cm2 = setup.a_ref_m2 * 1.0e4
    if setup.reference_mode == "total_initial_aoverv":
        title_mode = "total-injection initial-A/V reference"
        vref_comment = f"# V_ref = V_total = Q_in * t_injection = {setup.vref_m3:.12e} m3"
        area_comment = (
            "# A_ref = V_ref * 2 / b_mean_initial = "
            f"{setup.a_ref_m2:.12e} m2 = {a_ref_cm2:.12e} cm2"
        )
    else:
        title_mode = "single-particle reference"
        vref_comment = f"# V_ref = V_particle = {setup.vref_m3:.12e} m3"
        area_comment = (
            "# A_ref = A_particle = 2 * V_particle^(2/3) = "
            f"{setup.a_ref_m2:.12e} m2 = {a_ref_cm2:.12e} cm2"
        )
    text = f"""TITLE Song selected 10cm {setup.case}: {title_mode} gypsum precipitation
{vref_comment}
# V_total = Q_in * t_injection = {setup.total_vref_m3:.12e} m3
# Q_in  = {setup.q_in_m3_per_s:.12e} m3/s
# b_mean_initial = {setup.initial_mean_aperture_m:.12e} m
{area_comment}
# rate = -kp * A * (SR("Gypsum") - 1)^n

SOLUTION 1 Supersaturated Ca-SO4 water
    temp    25.0
    units   mmol/kgw
    pH      7.0 charge
    Ca      {CA_MMOL_PER_KGW:.12e}
    S(6)    {S6_MMOL_PER_KGW:.12e}
    -water  {water_kg:.12e}

RATES
Gypsum
-start
  10 omega = SR("Gypsum")
  20 IF omega <= 1 THEN SAVE 0 : END
  30 A = PARM(1)
  40 kp = PARM(2)
  50 n = PARM(3)
  60 rate = -kp * A * (omega - 1)^n
  80 SAVE rate * TIME
-end

KINETICS 1
Gypsum
    -m      0.0
    -m0     0.0
    -parms  {setup.a_ref_m2:.12e}  {GYPSUM_PRECIP_KP_MOL_PER_M2_PER_S:.12e}  {GYPSUM_PRECIP_ORDER:.12e}
    -tol    1e-8
    -steps  {steps}
    -cvode  true

INCREMENTAL_REACTIONS true

SELECTED_OUTPUT
    -file                {sel.name}
    -reset               false
    -totals              Ca S(6)
    -kinetics            Gypsum
    -saturation_indices  Gypsum

USER_PUNCH
    -headings Time_s pH SI_Gypsum SR_Gypsum V_Precip_cm3 DV_ref_m3
-start
  10 PUNCH TOTAL_TIME
  20 PUNCH -LA("H+")
  30 PUNCH SI("Gypsum")
  40 PUNCH SR("Gypsum")
  50 v_precip = KIN("Gypsum") * 73.9
  60 PUNCH v_precip
  70 PUNCH -v_precip * 1e-6
-end
END
"""
    pqi.write_text(text, encoding="utf-8")
    return pqi, pqo, sel


def run_phreeqc(pqi: Path, pqo: Path) -> None:
    completed = subprocess.run(
        [str(PHREEQC_EXE), str(pqi), str(pqo), str(PHREEQC_DB)],
        cwd=pqi.parent,
        text=True,
        capture_output=True,
        check=False,
    )
    (pqi.parent / "phreeqc_run.log").write_text(completed.stdout + "\n\n[stderr]\n" + completed.stderr, encoding="utf-8")
    if completed.returncode != 0:
        raise RuntimeError(f"PHREEQC failed for {pqi}")


def parse_selected_output(sel: Path) -> dict[str, np.ndarray]:
    lines = [line.strip() for line in sel.read_text(encoding="utf-8").splitlines() if line.strip()]
    header = lines[0].split()
    rows: list[list[float]] = []
    for line in lines[1:]:
        parts = line.split()
        if len(parts) != len(header):
            continue
        try:
            rows.append([float(x) for x in parts])
        except ValueError:
            continue
    arr = np.array(rows, dtype=float)
    if arr.ndim != 2 or arr.shape[0] == 0:
        raise RuntimeError(f"No numeric PHREEQC selected output in {sel}")
    return {name: arr[:, idx] for idx, name in enumerate(header)}


def double_exp(t: np.ndarray, a1_abs: float, k1: float, a2_abs: float, k2: float) -> np.ndarray:
    return a1_abs * (1.0 - np.exp(-k1 * t)) + a2_abs * (1.0 - np.exp(-k2 * t))


def fit_reference_curve(setup: CaseSetup, pqi: Path, pqo: Path, sel: Path) -> FitResult:
    data = parse_selected_output(sel)
    t = data["Time_s"]
    signed_dv = data["DV_ref_m3"]
    precip = np.maximum(-signed_dv, 0.0)
    mask = (t > 0.0) & (t <= T_TOTAL) & np.isfinite(t) & np.isfinite(precip)
    t_fit = t[mask]
    y_fit = precip[mask]
    y_scale = max(float(np.max(y_fit)), 1.0e-30)
    guesses = [
        [0.8, 1.0e-4, 0.2, 1.0e-6],
        [0.5, 1.0e-5, 0.5, 1.0e-7],
        [0.95, 1.0e-3, 0.05, 1.0e-5],
        [0.2, 1.0e-6, 0.8, 1.0e-4],
    ]
    best: tuple[float, np.ndarray] | None = None
    for guess in guesses:
        try:
            popt, _ = curve_fit(
                double_exp,
                t_fit,
                y_fit / y_scale,
                p0=guess,
                bounds=([0.0, 0.0, 0.0, 0.0], [np.inf, np.inf, np.inf, np.inf]),
                maxfev=500000,
            )
        except RuntimeError:
            continue
        pred = double_exp(t_fit, *popt) * y_scale
        rmse = float(np.sqrt(np.mean((pred - y_fit) ** 2)))
        if best is None or rmse < best[0]:
            best = (rmse, popt)
    if best is None:
        raise RuntimeError(f"Fit failed for {setup.case}")
    popt = best[1]
    a1 = -float(popt[0]) * y_scale
    k1 = float(popt[1])
    a2 = -float(popt[2]) * y_scale
    k2 = float(popt[3])
    signed_fit = a1 * (1.0 - np.exp(-k1 * t_fit)) + a2 * (1.0 - np.exp(-k2 * t_fit))
    signed_target = -y_fit
    rmse = float(np.sqrt(np.mean((signed_fit - signed_target) ** 2)))
    denom = float(np.sum((signed_target - np.mean(signed_target)) ** 2))
    r2 = 1.0 - float(np.sum((signed_fit - signed_target) ** 2)) / denom if denom > 0.0 else 1.0
    csv_path = PHREEQC_DIR / setup.case / f"{setup.case}_fit_curve.csv"
    with csv_path.open("w", newline="", encoding="ascii") as f:
        writer = csv.writer(f)
        writer.writerow(["Time_s", "DV_phreeqc_m3", "DV_fit_m3", "Precipitated_Gypsum_m3"])
        for row in zip(t_fit, signed_target, signed_fit, y_fit):
            writer.writerow([f"{row[0]:.12e}", f"{row[1]:.12e}", f"{row[2]:.12e}", f"{row[3]:.12e}"])
    coeff_path = PHREEQC_DIR / setup.case / f"{setup.case}_fit_coefficients.json"
    coeff_path.write_text(
        json.dumps(
            {
                "A1_m3": a1,
                "k1_s_inv": k1,
                "A2_m3": a2,
                "k2_s_inv": k2,
                "rmse_m3": rmse,
                "r2": r2,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    return FitResult(a1, k1, a2, k2, rmse, r2, csv_path, pqi, pqo, sel)


def run_rtm(setup: CaseSetup, fit: FitResult) -> Path:
    case_dir = PT_DIR / setup.case
    raw_dir = case_dir / "raw_output"
    if RESUME_EXISTING and (raw_dir / "DFN_aperture_delta.txt").exists():
        print(f"[resume rtm] {setup.case}: using {raw_dir}", flush=True)
        return case_dir
    env = {
        "RST_CHEM_MODE": "custom_delta_v",
        "RST_DELTA_V_A1": f"{fit.a1_m3:.16e}",
        "RST_DELTA_V_K1": f"{fit.k1_s_inv:.16e}",
        "RST_DELTA_V_A2": f"{fit.a2_m3:.16e}",
        "RST_DELTA_V_K2": f"{fit.k2_s_inv:.16e}",
        "RST_DELTA_V_L": "0.0",
        "RST_DELTA_V_VREF": f"{setup.vref_m3:.16e}",
        "RST_FRACTURE_THICKNESS": f"{THICKNESS:.16e}",
        "RST_USE_VP_WIDTH_CORRECTION": "0",
        "RST_USE_EFFECTIVE_DIFFUSION_HEIGHT_FACTOR": "0",
        "RST_STORE_ARRIVAL_TIMES": os.environ.get("RST_RTM_STORE_ARRIVAL_TIMES", "1"),
    }
    run_executable(setup.run_file_names, case_dir / "run.log", env)
    copy_main_output(case_dir / "raw_output")
    input_dir = case_dir / "input"
    input_dir.mkdir(parents=True, exist_ok=True)
    copy_input_file("Domain_files", setup.domain_name, input_dir / setup.domain_name)
    copy_input_file("Simulation_files", setup.sim_name, input_dir / setup.sim_name)
    shutil.copy2(INPUT_DIR / "DFN_files" / setup.dfn_rel, input_dir / Path(setup.dfn_rel).name)
    shutil.copy2(setup.run_file_names, input_dir / "File_names.txt")
    return case_dir


def write_final_dfn_from_delta(setup: CaseSetup, raw_dir: Path) -> str:
    data = np.loadtxt(raw_dir / "DFN_aperture_delta.txt", comments="#")
    if data.ndim == 1:
        data = data.reshape(1, -1)
    name = f"{RUN_TAG}_{setup.case}_final_geometry.txt"
    path = INPUT_DIR / "DFN_files" / name
    with path.open("w", encoding="ascii") as f:
        f.write("file\n")
        f.write(f"{data.shape[0]}\n")
        for row in data:
            f.write(f"{row[0]:.12e} {row[1]:.12e} {row[2]:.12e} {row[3]:.12e} {row[4]:.12e}\n")
    shutil.copy2(path, NEW_INPUT_DIR / "DFN_files" / name)
    return name


def run_btc(setup: CaseSetup, dfn_name: str, label: str) -> Path:
    case_dir = BTC_DIR / setup.case / label
    raw_dir = case_dir / "raw_output"
    if RESUME_EXISTING and (raw_dir / "cdf.txt").exists() and (raw_dir / "pdf.txt").exists():
        print(f"[resume btc {label}] {setup.case}: using {raw_dir}", flush=True)
        return case_dir
    sim_name = write_simulation(
        f"{RUN_TAG}_{setup.case}_{label}_btc_sim.txt",
        setup.vref_m3,
        BTC_REACTION_DT,
        2,
        injection_time=BTC_INJECTION_TIME,
        nb_part=BTC_NB_PART,
        t_total=BTC_T_MAX,
        nt=BTC_NT,
    )
    names = write_file_names(f"{setup.case}_{label}_btc", setup.domain_name, sim_name, dfn_name)
    env = {
        "RST_CHEM_MODE": "custom_delta_v",
        "RST_DELTA_V_A1": "0.0",
        "RST_DELTA_V_K1": "0.0",
        "RST_DELTA_V_A2": "0.0",
        "RST_DELTA_V_K2": "0.0",
        "RST_DELTA_V_L": "0.0",
        "RST_DELTA_V_VREF": f"{setup.vref_m3:.16e}",
        "RST_FRACTURE_THICKNESS": f"{THICKNESS:.16e}",
        "RST_USE_VP_WIDTH_CORRECTION": "0",
        "RST_USE_EFFECTIVE_DIFFUSION_HEIGHT_FACTOR": "0",
        "RST_STORE_ARRIVAL_TIMES": "1",
    }
    run_executable(names, case_dir / "run.log", env)
    copy_main_output(case_dir / "raw_output")
    input_dir = case_dir / "input"
    input_dir.mkdir(parents=True, exist_ok=True)
    copy_input_file("Domain_files", setup.domain_name, input_dir / setup.domain_name)
    copy_input_file("Simulation_files", sim_name, input_dir / sim_name)
    copy_input_file("DFN_files", dfn_name, input_dir / Path(dfn_name).name)
    shutil.copy2(names, input_dir / "File_names.txt")
    return case_dir


def load_dfn_file(path: Path) -> np.ndarray:
    data = np.loadtxt(path, skiprows=2)
    if data.ndim == 1:
        data = data.reshape(1, -1)
    return data


def load_aperture_delta(path: Path) -> np.ndarray:
    data = np.loadtxt(path, comments="#")
    if data.ndim == 1:
        data = data.reshape(1, -1)
    return data


def load_snapshots(raw_dir: Path) -> list[tuple[float, np.ndarray]]:
    out = []
    for path in sorted(raw_dir.glob("DFN_step*.txt")):
        header = path.read_text(encoding="utf-8", errors="ignore").splitlines()[0]
        match = re.search(r"time=([0-9eE+.\-]+)", header)
        if not match:
            continue
        data = np.loadtxt(path, comments="#", skiprows=2)
        if data.ndim == 1:
            data = data.reshape(1, -1)
        out.append((float(match.group(1)), data))
    out.sort(key=lambda item: item[0])
    return out


def write_summary(setups: list[CaseSetup], fits: dict[str, FitResult], pt_dirs: dict[str, Path]) -> list[dict[str, object]]:
    rows = []
    for setup in setups:
        raw_dir = pt_dirs[setup.case] / "raw_output"
        final = load_aperture_delta(raw_dir / "DFN_aperture_delta.txt")
        lengths = np.sqrt((final[:, 2] - final[:, 0]) ** 2 + (final[:, 3] - final[:, 1]) ** 2)
        mineral_change = float(np.sum(2.0 * final[:, 6] * lengths * THICKNESS))
        fit = fits[setup.case]
        rows.append(
            {
                "case": setup.case,
                "pressure_drop_pa": float(PRESSURE_DROP_PA_OVERRIDE) if PRESSURE_DROP_PA_OVERRIDE is not None else "",
                "target_velocity_m_per_s": TARGET_U,
                "calibrated_mean_velocity_m_per_s": setup.diagnostics["length_weighted_mean_velocity"],
                "head_drop_m": setup.head_drop,
                "q_in_m3_per_s": setup.q_in_m3_per_s,
                "injection_duration_s": T_INJECTION,
                "vref_m3": setup.vref_m3,
                "total_injection_vref_m3": setup.total_vref_m3,
                "phreeqc_reference_mode": setup.reference_mode,
                "initial_mean_aperture_m": setup.initial_mean_aperture_m,
                "a_ref_over_vref_1_per_m": setup.a_ref_m2 / setup.vref_m3 if setup.vref_m3 > 0.0 else "",
                "nb_part": NB_PART,
                "particle_time_share_s": setup.diagnostics["particle_time_share"],
                "particle_volume_m3": setup.diagnostics["particle_volume"],
                "sum_particle_volume_m3": setup.diagnostics["particle_volume"] * (NB_PART - 1),
                "active_total_length_m": setup.diagnostics["active_total_length"],
                "a_ref_m2": setup.a_ref_m2,
                "particle_surface_area_m2": setup.particle_surface_area_m2,
                "reaction_dt_s": setup.reaction_dt,
                "fit_a1_m3": fit.a1_m3,
                "fit_k1_s_inv": fit.k1_s_inv,
                "fit_a2_m3": fit.a2_m3,
                "fit_k2_s_inv": fit.k2_s_inv,
                "fit_rmse_m3": fit.rmse_m3,
                "fit_r2": fit.r2,
                "mineral_volume_change_m3": mineral_change,
                "precipitated_volume_m3": max(-mineral_change, 0.0),
                "min_delta_aperture_um": float(np.min(final[:, 6]) * 1.0e6),
                "mean_delta_aperture_um": float(np.mean(final[:, 6]) * 1.0e6),
                "pt_output_dir": str(pt_dirs[setup.case]),
                "phreeqc_input": str(fit.pqi),
                "phreeqc_output": str(fit.pqo),
                "phreeqc_selected_output": str(fit.sel),
                "fit_curve_csv": str(fit.fit_curve_csv),
            }
        )
    write_csv(RUN_ROOT / "summary.csv", rows)
    return rows


def write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def color(index: int, total: int) -> tuple[float, float, float, float]:
    cmap = plt.get_cmap("coolwarm")
    value = 0.0 if total <= 1 else index / (total - 1)
    return cmap(value)


def display_case(case: object) -> str:
    return CASE_DISPLAY_NAMES.get(str(case), str(case))


BTC_INITIAL_COLOR = "#4C78A8"
BTC_FINAL_COLOR = "#F28E2B"


def plot_figures(summary_rows: list[dict[str, object]], pt_dirs: dict[str, Path], btc_dirs: dict[tuple[str, str], Path]) -> None:
    sorted_rows = sorted(summary_rows, key=lambda r: str(r["case"]))

    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    for idx, row in enumerate(sorted_rows):
        curve = np.loadtxt(row["fit_curve_csv"], delimiter=",", skiprows=1)
        if curve.ndim == 1:
            curve = curve.reshape(1, -1)
        ax.plot(curve[:, 0], curve[:, 1] * 1.0e9, color=color(idx, len(sorted_rows)), lw=2.2, label=display_case(row["case"]))
    ax.set_xscale("log")
    ax.set_xlabel("Reaction time [s]")
    ax.set_ylabel(r"$F_{ref}(t)$ [mm$^3$]")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig_phreeqc_reference_curves.png", dpi=240)
    plt.close(fig)

    fig, axes = plt.subplots(1, len(sorted_rows), figsize=(5.2 * len(sorted_rows), 4.2), squeeze=False)
    for idx, row in enumerate(sorted_rows):
        ax = axes[0, idx]
        curve = np.loadtxt(row["fit_curve_csv"], delimiter=",", skiprows=1)
        if curve.ndim == 1:
            curve = curve.reshape(1, -1)
        ax.plot(curve[:, 0], curve[:, 1] * 1.0e9, "o", color="#F28E2B", ms=4, label="PHREEQC")
        ax.plot(curve[:, 0], curve[:, 2] * 1.0e9, "-", color="#3A3A3A", lw=2.3, label="Fit")
        ax.set_xscale("log")
        ax.set_title(f"{display_case(row['case'])}, u={TARGET_U:.0e} m/s")
        ax.set_xlabel("Reaction time [s]")
        if idx == 0:
            ax.set_ylabel(r"$F_{ref}(t)$ [mm$^3$]")
        ax.grid(True, which="both", alpha=0.25)
        ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig_phreeqc_data_vs_fit.png", dpi=240)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    for idx, row in enumerate(sorted_rows):
        final = load_aperture_delta(pt_dirs[row["case"]] / "raw_output" / "DFN_aperture_delta.txt")
        x_mid = 0.5 * (final[:, 0] + final[:, 2]) * 100.0 + 5.0
        ax.scatter(x_mid, final[:, 6] * 1.0e6, s=9, color=color(idx, len(sorted_rows)), label=display_case(row["case"]), alpha=0.8)
    ax.set_xlabel("x [cm]")
    ax.set_ylabel("Aperture change [µm]")
    ax.grid(True, alpha=0.25)
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig_final_aperture_change_profile.png", dpi=240)
    plt.close(fig)

    fig, axes = plt.subplots(2, 1, figsize=(7.4, 7.0), sharex=True)
    for idx, row in enumerate(sorted_rows):
        snapshots = load_snapshots(pt_dirs[row["case"]] / "raw_output")
        if not snapshots:
            continue
        times = np.array([item[0] for item in snapshots])
        means = np.array([np.mean(item[1][:, 4]) for item in snapshots]) * 1.0e6
        mins = np.array([np.min(item[1][:, 4]) for item in snapshots]) * 1.0e6
        axes[0].plot(times, means, color=color(idx, len(sorted_rows)), lw=2.2, label=display_case(row["case"]))
        axes[1].plot(times, mins, color=color(idx, len(sorted_rows)), lw=2.2, label=display_case(row["case"]))
    axes[0].set_ylabel("Mean aperture [µm]")
    axes[1].set_ylabel("Min aperture [µm]")
    axes[1].set_xlabel("Simulation time [s]")
    for ax in axes:
        ax.grid(True, alpha=0.25)
        ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig_mean_min_aperture_evolution.png", dpi=240)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    for idx, row in enumerate(sorted_rows):
        csv_path = pt_dirs[row["case"]] / "raw_output" / "mineral_volume_timeseries.csv"
        if not csv_path.exists():
            continue
        data = np.genfromtxt(
            csv_path,
            delimiter=",",
            skip_header=1,
            usecols=(0, 3),
            invalid_raise=False,
        )
        if data.ndim == 1:
            data = data.reshape(1, -1)
        data = data[np.all(np.isfinite(data), axis=1)]
        if data.size == 0:
            continue
        ax.plot(data[:, 0], data[:, 1] * 1.0e9, color=color(idx, len(sorted_rows)), lw=2.2, label=display_case(row["case"]))
    ax.set_xlabel("Simulation time [s]")
    ax.set_ylabel(r"Accumulated gypsum precipitated volume [mm$^3$]")
    ax.grid(True, alpha=0.25)
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig_accumulated_gypsum_precipitated_volume.png", dpi=240)
    plt.close(fig)

    for idx, row in enumerate(sorted_rows):
        initial = load_dfn_file(INPUT_DIR / "DFN_files" / CASES[str(row["case"])])
        final = load_aperture_delta(pt_dirs[row["case"]] / "raw_output" / "DFN_aperture_delta.txt")
        initial_um = initial[:, 4] * 1.0e6
        final_um = final[:, 4] * 1.0e6
        low = float(min(np.min(initial_um), np.min(final_um)))
        high = float(max(np.max(initial_um), np.max(final_um)))
        bins = np.linspace(low, high, 32) if high > low else 16

        fig, ax = plt.subplots(figsize=(7.2, 4.6))
        ax.hist(initial_um, bins=bins, density=True, histtype="step", lw=2.4, color="#4C78A8", label="Initial")
        ax.hist(final_um, bins=bins, density=True, histtype="step", lw=2.4, color="#C44E52", label="Final")
        ax.axvline(float(np.mean(initial_um)), color="#4C78A8", lw=1.8, ls=":")
        ax.axvline(float(np.mean(final_um)), color="#C44E52", lw=1.8, ls=":")
        ax.set_xlabel("Aperture [µm]")
        ax.set_ylabel("Probability density")
        ax.grid(True, alpha=0.25)
        ax.legend(frameon=False)
        fig.tight_layout()
        fig.savefig(FIG_DIR / f"fig_aperture_distribution_{row['case']}.png", dpi=240)
        plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.5))
    for idx, row in enumerate(sorted_rows):
        for label, ls, line_color in [("initial", "-", color(idx, len(sorted_rows))), ("final", "--", BTC_FINAL_COLOR)]:
            raw_dir = btc_dirs[(row["case"], label)] / "raw_output"
            cdf = raw_dir / "cdf.txt"
            pdf = raw_dir / "pdf.txt"
            if cdf.exists():
                data = np.loadtxt(cdf)
                if data.ndim == 1:
                    data = data.reshape(1, -1)
                axes[0].plot(data[:, 0], data[:, 1], ls=ls, color=line_color, lw=2.0, label=f"{display_case(row['case'])} {label}")
            if pdf.exists():
                data = np.loadtxt(pdf)
                if data.ndim == 1:
                    data = data.reshape(1, -1)
                axes[1].plot(data[:, 0], data[:, 1], ls=ls, color=line_color, lw=2.0, label=f"{display_case(row['case'])} {label}")
    axes[0].set_xlabel("Arrival time [s]")
    axes[0].set_ylabel("CDF")
    axes[1].set_xlabel("Arrival time [s]")
    axes[1].set_ylabel("PDF")
    for ax in axes:
        ax.grid(True, alpha=0.25)
        ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig_btc_initial_vs_final_geometry_cdf_pdf.png", dpi=240)
    plt.close(fig)

    for row in sorted_rows:
        fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.5))
        for label, ls, line_color in [("initial", "-", BTC_INITIAL_COLOR), ("final", "--", BTC_FINAL_COLOR)]:
            raw_dir = btc_dirs[(row["case"], label)] / "raw_output"
            cdf = raw_dir / "cdf.txt"
            pdf = raw_dir / "pdf.txt"
            if cdf.exists():
                data = np.loadtxt(cdf)
                if data.ndim == 1:
                    data = data.reshape(1, -1)
                axes[0].plot(data[:, 0], data[:, 1], ls=ls, color=line_color, lw=2.3, label=label.capitalize())
            if pdf.exists():
                data = np.loadtxt(pdf)
                if data.ndim == 1:
                    data = data.reshape(1, -1)
                axes[1].plot(data[:, 0], data[:, 1], ls=ls, color=line_color, lw=2.3, label=label.capitalize())
        axes[0].set_xlabel("Arrival time [s]")
        axes[0].set_ylabel("CDF")
        axes[1].set_xlabel("Arrival time [s]")
        axes[1].set_ylabel("PDF")
        for ax in axes:
            ax.grid(True, alpha=0.25)
            ax.legend(frameon=False)
        fig.tight_layout()
        fig.savefig(FIG_DIR / f"fig_btc_initial_vs_final_geometry_cdf_pdf_{row['case']}.png", dpi=240)
        plt.close(fig)


def write_validation(setups: list[CaseSetup], fits: dict[str, FitResult]) -> None:
    lines = ["# Validation report", ""]
    payload = []
    for setup in setups:
        fit = fits[setup.case]
        sum_particle = setup.diagnostics["particle_volume"] * (NB_PART - 1)
        lines.extend(
            [
                f"## {setup.case}",
                f"- Pressure drop: `{float(PRESSURE_DROP_PA_OVERRIDE):.12e}` Pa" if PRESSURE_DROP_PA_OVERRIDE is not None else f"- Target velocity: `{TARGET_U:.12e}` m/s",
                f"- Calibrated length-weighted mean velocity: `{setup.diagnostics['length_weighted_mean_velocity']:.12e}` m/s",
                f"- `Q_in = {setup.q_in_m3_per_s:.12e}` m3/s",
                f"- `V_total = Q_in * t_injection = {setup.total_vref_m3:.12e}` m3",
                f"- PHREEQC reference mode: `{setup.reference_mode}`",
                f"- `V_ref = {setup.vref_m3:.12e}` m3",
                f"- `sum(V_particle) = {sum_particle:.12e}` m3",
                f"- PHREEQC water mass: `{setup.vref_m3 * 1000.0:.12e}` kg",
                f"- Initial length-weighted mean aperture: `{setup.initial_mean_aperture_m:.12e}` m",
                f"- PHREEQC A_ref: `{setup.a_ref_m2:.12e}` m2",
                f"- PHREEQC A_ref/V_ref: `{setup.a_ref_m2 / setup.vref_m3:.12e}` 1/m",
                f"- Double exponential: `A1={fit.a1_m3:.12e}`, `k1={fit.k1_s_inv:.12e}`, `A2={fit.a2_m3:.12e}`, `k2={fit.k2_s_inv:.12e}`",
                "- PT uses `RST_USE_VP_WIDTH_CORRECTION=0` and `RST_USE_EFFECTIVE_DIFFUSION_HEIGHT_FACTOR=0`.",
                "- PT scaling is `dV_particle = [F_ref(t_end)-F_ref(t_start)] * (V_particle/V_ref)`.",
                "",
            ]
        )
        payload.append(
            {
                "case": setup.case,
                "pressure_drop_pa": float(PRESSURE_DROP_PA_OVERRIDE) if PRESSURE_DROP_PA_OVERRIDE is not None else "",
                "target_velocity_m_per_s": TARGET_U,
                "calibrated_mean_velocity_m_per_s": setup.diagnostics["length_weighted_mean_velocity"],
                "q_in_m3_per_s": setup.q_in_m3_per_s,
                "vref_m3": setup.vref_m3,
                "total_injection_vref_m3": setup.total_vref_m3,
                "phreeqc_reference_mode": setup.reference_mode,
                "sum_particle_volume_m3": sum_particle,
                "phreeqc_water_kg": setup.vref_m3 * 1000.0,
                "a_ref_m2": setup.a_ref_m2,
                "initial_mean_aperture_m": setup.initial_mean_aperture_m,
                "a_ref_over_vref_1_per_m": setup.a_ref_m2 / setup.vref_m3 if setup.vref_m3 > 0.0 else "",
                "particle_surface_area_m2": setup.particle_surface_area_m2,
                "fit": {
                    "A1_m3": fit.a1_m3,
                    "k1_s_inv": fit.k1_s_inv,
                    "A2_m3": fit.a2_m3,
                    "k2_s_inv": fit.k2_s_inv,
                },
            }
        )
    (VALIDATION_DIR / "validation_report.md").write_text("\n".join(lines), encoding="utf-8")
    (VALIDATION_DIR / "validation_report.json").write_text(json.dumps(payload, indent=2), encoding="utf-8")


def write_readme() -> None:
    if PHREEQC_REFERENCE_MODE == "total_initial_aoverv":
        reference_description = """This manuscript run uses a total-injection PHREEQC reference system with the initial local aperture-ratio correction:

`V_ref = V_total = Q_in * t_injection`

`A_ref = V_ref * 2 / b_mean_initial`

For complex DFNs, `b_mean_initial` is the initial length-weighted mean aperture of the selected DFN geometry. Particle tracking applies:

`dV_particle = [F_ref(t_end) - F_ref(t_start)] * (V_particle / V_ref)`

This keeps the chemistry independent of `nb_part`; particles only provide transport quadrature and water-volume weights.
"""
        area_assumption = "- Reactive area uses the initial local geometry ratio, `A_ref/V_ref = 2/b_mean_initial`."
        scaling_note = "Here `V_ref` is the total injected reference water volume, so each particle carries only its volume weight."
    else:
        reference_description = """This manuscript run uses a single-particle PHREEQC reference system:

`V_ref = V_particle`

The PHREEQC water mass is `V_particle * 1000 kg/m3`.

Particle tracking applies:

`dV_particle = [F_ref(t_end) - F_ref(t_start)] * (V_particle / V_ref)`

Here `V_ref = V_particle`, so the default scaling factor is one for particles carrying the global representative volume.
"""
        area_assumption = "- Reactive area is the single-particle area, `A_ref = A_particle = 2 * V_particle^(2/3)`."
        scaling_note = "Here `V_ref = V_particle`, so the default scaling factor is one for particles carrying the global representative volume."
    water_mass_note = (
        "The PHREEQC water mass is `V_ref * 1000 kg/m3`."
        if PHREEQC_REFERENCE_MODE == "total_initial_aoverv"
        else "The PHREEQC water mass is `V_particle * 1000 kg/m3`."
    )
    text = f"""# Song selected 10 cm precipitation workflow

Run folder: `{RUN_ROOT}`

{"For each geometry, the domain pressure drop is fixed at `" + f"{float(PRESSURE_DROP_PA_OVERRIDE):.6g}" + "` Pa. " if PRESSURE_DROP_PA_OVERRIDE is not None else "For each geometry, the domain head drop is calibrated by a precheck so the length-weighted mean flow velocity is `" + f"{TARGET_U:.1e}" + "` m/s. "}{water_mass_note}

PHREEQC reference mode: `{PHREEQC_REFERENCE_MODE}`

{reference_description}

`F_ref(t)` is fitted as:

`F_ref(t) = A1*(1-exp(-k1*t)) + A2*(1-exp(-k2*t))`

For precipitation, `A1` and `A2` are negative. {scaling_note}

PHREEQC initial concentrations:

- `Ca = {CA_MMOL_PER_KGW:g} mmol/kgw`
- `S(6) = {S6_MMOL_PER_KGW:g} mmol/kgw`

Assumptions:

- Out-of-plane fracture thickness is `{THICKNESS}` m, matching the existing Song simulation input convention.
{area_assumption}
- PHREEQC is generated once per geometry for the selected reference water volume and reference area.
- Input DFNs are segmented with `segmentation_n = {SEGMENTATION_N}`.
- `RST_USE_VP_WIDTH_CORRECTION=0`.
- `RST_USE_EFFECTIVE_DIFFUSION_HEIGHT_FACTOR=0`.
- Large-particle runs can reduce memory by setting:
  - `RST_RECORD_PARTICLE_POSITIONS=0` to skip full `particle_positions_t*.csv` snapshots.
  - `RST_RECORD_INITIAL_PARTICLE_POSITIONS=0` to skip the initial-position map.
  - `RST_WRITE_PARTICLE_CHEMISTRY_SNAPSHOTS=0` to skip full final particle chemistry snapshots.
  - `RST_STREAM_PARTICLE_POSITIONS=1`, `RST_PARTICLE_SNAPSHOT_STRIDE`, and `RST_PARTICLE_SNAPSHOT_MAX_ROWS` to write sampled position snapshots directly to disk.
  - `RST_RECORD_PARTICLE_HISTORIES=0`, `RST_USE_PROJECTION_CACHE=0`, and `RST_RECORD_SEGMENT_TIMES=0` to avoid path-history, projection-cache, and per-segment travel-time growth in very large runs.
  - `RST_ACTIVE_ONLY_PARTICLES=1` to store only injected/active particles instead of allocating the full `nb_part` particle array.
  - `RST_RTM_STORE_ARRIVAL_TIMES=0` to avoid storing RTM arrival-time maps when only final geometry and separate BTC outputs are needed.

Main outputs:

- `phreeqc/`: PHREEQC pqi/pqo/selected output and fit coefficients.
- `pt_cases/`: reactive particle tracking outputs, including `mineral_volume_timeseries.csv`.
- `btc_cases/`: pure transport BTC runs for initial and final geometries.
- `figures/`: PHREEQC curves, aperture evolution, precipitated volume, and BTC CDF/PDF plots.
- `figures/fig_aperture_distribution_<case>.png`: initial/final DFN aperture distribution comparison for each geometry.
- `figures/fig_btc_initial_vs_final_geometry_cdf_pdf_<case>.png`: pulse-injection initial/final BTC comparison for each geometry.
- `summary.csv`: case-level metrics.
- `validation/`: V_ref, PHREEQC water, particle scaling, and correction checks.

BTC runs:

- Pure transport only, with no reaction and no aperture update.
- All particles are injected at `t=0` (`t_injection = 0`) to produce pulse-injection CDF/PDF curves.
- BTC sampling uses `nb_part = {BTC_NB_PART}`; this can be fixed independently from the reactive `nb_part` with `RST_BTC_NB_PART`.
"""
    (RUN_ROOT / "README.md").write_text(text, encoding="utf-8")


def main() -> None:
    ensure_dirs()
    build_segmented_case_inputs()
    copy_context()
    setups: list[CaseSetup] = []
    fits: dict[str, FitResult] = {}
    pt_dirs: dict[str, Path] = {}
    btc_dirs: dict[tuple[str, str], Path] = {}

    for case, dfn_rel in CASES.items():
        print(f"[setup] {case}", flush=True)
        setup = calibrate_case(case, dfn_rel)
        setups.append(setup)

        print(f"[phreeqc] {case}", flush=True)
        pqi, pqo, sel = generate_phreeqc_input(setup)
        run_phreeqc(pqi, pqo)
        fit = fit_reference_curve(setup, pqi, pqo, sel)
        fits[case] = fit

        print(f"[rtm] {case}", flush=True)
        pt_dir = run_rtm(setup, fit)
        pt_dirs[case] = pt_dir
        final_dfn = write_final_dfn_from_delta(setup, pt_dir / "raw_output")

        if not SKIP_INITIAL_BTC:
            print(f"[btc initial] {case}", flush=True)
            btc_dirs[(case, "initial")] = run_btc(setup, setup.dfn_rel, "initial")
        print(f"[btc final] {case}", flush=True)
        btc_dirs[(case, "final")] = run_btc(setup, final_dfn, "final")

    rows = write_summary(setups, fits, pt_dirs)
    write_validation(setups, fits)
    if not SKIP_INITIAL_BTC:
        plot_figures(rows, pt_dirs, btc_dirs)
    write_readme()
    print(RUN_ROOT)


if __name__ == "__main__":
    main()
