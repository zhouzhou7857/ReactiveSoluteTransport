#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import json
import math
import subprocess
import sys
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import curve_fit


REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_PHREEQC_ROOT = Path("/home/zhouw/Documents/Codes/phreeqc-3.8.6-17100")
DEFAULT_PHREEQC_EXE = Path("/usr/local/bin/phreeqc")
DEFAULT_PHREEQC_DB = DEFAULT_PHREEQC_ROOT / "database" / "phreeqc.dat"
DEFAULT_OUTPUT_DIR = REPO_ROOT / "Output" / (
    "calcite_gypsum_coscaling_surface_" + datetime.now().strftime("%Y%m%d_%H%M%S")
)

WATER_DENSITY_KG_PER_M3 = 1000.0
DEFAULT_CALCITE_MOLAR_VOLUME_M3_PER_MOL = 3.69e-5
DEFAULT_GYPSUM_MOLAR_VOLUME_M3_PER_MOL = 7.42e-5
NEAR_ZERO_VOLUME_M3 = 1.0e-20
POOR_FIT_R2_THRESHOLD = 0.98


@dataclass(frozen=True)
class SurfaceCase:
    r_value: float
    ca_mol_per_m3: float
    so4_mol_per_m3: float

    @property
    def alkalinity_mol_per_m3(self) -> float:
        return self.r_value * self.so4_mol_per_m3

    @property
    def label(self) -> str:
        return f"R_{self.r_value:.4f}"


@dataclass(frozen=True)
class FitResult:
    pinf: float
    w: float
    a10: float
    a2: float
    rmse: float
    r2: float
    monotonic_fit: bool
    nearly_zero: bool


def positive_float(text: str) -> float:
    value = float(text)
    if value <= 0.0 or not math.isfinite(value):
        raise argparse.ArgumentTypeError(f"expected positive finite value, got {text}")
    return value


def nonnegative_float(text: str) -> float:
    value = float(text)
    if value < 0.0 or not math.isfinite(value):
        raise argparse.ArgumentTypeError(f"expected nonnegative finite value, got {text}")
    return value


def safe_label(value: float) -> str:
    return f"{value:.6g}".replace("-", "m").replace("+", "").replace(".", "p")


def parse_r_values(text: str) -> list[float]:
    values = [float(item.strip()) for item in text.split(",") if item.strip()]
    if not values:
        raise ValueError("--r-values did not contain any R values")
    validate_r_values(values)
    return values


def parse_positive_values(text: str, label: str) -> list[float]:
    values = [float(item.strip()) for item in text.split(",") if item.strip()]
    if not values:
        raise ValueError(f"{label} did not contain any values")
    bad = [value for value in values if value <= 0.0 or not math.isfinite(value)]
    if bad:
        raise ValueError(f"All {label} values must be positive finite values; bad values: {bad}")
    return values


def validate_r_values(values: list[float]) -> None:
    bad = [value for value in values if value <= 0.0 or not math.isfinite(value)]
    if bad:
        raise ValueError(f"All R values must be positive finite values; bad values: {bad}")


def default_r_grid(r_min: float, r_max: float, n_r: int) -> list[float]:
    if n_r < 2:
        raise ValueError("--n-r must be at least 2")
    if r_min <= 0.0 or r_max <= 0.0 or r_max <= r_min:
        raise ValueError("R grid requires 0 < R_min < R_max")
    return [float(x) for x in np.logspace(math.log10(r_min), math.log10(r_max), n_r)]


def load_config(path: Path | None) -> dict[str, object]:
    if path is None:
        return {}
    return json.loads(path.read_text(encoding="utf-8"))


def apply_config_defaults(parser_args: argparse.Namespace, config: dict[str, object]) -> argparse.Namespace:
    scalar_keys = {
        "v_ref": "v_ref",
        "a_ref": "a_ref",
        "a_ref_total": "a_ref_total",
        "calcite_area": "calcite_area",
        "gypsum_area": "gypsum_area",
        "temperature": "temperature",
        "ph": "ph",
        "ca_mol_per_m3": "ca_mol_per_m3",
        "so4_mol_per_m3": "so4_mol_per_m3",
        "q_in": "q_in",
        "t_injection": "t_injection",
        "pressure_difference_pa": "pressure_difference_pa",
        "hydraulic_head_difference_m": "hydraulic_head_difference_m",
        "length_weighted_mean_velocity_m_per_s": "length_weighted_mean_velocity_m_per_s",
        "particle_count": "particle_count",
        "reaction_dt": "reaction_dt",
        "r_min": "r_min",
        "r_max": "r_max",
        "n_r": "n_r",
        "t_max": "t_max",
        "phreeqc_exe": "phreeqc_exe",
        "phreeqc_db": "phreeqc_db",
        "output_dir": "output_dir",
        "calcite_kp": "calcite_kp",
        "gypsum_kp": "gypsum_kp",
        "calcite_order": "calcite_order",
        "gypsum_order": "gypsum_order",
        "calcite_molar_volume": "calcite_molar_volume",
        "gypsum_molar_volume": "gypsum_molar_volume",
    }
    for config_key, arg_key in scalar_keys.items():
        if config_key in config and getattr(parser_args, arg_key) is None:
            setattr(parser_args, arg_key, config[config_key])
    if "r_values" in config and parser_args.r_values is None:
        parser_args.r_values = ",".join(str(x) for x in config["r_values"])
    if "step_times" in config and parser_args.step_times is None:
        parser_args.step_times = ",".join(str(x) for x in config["step_times"])
    return parser_args


def build_cases(args: argparse.Namespace, config: dict[str, object]) -> list[SurfaceCase]:
    if "cases" in config:
        cases: list[SurfaceCase] = []
        for row in config["cases"]:
            if not isinstance(row, dict):
                raise ValueError("config cases entries must be objects")
            r_value = float(row["R"])
            ca = float(row.get("ca_mol_per_m3", args.ca_mol_per_m3))
            so4 = float(row.get("so4_mol_per_m3", args.so4_mol_per_m3))
            cases.append(SurfaceCase(r_value, ca, so4))
    else:
        r_values = parse_r_values(args.r_values) if args.r_values else default_r_grid(args.r_min, args.r_max, args.n_r)
        cases = [SurfaceCase(r, args.ca_mol_per_m3, args.so4_mol_per_m3) for r in r_values]

    validate_r_values([case.r_value for case in cases])
    for case in cases:
        if case.ca_mol_per_m3 < 0.0 or case.so4_mol_per_m3 <= 0.0:
            raise ValueError("Ca must be nonnegative and SO4 must be positive for every case")
    return sorted(cases, key=lambda case: case.r_value)


def phreeqc_step_increments(t_max: float) -> list[float]:
    targets: list[float] = []
    for exponent in range(-2, int(math.ceil(math.log10(max(t_max, 1.0)))) + 1):
        for coeff in (1.0, 2.0, 3.0, 5.0, 8.0):
            targets.append(coeff * 10.0**exponent)
    targets.append(t_max)
    filtered = sorted({float(t) for t in targets if 0.0 < t <= t_max})
    increments: list[float] = []
    previous = 0.0
    for target in filtered:
        increments.append(target - previous)
        previous = target
    return increments


def phreeqc_step_increments_from_targets(target_times: list[float]) -> list[float]:
    sorted_targets = sorted(set(float(value) for value in target_times))
    increments: list[float] = []
    previous = 0.0
    for target in sorted_targets:
        if target <= previous:
            continue
        increments.append(target - previous)
        previous = target
    return increments


def mol_per_m3_to_mmol_per_kgw(value: float) -> float:
    # For dilute water, mol/m3 is numerically equivalent to mmol/L and close to
    # mmol/kgw. PHREEQC receives mmol/kgw to stay consistent with existing scripts.
    return value


def generate_phreeqc_input(
    args: argparse.Namespace,
    case: SurfaceCase,
    case_dir: Path,
) -> tuple[Path, Path, Path]:
    case_dir.mkdir(parents=True, exist_ok=True)
    pqi = case_dir / f"{case.label}.phr"
    pqo = case_dir / f"{case.label}.out"
    sel = case_dir / f"coscaling_{case.label}.sel"
    water_kg = args.v_ref * WATER_DENSITY_KG_PER_M3
    step_targets = parse_positive_values(args.step_times, "--step-times") if args.step_times else None
    step_increments = phreeqc_step_increments_from_targets(step_targets) if step_targets else phreeqc_step_increments(args.t_max)
    steps = " ".join(f"{step:.12g}" for step in step_increments)
    ca_mmol_per_kgw = mol_per_m3_to_mmol_per_kgw(case.ca_mol_per_m3)
    so4_mmol_per_kgw = mol_per_m3_to_mmol_per_kgw(case.so4_mol_per_m3)
    alk_mmol_per_kgw = mol_per_m3_to_mmol_per_kgw(case.alkalinity_mol_per_m3)

    text = f"""TITLE Calcite-Gypsum co-scaling, R = {case.r_value:.12e}
# Offline PHREEQC response surface case
# R = Alkalinity / C_SO4 = {case.r_value:.12e}
# V_ref = {args.v_ref:.12e} m3, PHREEQC water = {water_kg:.12e} kg
# A_ref_total = {args.a_ref_total:.12e} m2
# A_calcite = {args.calcite_area:.12e} m2
# A_gypsum = {args.gypsum_area:.12e} m2
# Concentration convention: script inputs are mol/m3; PHREEQC receives mmol/kgw.

SOLUTION 1 Supersaturated Ca-SO4-HCO3 water
    temp        {args.temperature:.12e}
    units       mmol/kgw
    pH          {args.ph:.12e}
    Ca          {ca_mmol_per_kgw:.12e}
    S(6)        {so4_mmol_per_kgw:.12e}
    Alkalinity  {alk_mmol_per_kgw:.12e}
    Na          {alk_mmol_per_kgw:.12e} charge
    -water      {water_kg:.12e}

RATES
Gypsum
-start
  10 sat_index = SI("Gypsum")
  20 IF sat_index <= 0 THEN SAVE 0 : END
  30 A = PARM(1)
  40 k = PARM(2)
  50 n = PARM(3)
  60 omega = SR("Gypsum")
  70 rate = -k * A * (omega - 1)^n
  80 SAVE rate * TIME
-end

Calcite
-start
  10 sat_index = SI("Calcite")
  20 IF sat_index <= 0 THEN SAVE 0 : END
  30 A = PARM(1)
  40 k = PARM(2)
  50 n = PARM(3)
  60 omega = SR("Calcite")
  70 rate = -k * A * (omega - 1)^n
  80 SAVE rate * TIME
-end

KINETICS 1
Gypsum
    -m        0.0
    -m0       1.0
    -parms    {args.gypsum_area:.12e}  {args.gypsum_kp:.12e}  {args.gypsum_order:.12e}
    -tol      1e-10
Calcite
    -m        0.0
    -m0       1.0
    -parms    {args.calcite_area:.12e}  {args.calcite_kp:.12e}  {args.calcite_order:.12e}
    -tol      1e-10
    -steps    {steps}
    -cvode    true

INCREMENTAL_REACTIONS true

SELECTED_OUTPUT 1
    -file                {sel.name}
    -reset               false
    -high_precision      true
    -time                true
    -pH                  true
    -alkalinity          true
    -si                  Calcite Gypsum
    -totals              Ca S(6) C(4) Na
    -kinetic_reactants   Calcite Gypsum
    -user_punch          true

USER_PUNCH 1
    -headings Time_s pH_user SI_Calcite_user SI_Gypsum_user SR_Calcite SR_Gypsum Kinetic_Calcite_moles Kinetic_Gypsum_moles Calcite_precip_moles Gypsum_precip_moles F_calcite_m3 F_gypsum_m3 Ca_mol_per_kgw Alkalinity_eq_per_kgw SO4_mol_per_kgw C4_mol_per_kgw Na_mol_per_kgw
-start
  10 calcite_transfer = KIN("Calcite")
  20 gypsum_transfer = KIN("Gypsum")
  30 calcite_precip = 0
  40 gypsum_precip = 0
  50 IF calcite_transfer < 0 THEN calcite_precip = -calcite_transfer
  60 IF gypsum_transfer < 0 THEN gypsum_precip = -gypsum_transfer
  70 PUNCH TOTAL_TIME
  80 PUNCH -LA("H+")
  90 PUNCH SI("Calcite")
 100 PUNCH SI("Gypsum")
 110 PUNCH SR("Calcite")
 120 PUNCH SR("Gypsum")
 130 PUNCH calcite_transfer
 140 PUNCH gypsum_transfer
 150 PUNCH calcite_precip
 160 PUNCH gypsum_precip
 170 PUNCH -calcite_precip * {args.calcite_molar_volume:.12e}
 180 PUNCH -gypsum_precip * {args.gypsum_molar_volume:.12e}
 190 PUNCH TOT("Ca")
 200 PUNCH ALK
 210 PUNCH TOT("S(6)")
 220 PUNCH TOT("C(4)")
 230 PUNCH TOT("Na")
-end
END
"""
    pqi.write_text(text, encoding="ascii")
    return pqi, pqo, sel


def run_phreeqc(phreeqc_exe: Path, phreeqc_db: Path, pqi: Path, pqo: Path) -> None:
    phreeqc_db = phreeqc_db.resolve()
    completed = subprocess.run(
        [str(phreeqc_exe), pqi.name, pqo.name, str(phreeqc_db)],
        cwd=pqi.parent,
        text=True,
        capture_output=True,
        check=False,
    )
    (pqi.parent / "phreeqc_run.log").write_text(
        completed.stdout + "\n\n[stderr]\n" + completed.stderr,
        encoding="utf-8",
    )
    if completed.returncode != 0:
        raise RuntimeError(f"PHREEQC failed for {pqi}; see {pqi.parent / 'phreeqc_run.log'}")


def parse_selected_output(sel: Path) -> dict[str, np.ndarray]:
    lines = [line.strip() for line in sel.read_text(encoding="utf-8").splitlines() if line.strip()]
    if not lines:
        raise RuntimeError(f"Selected output is empty: {sel}")
    header = lines[0].split()
    rows: list[list[float]] = []
    for line in lines[1:]:
        parts = line.split()
        if len(parts) != len(header):
            continue
        try:
            rows.append([float(item) for item in parts])
        except ValueError:
            continue
    arr = np.array(rows, dtype=float)
    if arr.ndim != 2 or arr.shape[0] == 0:
        raise RuntimeError(f"No numeric selected-output rows in {sel}")
    return {name: arr[:, idx] for idx, name in enumerate(header)}


def rational_precip_positive(t: np.ndarray, p_abs: float, w: float, a10: float, a2: float) -> np.ndarray:
    w_clip = np.clip(w, 0.0, 1.0)
    return p_abs * (
        1.0
        - w_clip * np.power(1.0 + np.maximum(a10, 0.0) * t, -1.0 / 9.0)
        - (1.0 - w_clip) / (1.0 + np.maximum(a2, 0.0) * t)
    )


def rational_signed(t: np.ndarray, pinf: float, w: float, a10: float, a2: float) -> np.ndarray:
    return -rational_precip_positive(t, abs(pinf), w, a10, a2)


def fit_rational_curve(time_s: np.ndarray, signed_volume_m3: np.ndarray, mineral: str, r_value: float) -> FitResult:
    mask = (
        np.isfinite(time_s)
        & np.isfinite(signed_volume_m3)
        & (time_s > 0.0)
    )
    t = np.asarray(time_s[mask], dtype=float)
    y_signed = np.asarray(signed_volume_m3[mask], dtype=float)
    if t.size < 4:
        raise RuntimeError(f"Not enough PHREEQC points to fit {mineral} at R={r_value:g}")

    positive_excursions = y_signed[y_signed > max(NEAR_ZERO_VOLUME_M3, 1.0e-8 * max(1.0, float(np.max(np.abs(y_signed)))))]
    if positive_excursions.size:
        print(
            f"WARNING: {mineral} curve at R={r_value:g} has positive code-sign volumes; "
            "precipitation fits use only max(-F, 0).",
            file=sys.stderr,
        )

    y_precip = np.maximum(-y_signed, 0.0)
    y_max = float(np.max(y_precip)) if y_precip.size else 0.0
    if y_max <= NEAR_ZERO_VOLUME_M3:
        return FitResult(0.0, 0.0, 0.0, 0.0, 0.0, 1.0, True, True)

    t_span = max(float(np.max(t) - np.min(t)), 1.0)
    guesses = [
        (y_max, 0.65, 1.0 / t_span, 10.0 / t_span),
        (1.2 * y_max, 0.25, 0.1 / t_span, 1.0 / t_span),
        (1.2 * y_max, 0.90, 10.0 / t_span, 0.1 / t_span),
        (0.9 * y_max, 0.50, 1.0e-8, 1.0e-5),
    ]
    upper_rate = max(1.0e3, 1.0e3 / max(float(np.min(t)), 1.0e-12))
    bounds = ([0.0, 0.0, 0.0, 0.0], [np.inf, 1.0, upper_rate, upper_rate])

    best: tuple[float, np.ndarray] | None = None
    for guess in guesses:
        try:
            popt, _ = curve_fit(
                rational_precip_positive,
                t,
                y_precip,
                p0=guess,
                bounds=bounds,
                maxfev=500000,
            )
        except (RuntimeError, ValueError, FloatingPointError):
            continue
        pred = rational_precip_positive(t, *popt)
        rmse = float(np.sqrt(np.mean((pred - y_precip) ** 2)))
        if best is None or rmse < best[0]:
            best = (rmse, popt)
    if best is None:
        raise RuntimeError(f"Rational fit failed for {mineral} at R={r_value:g}")

    popt = best[1]
    signed_fit = -rational_precip_positive(t, *popt)
    rmse = float(np.sqrt(np.mean((signed_fit - y_signed) ** 2)))
    denom = float(np.sum((y_signed - np.mean(y_signed)) ** 2))
    r2 = 1.0 - float(np.sum((signed_fit - y_signed) ** 2)) / denom if denom > 0.0 else 1.0
    monotonic = bool(np.all(np.diff(signed_fit[np.argsort(t)]) <= max(1.0e-18, 1.0e-10 * y_max)))
    return FitResult(
        pinf=-float(popt[0]),
        w=float(np.clip(popt[1], 0.0, 1.0)),
        a10=max(0.0, float(popt[2])),
        a2=max(0.0, float(popt[3])),
        rmse=rmse,
        r2=r2,
        monotonic_fit=monotonic,
        nearly_zero=False,
    )


def write_extracted_curve(case_dir: Path, case: SurfaceCase, data: dict[str, np.ndarray]) -> Path:
    csv_path = case_dir / f"{case.label}_extracted_volume_curves.csv"
    fields = [
        "Time_s",
        "F_calcite_m3",
        "F_gypsum_m3",
        "Kinetic_Calcite_moles",
        "Kinetic_Gypsum_moles",
        "Calcite_precip_moles",
        "Gypsum_precip_moles",
        "Ca_mol_per_kgw",
        "Alkalinity_eq_per_kgw",
        "SO4_mol_per_kgw",
        "C4_mol_per_kgw",
        "Na_mol_per_kgw",
        "SI_Calcite_user",
        "SI_Gypsum_user",
        "SR_Calcite",
        "SR_Gypsum",
    ]
    with csv_path.open("w", newline="", encoding="ascii") as f:
        writer = csv.writer(f)
        writer.writerow(fields)
        for i in range(len(data["Time_s"])):
            writer.writerow([f"{float(data[field][i]):.12e}" for field in fields])
    return csv_path


def validate_curve(name: str, r_value: float, t: np.ndarray, y: np.ndarray, fit: FitResult) -> list[str]:
    warnings: list[str] = []
    finite_y = y[np.isfinite(y)]
    if finite_y.size and np.max(finite_y) > max(NEAR_ZERO_VOLUME_M3, 1.0e-8 * max(1.0, float(np.max(np.abs(finite_y))))):
        warnings.append(f"{name} at R={r_value:g}: curve has positive code-sign volume values")
    order = np.argsort(t)
    y_ordered = y[order]
    if np.any(np.diff(y_ordered) > max(1.0e-18, 1.0e-10 * max(1.0, float(np.max(np.abs(y_ordered)))))):
        warnings.append(f"{name} at R={r_value:g}: PHREEQC curve is not monotonic non-increasing")
    if not fit.monotonic_fit:
        warnings.append(f"{name} at R={r_value:g}: fitted curve is not monotonic non-increasing")
    if not fit.nearly_zero and fit.r2 < POOR_FIT_R2_THRESHOLD:
        warnings.append(f"{name} at R={r_value:g}: poor rational fit R2={fit.r2:.6f}, RMSE={fit.rmse:.6e}")
    return warnings


def plot_case_fit(
    figures_dir: Path,
    case: SurfaceCase,
    mineral: str,
    time_s: np.ndarray,
    raw_volume: np.ndarray,
    fit: FitResult,
) -> None:
    t_plot = np.linspace(0.0, float(np.max(time_s)), 500)
    y_fit = rational_signed(t_plot, fit.pinf, fit.w, fit.a10, fit.a2)
    fig, ax = plt.subplots(figsize=(7.0, 4.6))
    ax.plot(time_s, raw_volume, "o", ms=4.0, label="PHREEQC")
    ax.plot(t_plot, y_fit, "-", lw=2.0, label="rational fit")
    ax.set_xlabel("time (s)")
    ax.set_ylabel(f"F_{mineral} (m3)")
    ax.set_title(f"{mineral.capitalize()} response at R={case.r_value:.4g}")
    ax.grid(True, alpha=0.25)
    ax.legend()
    fig.tight_layout()
    fig.savefig(figures_dir / f"fit_{mineral}_{case.label}.png", dpi=240)
    plt.close(fig)


def plot_parameter_summaries(figures_dir: Path, rows: list[dict[str, float]]) -> None:
    r = np.array([row["R"] for row in rows], dtype=float)
    calcite_p = np.array([row["calcite_Pinf"] for row in rows], dtype=float)
    gypsum_p = np.array([row["gypsum_Pinf"] for row in rows], dtype=float)

    fig, ax = plt.subplots(figsize=(7.0, 4.6))
    ax.semilogx(r, calcite_p, "o-", label="calcite Pinf")
    ax.semilogx(r, gypsum_p, "s-", label="gypsum Pinf")
    ax.set_xlabel("R = alkalinity / C_SO4")
    ax.set_ylabel("Pinf (m3)")
    ax.grid(True, alpha=0.25)
    ax.legend()
    fig.tight_layout()
    fig.savefig(figures_dir / "params_Pinf_vs_R.png", dpi=240)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7.0, 4.6))
    ax.loglog(r, np.maximum([row["calcite_a10"] for row in rows], 1.0e-30), "o-", label="calcite a10")
    ax.loglog(r, np.maximum([row["calcite_a2"] for row in rows], 1.0e-30), "o--", label="calcite a2")
    ax.loglog(r, np.maximum([row["gypsum_a10"] for row in rows], 1.0e-30), "s-", label="gypsum a10")
    ax.loglog(r, np.maximum([row["gypsum_a2"] for row in rows], 1.0e-30), "s--", label="gypsum a2")
    ax.set_xlabel("R = alkalinity / C_SO4")
    ax.set_ylabel("rate (1/s)")
    ax.grid(True, alpha=0.25, which="both")
    ax.legend(ncol=2)
    fig.tight_layout()
    fig.savefig(figures_dir / "params_rates_vs_R.png", dpi=240)
    plt.close(fig)

    calcite_abs = np.abs(calcite_p)
    gypsum_abs = np.abs(gypsum_p)
    ratio = np.divide(calcite_abs, calcite_abs + gypsum_abs, out=np.zeros_like(calcite_abs), where=(calcite_abs + gypsum_abs) > 0.0)
    fig, ax = plt.subplots(figsize=(7.0, 4.6))
    ax.semilogx(r, ratio, "o-")
    ax.set_xlabel("R = alkalinity / C_SO4")
    ax.set_ylabel("|Pinf_calcite| / (|Pinf_calcite| + |Pinf_gypsum|)")
    ax.set_ylim(-0.05, 1.05)
    ax.grid(True, alpha=0.25)
    fig.tight_layout()
    fig.savefig(figures_dir / "mineral_contribution_ratio_vs_R.png", dpi=240)
    plt.close(fig)


def plot_si_history(figures_dir: Path, case: SurfaceCase, data: dict[str, np.ndarray]) -> None:
    fig, ax = plt.subplots(figsize=(7.0, 4.6))
    ax.semilogx(np.maximum(data["Time_s"], 1.0e-12), data["SI_Calcite_user"], "o-", label="SI Calcite")
    ax.semilogx(np.maximum(data["Time_s"], 1.0e-12), data["SI_Gypsum_user"], "s-", label="SI Gypsum")
    ax.axhline(0.0, color="k", lw=0.9, alpha=0.45)
    ax.set_xlabel("time (s)")
    ax.set_ylabel("saturation index")
    ax.set_title(f"Saturation indices at R={case.r_value:.4g}")
    ax.grid(True, alpha=0.25, which="both")
    ax.legend()
    fig.tight_layout()
    fig.savefig(figures_dir / f"SI_time_{case.label}.png", dpi=240)
    plt.close(fig)


def plot_surface_heatmap(figures_dir: Path, rows: list[dict[str, float]], t_max: float, mineral: str) -> None:
    r_values = np.array([row["R"] for row in rows], dtype=float)
    t_grid = np.logspace(-2, math.log10(max(t_max, 1.0e-2)), 220)
    z = np.zeros((len(r_values), len(t_grid)))
    for i, row in enumerate(rows):
        z[i, :] = rational_signed(
            t_grid,
            row[f"{mineral}_Pinf"],
            row[f"{mineral}_w"],
            row[f"{mineral}_a10"],
            row[f"{mineral}_a2"],
        )
    fig, ax = plt.subplots(figsize=(7.2, 4.8))
    mesh = ax.pcolormesh(t_grid, r_values, z, shading="auto")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("time (s)")
    ax.set_ylabel("R = alkalinity / C_SO4")
    ax.set_title(f"F_{mineral}(t,R) fitted surface")
    cbar = fig.colorbar(mesh, ax=ax)
    cbar.set_label("volume change (m3)")
    fig.tight_layout()
    fig.savefig(figures_dir / f"surface_{mineral}_heatmap.png", dpi=240)
    plt.close(fig)


def write_response_surface_csv(output_dir: Path, rows: list[dict[str, float]]) -> Path:
    path = output_dir / "coscaling_response_surface_params.csv"
    fieldnames = [
        "R",
        "calcite_Pinf",
        "calcite_w",
        "calcite_a10",
        "calcite_a2",
        "gypsum_Pinf",
        "gypsum_w",
        "gypsum_a10",
        "gypsum_a2",
    ]
    with path.open("w", newline="", encoding="ascii") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({key: f"{row[key]:.12e}" for key in fieldnames})
    return path


def write_fit_metrics_csv(output_dir: Path, metrics: list[dict[str, object]]) -> Path:
    path = output_dir / "fit_metrics.csv"
    fieldnames = ["R", "mineral", "rmse_m3", "r2", "monotonic_fit", "nearly_zero"]
    with path.open("w", newline="", encoding="ascii") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for row in metrics:
            writer.writerow(row)
    return path


def write_pt_environment_summary(output_dir: Path, args: argparse.Namespace, cases: list[SurfaceCase], surface_csv: Path) -> Path:
    path = output_dir / "pt_environment_summary.txt"
    lines = [
        "# PT environment variables for calcite-gypsum co-scaling",
        "",
        f"export RST_CHEM_MODE=coscaling_response_surface",
        f"export RST_COSCALE_TABLE={surface_csv.resolve()}",
        f"export RST_INIT_CA_MOL_PER_M3={args.ca_mol_per_m3:.12g}",
        f"export RST_INIT_SO4_MOL_PER_M3={args.so4_mol_per_m3:.12g}",
        "",
        "# Choose one alkalinity value per PT case. For dilute water, 1 mmol/kgw ~= 1 mol/m3.",
    ]
    for case in cases:
        lines.append(f"# R={case.r_value:.4g}: export RST_INIT_ALK_MOL_PER_M3={case.alkalinity_mol_per_m3:.12g}")
    lines.extend(
        [
            "",
            f"# Formal V_ref = Q_in * t_injection = {args.v_ref:.12e} m3",
            f"# reaction_dt = {args.reaction_dt:.12e} s",
        ]
    )
    path.write_text("\n".join(lines) + "\n", encoding="ascii")
    return path


def write_readme(
    output_dir: Path,
    args: argparse.Namespace,
    cases: list[SurfaceCase],
    surface_csv: Path,
    metrics_csv: Path,
    pt_env_path: Path,
    warnings: list[str],
) -> None:
    lines = [
        "# Calcite-Gypsum Co-Scaling Response Surface",
        "",
        "This folder was generated by `scripts/generate_calcite_gypsum_coscaling_surface.py`.",
        "",
        "## Configuration",
        "",
        f"- V_ref: `{args.v_ref:.12e}` m3",
        f"- Pressure difference: `{args.pressure_difference_pa:.12e}` Pa",
        f"- Hydraulic head difference: `{args.hydraulic_head_difference_m:.12e}` m",
        f"- Length-weighted mean velocity: `{args.length_weighted_mean_velocity_m_per_s:.12e}` m/s",
        f"- Q_in: `{args.q_in:.12e}` m3/s",
        f"- injection time: `{args.t_injection:.12e}` s",
        f"- total simulation time: `{args.t_max:.12e}` s",
        f"- particle count for PT benchmark: `{args.particle_count:.12e}`",
        f"- reaction_dt for PT benchmark: `{args.reaction_dt:.12e}` s",
        f"- PHREEQC water mass: `{args.v_ref * WATER_DENSITY_KG_PER_M3:.12e}` kgw",
        f"- A_ref_total: `{args.a_ref_total:.12e}` m2",
        f"- A_calcite: `{args.calcite_area:.12e}` m2",
        f"- A_gypsum: `{args.gypsum_area:.12e}` m2",
        f"- temperature: `{args.temperature:.12e}` C",
        f"- pH: `{args.ph:.12e}`",
        f"- Ca concentration: `{args.ca_mol_per_m3:.12e}` mol/m3 unless overridden per case",
        f"- SO4 concentration: `{args.so4_mol_per_m3:.12e}` mol/m3 unless overridden per case",
        f"- PHREEQC executable: `{args.phreeqc_exe}`",
        f"- PHREEQC database: `{args.phreeqc_db}`",
        f"- calcite rate law: `rate = -{args.calcite_kp:.12e} * A_calcite * (SR(Calcite)-1)^{args.calcite_order:.12e}` mol/s when SI(Calcite)>0",
        f"- gypsum rate law: `rate = -{args.gypsum_kp:.12e} * A_gypsum * (SR(Gypsum)-1)^{args.gypsum_order:.12e}` mol/s when SI(Gypsum)>0",
        f"- calcite molar volume: `{args.calcite_molar_volume:.12e}` m3/mol",
        f"- gypsum molar volume: `{args.gypsum_molar_volume:.12e}` m3/mol",
        "",
        "## R Values",
        "",
    ]
    for case in cases:
        lines.append(
            f"- R=`{case.r_value:.12e}`, alkalinity=`{case.alkalinity_mol_per_m3:.12e}` mol/m3, "
            f"Ca=`{case.ca_mol_per_m3:.12e}` mol/m3, SO4=`{case.so4_mol_per_m3:.12e}` mol/m3"
        )
    lines.extend(
        [
            "",
            "## Fitting Equation",
            "",
            "For each mineral `m` in `{calcite, gypsum}`:",
            "",
            "```text",
            "F_m(t,R) = Pinf_m(R) * [",
            "    1",
            "    - w_m(R) * (1 + a10_m(R) * t)^(-1/9)",
            "    - (1 - w_m(R)) * (1 + a2_m(R) * t)^(-1)",
            "]",
            "```",
            "",
            "The exported sign convention matches the PT code: negative `F_m` means precipitation and aperture decreases.",
            "",
            "## Outputs",
            "",
            f"- Response-surface CSV: `{surface_csv}`",
            f"- Fit metrics CSV: `{metrics_csv}`",
            "- `phreeqc/R_*/`: raw PHREEQC `.phr`, `.out`, `.sel`, run log, and extracted curves.",
            "- `figures/`: raw-vs-fit plots, parameter summaries, and fitted surface heatmaps.",
            f"- PT environment summary: `{pt_env_path}`",
            "",
            "## Validation",
            "",
        ]
    )
    if warnings:
        lines.extend(["Warnings:"])
        lines.extend([f"- {warning}" for warning in warnings])
    else:
        lines.append("No validation warnings were reported.")
    lines.append("")
    (output_dir / "README.md").write_text("\n".join(lines), encoding="ascii")


def add_transition_warnings(rows: list[dict[str, float]], warnings: list[str]) -> None:
    calcite_abs = np.array([abs(row["calcite_Pinf"]) for row in rows], dtype=float)
    gypsum_abs = np.array([abs(row["gypsum_Pinf"]) for row in rows], dtype=float)
    both = (calcite_abs > NEAR_ZERO_VOLUME_M3) & (gypsum_abs > NEAR_ZERO_VOLUME_M3)
    if not bool(np.any(both)):
        warnings.append("No R value produced significant co-scaling with both calcite and gypsum precipitation")
    total = calcite_abs + gypsum_abs
    ratio = np.divide(calcite_abs, total, out=np.zeros_like(calcite_abs), where=total > 0.0)
    active = total > NEAR_ZERO_VOLUME_M3
    if bool(np.any(active)):
        if bool(np.all(ratio[active] > 0.9)):
            warnings.append("Calcite dominates all active R values")
        if bool(np.all(ratio[active] < 0.1)):
            warnings.append("Gypsum dominates all active R values")
        if float(np.max(ratio[active]) - np.min(ratio[active])) < 0.2:
            warnings.append("No strong co-scaling transition was observed across the R range")


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Generate an offline PHREEQC calcite-gypsum co-scaling response surface.",
    )
    parser.add_argument("--config", type=Path, help="Optional JSON config. May include scalar defaults or per-case rows.")
    parser.add_argument("--v-ref", type=positive_float, default=None, help="Common PHREEQC water volume, m3.")
    parser.add_argument("--a-ref", type=positive_float, default=None, help="Legacy common reactive surface area, m2. Used for both minerals if mineral-specific areas are not supplied.")
    parser.add_argument("--a-ref-total", type=positive_float, default=None, help="Total two-wall reactive surface area, m2.")
    parser.add_argument("--calcite-area", type=positive_float, default=None, help="Calcite reactive surface area, m2.")
    parser.add_argument("--gypsum-area", type=positive_float, default=None, help="Gypsum reactive surface area, m2.")
    parser.add_argument("--temperature", type=float, default=None, help="Solution temperature, C.")
    parser.add_argument("--ph", type=float, default=None, help="Solution pH.")
    parser.add_argument("--ca-mol-per-m3", type=nonnegative_float, default=None, help="Initial Ca concentration, mol/m3.")
    parser.add_argument("--so4-mol-per-m3", type=positive_float, default=None, help="Initial sulfate concentration, mol/m3.")
    parser.add_argument("--q-in", type=positive_float, default=None, help="PT inlet flow rate used to define V_ref, m3/s.")
    parser.add_argument("--t-injection", type=positive_float, default=None, help="PT injection time used to define V_ref, s.")
    parser.add_argument("--pressure-difference-pa", type=positive_float, default=None, help="Benchmark pressure difference, Pa.")
    parser.add_argument("--hydraulic-head-difference-m", type=positive_float, default=None, help="Benchmark hydraulic head difference, m.")
    parser.add_argument("--length-weighted-mean-velocity-m-per-s", type=positive_float, default=None, help="Benchmark mean velocity, m/s.")
    parser.add_argument("--particle-count", type=positive_float, default=None, help="PT particle count for the benchmark.")
    parser.add_argument("--reaction-dt", type=positive_float, default=None, help="PT reaction/geometry update time step, s.")
    parser.add_argument("--r-min", type=positive_float, default=None, help="Minimum R for default log grid.")
    parser.add_argument("--r-max", type=positive_float, default=None, help="Maximum R for default log grid.")
    parser.add_argument("--n-r", type=int, default=None, help="Number of R values for default log grid.")
    parser.add_argument("--r-values", default=None, help="Comma-separated explicit R values.")
    parser.add_argument("--step-times", default=None, help="Comma-separated target output times, s. Converted to PHREEQC increments.")
    parser.add_argument("--t-max", type=positive_float, default=None, help="PHREEQC simulation duration, s.")
    parser.add_argument("--phreeqc-exe", type=Path, default=None, help="PHREEQC executable path.")
    parser.add_argument("--phreeqc-db", type=Path, default=None, help="PHREEQC database path.")
    parser.add_argument("--output-dir", type=Path, default=None, help="Output directory.")
    parser.add_argument("--calcite-kp", type=nonnegative_float, default=None, help="Calcite precipitation rate constant, mol/m2/s.")
    parser.add_argument("--gypsum-kp", type=nonnegative_float, default=None, help="Gypsum precipitation rate constant, mol/m2/s.")
    parser.add_argument("--calcite-order", type=positive_float, default=None, help="Calcite saturation-ratio reaction order.")
    parser.add_argument("--gypsum-order", type=positive_float, default=None, help="Gypsum saturation-ratio reaction order.")
    parser.add_argument("--calcite-molar-volume", type=positive_float, default=None, help="Calcite molar volume, m3/mol.")
    parser.add_argument("--gypsum-molar-volume", type=positive_float, default=None, help="Gypsum molar volume, m3/mol.")
    parser.add_argument("--skip-existing", action="store_true", help="Reuse existing selected outputs when present.")
    return parser


def finalize_defaults(args: argparse.Namespace) -> argparse.Namespace:
    defaults = {
        "v_ref": 1.0e-3,
        "a_ref": 1.0e-1,
        "a_ref_total": None,
        "calcite_area": None,
        "gypsum_area": None,
        "temperature": 25.0,
        "ph": 7.0,
        "ca_mol_per_m3": 30.0,
        "so4_mol_per_m3": 30.0,
        "q_in": 0.0,
        "t_injection": 0.0,
        "pressure_difference_pa": 0.0,
        "hydraulic_head_difference_m": 0.0,
        "length_weighted_mean_velocity_m_per_s": 0.0,
        "particle_count": 0.0,
        "reaction_dt": 0.0,
        "r_min": 0.1,
        "r_max": 10.0,
        "n_r": 10,
        "step_times": None,
        "t_max": 1.0e6,
        "phreeqc_exe": DEFAULT_PHREEQC_EXE,
        "phreeqc_db": DEFAULT_PHREEQC_DB,
        "output_dir": DEFAULT_OUTPUT_DIR,
        "calcite_kp": 1.0e-7,
        "gypsum_kp": 1.0e-7,
        "calcite_order": 2.0,
        "gypsum_order": 2.0,
        "calcite_molar_volume": DEFAULT_CALCITE_MOLAR_VOLUME_M3_PER_MOL,
        "gypsum_molar_volume": DEFAULT_GYPSUM_MOLAR_VOLUME_M3_PER_MOL,
    }
    for key, value in defaults.items():
        if getattr(args, key) is None:
            setattr(args, key, value)
    args.phreeqc_exe = Path(args.phreeqc_exe)
    args.phreeqc_db = Path(args.phreeqc_db)
    args.output_dir = Path(args.output_dir)
    if args.a_ref_total is None:
        args.a_ref_total = args.a_ref
    if args.calcite_area is None:
        args.calcite_area = 0.5 * args.a_ref_total if args.a_ref_total is not None else args.a_ref
    if args.gypsum_area is None:
        args.gypsum_area = 0.5 * args.a_ref_total if args.a_ref_total is not None else args.a_ref
    if args.t_max is not None and args.step_times is not None:
        step_times = parse_positive_values(args.step_times, "--step-times")
        args.t_max = max(args.t_max, max(step_times))
    return args


def main() -> int:
    parser = build_arg_parser()
    args = parser.parse_args()
    config = load_config(args.config)
    args = apply_config_defaults(args, config)
    args = finalize_defaults(args)
    cases = build_cases(args, config)

    if not args.phreeqc_exe.exists():
        raise FileNotFoundError(f"PHREEQC executable not found: {args.phreeqc_exe}")
    if not args.phreeqc_db.exists():
        raise FileNotFoundError(f"PHREEQC database not found: {args.phreeqc_db}")

    output_dir = args.output_dir
    phreeqc_root = output_dir / "phreeqc"
    figures_dir = output_dir / "figures"
    phreeqc_root.mkdir(parents=True, exist_ok=True)
    figures_dir.mkdir(parents=True, exist_ok=True)

    surface_rows: list[dict[str, float]] = []
    metrics_rows: list[dict[str, object]] = []
    validation_warnings: list[str] = []

    for case in cases:
        case_dir = phreeqc_root / case.label
        print(f"[phreeqc] R={case.r_value:.6g}", flush=True)
        pqi, pqo, sel = generate_phreeqc_input(args, case, case_dir)
        if not (args.skip_existing and sel.exists()):
            run_phreeqc(args.phreeqc_exe, args.phreeqc_db, pqi, pqo)
        data = parse_selected_output(sel)
        write_extracted_curve(case_dir, case, data)
        print(
            f"  initial/first SI: Calcite={float(data['SI_Calcite_user'][0]):.6g}, "
            f"Gypsum={float(data['SI_Gypsum_user'][0]):.6g}",
            flush=True,
        )

        t = data["Time_s"]
        f_calcite = data["F_calcite_m3"]
        f_gypsum = data["F_gypsum_m3"]
        calcite_fit = fit_rational_curve(t, f_calcite, "calcite", case.r_value)
        gypsum_fit = fit_rational_curve(t, f_gypsum, "gypsum", case.r_value)
        validation_warnings.extend(validate_curve("calcite", case.r_value, t, f_calcite, calcite_fit))
        validation_warnings.extend(validate_curve("gypsum", case.r_value, t, f_gypsum, gypsum_fit))

        plot_case_fit(figures_dir, case, "calcite", t, f_calcite, calcite_fit)
        plot_case_fit(figures_dir, case, "gypsum", t, f_gypsum, gypsum_fit)
        plot_si_history(figures_dir, case, data)

        surface_rows.append(
            {
                "R": case.r_value,
                "calcite_Pinf": calcite_fit.pinf,
                "calcite_w": calcite_fit.w,
                "calcite_a10": calcite_fit.a10,
                "calcite_a2": calcite_fit.a2,
                "gypsum_Pinf": gypsum_fit.pinf,
                "gypsum_w": gypsum_fit.w,
                "gypsum_a10": gypsum_fit.a10,
                "gypsum_a2": gypsum_fit.a2,
            }
        )
        for mineral, fit in (("calcite", calcite_fit), ("gypsum", gypsum_fit)):
            metrics_rows.append(
                {
                    "R": f"{case.r_value:.12e}",
                    "mineral": mineral,
                    "rmse_m3": f"{fit.rmse:.12e}",
                    "r2": f"{fit.r2:.12e}",
                    "monotonic_fit": int(fit.monotonic_fit),
                    "nearly_zero": int(fit.nearly_zero),
                }
            )

    surface_csv = write_response_surface_csv(output_dir, surface_rows)
    metrics_csv = write_fit_metrics_csv(output_dir, metrics_rows)
    add_transition_warnings(surface_rows, validation_warnings)
    plot_parameter_summaries(figures_dir, surface_rows)
    plot_surface_heatmap(figures_dir, surface_rows, args.t_max, "calcite")
    plot_surface_heatmap(figures_dir, surface_rows, args.t_max, "gypsum")
    pt_env_path = write_pt_environment_summary(output_dir, args, cases, surface_csv)
    write_readme(output_dir, args, cases, surface_csv, metrics_csv, pt_env_path, validation_warnings)

    for warning in validation_warnings:
        print(f"WARNING: {warning}", file=sys.stderr)
    print(f"[done] response surface: {surface_csv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
