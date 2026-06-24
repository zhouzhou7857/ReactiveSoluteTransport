#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import json
import math
import subprocess
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

import numpy as np
from scipy.optimize import curve_fit


REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_PHREEQC_ROOT = Path("/home/zhouw/Documents/Codes/phreeqc-3.8.6-17100")
DEFAULT_PHREEQC_EXE = Path("/usr/local/bin/phreeqc")
DEFAULT_PHREEQC_DB = DEFAULT_PHREEQC_ROOT / "database" / "phreeqc.dat"
DEFAULT_OUTPUT_DIR = REPO_ROOT / "Output" / (
    "gypsum_dissolution_calcite_precipitation_"
    + datetime.now().strftime("%Y%m%d_%H%M%S")
)

WATER_DENSITY_KG_PER_M3 = 1000.0
VM_CALCITE_M3_PER_MOL = 3.69e-5
VM_GYPSUM_M3_PER_MOL = 7.42e-5
NEAR_ZERO_VOLUME_M3 = 1.0e-24


@dataclass(frozen=True)
class FitResult:
    a1: float
    k1: float
    a2: float
    k2: float
    linear: float
    rmse: float
    r2: float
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


def parse_positive_values(text: str, label: str) -> list[float]:
    values = [float(item.strip()) for item in text.split(",") if item.strip()]
    if not values:
        raise ValueError(f"{label} did not contain any values")
    bad = [value for value in values if value <= 0.0 or not math.isfinite(value)]
    if bad:
        raise ValueError(f"All {label} values must be positive finite values; bad values: {bad}")
    return values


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


def exp_linear_positive(t: np.ndarray, a1: float, k1: float, a2: float, k2: float, linear: float) -> np.ndarray:
    return (
        np.maximum(a1, 0.0) * (1.0 - np.exp(-np.maximum(k1, 0.0) * t))
        + np.maximum(a2, 0.0) * (1.0 - np.exp(-np.maximum(k2, 0.0) * t))
        + np.maximum(linear, 0.0) * t
    )


def fit_signed_exp_linear_curve(time_s: np.ndarray, signed_volume_m3: np.ndarray, mineral: str) -> FitResult:
    mask = np.isfinite(time_s) & np.isfinite(signed_volume_m3) & (time_s > 0.0)
    t = np.asarray(time_s[mask], dtype=float)
    y = np.asarray(signed_volume_m3[mask], dtype=float)
    if t.size < 4:
        raise RuntimeError(f"Not enough PHREEQC points to fit {mineral}")

    y_abs_max = float(np.max(np.abs(y))) if y.size else 0.0
    if y_abs_max <= NEAR_ZERO_VOLUME_M3:
        return FitResult(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, True)

    final_sign = 1.0 if float(y[-1]) >= 0.0 else -1.0
    y_target = np.maximum(final_sign * y, 0.0)
    y_max = float(np.max(y_target))
    if y_max <= NEAR_ZERO_VOLUME_M3:
        return FitResult(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, True)

    y_scale = max(y_max, NEAR_ZERO_VOLUME_M3)
    y_fit = y_target / y_scale
    t_span = max(float(np.max(t) - np.min(t)), 1.0)
    linear_guess = 1.0 / max(float(np.max(t)), 1.0)
    guesses = [
        (0.0, 1.0 / t_span, 0.0, 10.0 / t_span, linear_guess),
        (0.5, 1.0 / t_span, 0.0, 10.0 / t_span, 0.5 * linear_guess),
        (0.5, 10.0 / t_span, 0.5, 0.1 / t_span, 0.0),
        (1.0, 0.1 / t_span, 0.0, 1.0 / t_span, 0.0),
    ]
    upper_rate = max(1.0e3, 1.0e3 / max(float(np.min(t)), 1.0e-12))
    upper_linear = max(10.0 / max(float(np.max(t)), 1.0), 10.0 * linear_guess)
    bounds = ([0.0, 0.0, 0.0, 0.0, 0.0], [10.0, upper_rate, 10.0, upper_rate, upper_linear])

    denom_linear = float(np.sum(t * t))
    linear_slope = float(np.sum(t * y_fit) / denom_linear) if denom_linear > 0.0 else 0.0
    linear_popt = np.array([0.0, 0.0, 0.0, 0.0, max(0.0, linear_slope)], dtype=float)
    linear_pred = exp_linear_positive(t, *linear_popt)
    best: tuple[float, np.ndarray] | None = (
        float(np.sqrt(np.mean((linear_pred - y_fit) ** 2))),
        linear_popt,
    )
    for guess in guesses:
        try:
            popt, _ = curve_fit(
                exp_linear_positive,
                t,
                y_fit,
                p0=guess,
                bounds=bounds,
                maxfev=500000,
            )
        except (RuntimeError, ValueError, FloatingPointError):
            continue
        pred_abs = exp_linear_positive(t, *popt)
        rmse = float(np.sqrt(np.mean((pred_abs - y_fit) ** 2)))
        if best is None or rmse < best[0]:
            best = (rmse, popt)
    if best is None:
        raise RuntimeError(f"Exponential-linear fit failed for {mineral}")

    popt = np.asarray(best[1], dtype=float).copy()
    popt[[0, 2, 4]] *= y_scale
    signed_fit = final_sign * exp_linear_positive(t, *popt)
    rmse = float(np.sqrt(np.mean((signed_fit - y) ** 2)))
    denom = float(np.sum((y - np.mean(y)) ** 2))
    r2 = 1.0 - float(np.sum((signed_fit - y) ** 2)) / denom if denom > 0.0 else 1.0
    return FitResult(
        a1=final_sign * float(popt[0]),
        k1=max(0.0, float(popt[1])),
        a2=final_sign * float(popt[2]),
        k2=max(0.0, float(popt[3])),
        linear=final_sign * float(popt[4]),
        rmse=rmse,
        r2=r2,
        nearly_zero=False,
    )


def generate_phreeqc_input(args: argparse.Namespace, phreeqc_dir: Path) -> tuple[Path, Path, Path]:
    phreeqc_dir.mkdir(parents=True, exist_ok=True)
    pqi = phreeqc_dir / "gypsum_dissolution_calcite_precipitation.phr"
    pqo = phreeqc_dir / "gypsum_dissolution_calcite_precipitation.out"
    sel = phreeqc_dir / "gypsum_dissolution_calcite_precipitation.sel"
    water_kg = args.v_ref * WATER_DENSITY_KG_PER_M3
    step_targets = parse_positive_values(args.step_times, "--step-times") if args.step_times else None
    step_increments = (
        phreeqc_step_increments_from_targets(step_targets)
        if step_targets
        else phreeqc_step_increments(args.t_max)
    )
    steps = " ".join(f"{step:.12g}" for step in step_increments)
    text = f"""TITLE Gypsum dissolution plus calcite precipitation
# V_ref = {args.v_ref:.12e} m3, PHREEQC water = {water_kg:.12e} kgw
# Injection solution: T=25 C, pH=8.5, Ca=0, S(6)=0, Alkalinity=10 mmol/kgw as HCO3, Na charge balance

SOLUTION 1 Injection water
    temp        {args.temperature:.12e}
    units       mmol/kgw
    pH          {args.ph:.12e}
    Ca          {args.ca_mmol_per_kgw:.12e}
    S(6)        {args.s6_mmol_per_kgw:.12e}
    Alkalinity  {args.alkalinity_mmol_per_kgw:.12e} as HCO3
    Na          0.0 charge
    -water      {water_kg:.12e}

RATES
Gypsum
-start
  10 sat_index = SI("Gypsum")
  20 IF sat_index >= 0 THEN SAVE 0 : END
  30 A = PARM(1)
  40 k = PARM(2)
  50 n = PARM(3)
  60 omega = SR("Gypsum")
  70 undersat = 1 - omega
  80 IF undersat < 0 THEN undersat = 0
  90 rate = k * A * undersat^n
 100 SAVE rate * TIME
-end

Calcite
-start
  10 sat_index = SI("Calcite")
  20 IF sat_index <= 0 THEN SAVE 0 : END
  30 A = PARM(1)
  40 k = PARM(2)
  50 n = PARM(3)
  60 omega = SR("Calcite")
  70 oversat = omega - 1
  80 IF oversat < 0 THEN oversat = 0
  90 rate = -k * A * oversat^n
 100 SAVE rate * TIME
-end

KINETICS 1
Gypsum
    -m        {args.gypsum_initial_moles:.12e}
    -m0       {args.gypsum_initial_moles:.12e}
    -parms    {args.gypsum_area:.12e}  {args.gypsum_k:.12e}  {args.gypsum_order:.12e}
    -tol      1e-10
Calcite
    -m        0.0
    -m0       1.0
    -parms    {args.calcite_area:.12e}  {args.calcite_k:.12e}  {args.calcite_order:.12e}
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
    -headings Time_s pH_user SI_Calcite_user SI_Gypsum_user SR_Calcite SR_Gypsum Calcite_precip_moles Gypsum_dissolution_moles F_calcite_m3 F_gypsum_m3 Ca_mol_per_kgw Alkalinity_eq_per_kgw SO4_mol_per_kgw C4_mol_per_kgw Na_mol_per_kgw
-start
  10 water_kg = {water_kg:.12e}
  20 gypsum_dissolved = TOT("S(6)") * water_kg
  30 calcite_precip = gypsum_dissolved - TOT("Ca") * water_kg
  40 IF calcite_precip < 0 THEN calcite_precip = 0
  50 PUNCH TOTAL_TIME
  60 PUNCH -LA("H+")
  70 PUNCH SI("Calcite")
  80 PUNCH SI("Gypsum")
  90 PUNCH SR("Calcite")
 100 PUNCH SR("Gypsum")
 110 PUNCH calcite_precip
 120 PUNCH gypsum_dissolved
 130 PUNCH -calcite_precip * {args.calcite_molar_volume:.12e}
 140 PUNCH gypsum_dissolved * {args.gypsum_molar_volume:.12e}
 150 PUNCH TOT("Ca")
 160 PUNCH ALK
 170 PUNCH TOT("S(6)")
 180 PUNCH TOT("C(4)")
 190 PUNCH TOT("Na")
-end
END
"""
    pqi.write_text(text, encoding="ascii")
    return pqi, pqo, sel


def run_phreeqc(phreeqc_exe: Path, phreeqc_db: Path, pqi: Path, pqo: Path) -> None:
    completed = subprocess.run(
        [str(phreeqc_exe), str(pqi), str(pqo), str(phreeqc_db)],
        cwd=str(pqi.parent),
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
    )
    (pqi.parent / "phreeqc_run.log").write_text(completed.stdout, encoding="utf-8")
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


def write_curve_csv(path: Path, data: dict[str, np.ndarray]) -> None:
    fields = [
        "Time_s",
        "F_calcite_m3",
        "F_gypsum_m3",
        "Calcite_precip_moles",
        "Gypsum_dissolution_moles",
        "SI_Calcite_user",
        "SI_Gypsum_user",
        "Ca_mol_per_kgw",
        "Alkalinity_eq_per_kgw",
        "SO4_mol_per_kgw",
    ]
    n = len(data["Time_s"])
    with path.open("w", newline="", encoding="ascii") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        for i in range(n):
            writer.writerow({field: f"{float(data[field][i]):.12e}" for field in fields})


def write_outputs(output_dir: Path, args: argparse.Namespace, calcite: FitResult, gypsum: FitResult) -> None:
    coeffs = {
        "calcite": calcite.__dict__,
        "gypsum": gypsum.__dict__,
        "sign_convention": "positive volume is dissolution; negative volume is precipitation",
        "chemistry_mode": "gypsum_calcite_time_functions",
    }
    (output_dir / "gypsum_calcite_time_function_coefficients.json").write_text(
        json.dumps(coeffs, indent=2, sort_keys=True) + "\n",
        encoding="ascii",
    )
    env_lines = [
        "# PT environment for gypsum dissolution + calcite precipitation",
        "export RST_CHEM_MODE=gypsum_calcite_time_functions",
        f"export RST_CALCITE_A1={calcite.a1:.12e}",
        f"export RST_CALCITE_K1={calcite.k1:.12e}",
        f"export RST_CALCITE_A2={calcite.a2:.12e}",
        f"export RST_CALCITE_K2={calcite.k2:.12e}",
        f"export RST_CALCITE_L={calcite.linear:.12e}",
        f"export RST_GYPSUM_A1={gypsum.a1:.12e}",
        f"export RST_GYPSUM_K1={gypsum.k1:.12e}",
        f"export RST_GYPSUM_A2={gypsum.a2:.12e}",
        f"export RST_GYPSUM_K2={gypsum.k2:.12e}",
        f"export RST_GYPSUM_L={gypsum.linear:.12e}",
        f"export RST_DELTA_V_VREF={args.v_ref:.12e}",
        f"export RST_FRACTURE_THICKNESS={args.fracture_thickness:.12e}",
        "export RST_USE_VP_WIDTH_CORRECTION=0",
        "export RST_USE_EFFECTIVE_DIFFUSION_HEIGHT_FACTOR=0",
        "",
    ]
    (output_dir / "pt_environment_summary.txt").write_text("\n".join(env_lines), encoding="ascii")
    readme = [
        "# Gypsum Dissolution + Calcite Precipitation Time Functions",
        "",
        "Generated by `scripts/generate_gypsum_dissolution_calcite_precipitation_functions.py`.",
        "",
        "## Injection Water",
        "",
        f"- temperature: `{args.temperature:.12e}` C",
        f"- pH: `{args.ph:.12e}`",
        f"- Ca: `{args.ca_mmol_per_kgw:.12e}` mmol/kgw",
        f"- S(6): `{args.s6_mmol_per_kgw:.12e}` mmol/kgw",
        f"- Alkalinity: `{args.alkalinity_mmol_per_kgw:.12e}` mmol/kgw as HCO3",
        "- Na: charge balance",
        "",
        "## Fit",
        "",
        f"- calcite: `A1={calcite.a1:.12e}`, `k1={calcite.k1:.12e}`, `A2={calcite.a2:.12e}`, `k2={calcite.k2:.12e}`, `L={calcite.linear:.12e}`, R2: `{calcite.r2:.12e}`",
        f"- gypsum: `A1={gypsum.a1:.12e}`, `k1={gypsum.k1:.12e}`, `A2={gypsum.a2:.12e}`, `k2={gypsum.k2:.12e}`, `L={gypsum.linear:.12e}`, R2: `{gypsum.r2:.12e}`",
        "",
        "Positive volume denotes dissolution; negative volume denotes precipitation.",
    ]
    (output_dir / "README.md").write_text("\n".join(readme) + "\n", encoding="ascii")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Generate PHREEQC-derived one-dimensional time functions for gypsum dissolution plus calcite precipitation.",
    )
    parser.add_argument("--v-ref", type=positive_float, required=True, help="PHREEQC reference water volume, m3.")
    parser.add_argument("--fracture-thickness", type=positive_float, default=1.0, help="PT out-of-plane thickness, m.")
    parser.add_argument("--gypsum-area", type=positive_float, required=True, help="Gypsum reactive surface area, m2.")
    parser.add_argument("--calcite-area", type=positive_float, required=True, help="Calcite reactive surface area, m2.")
    parser.add_argument("--temperature", type=float, default=25.0, help="Solution temperature, C.")
    parser.add_argument("--ph", type=float, default=8.5, help="Solution pH.")
    parser.add_argument("--ca-mmol-per-kgw", type=nonnegative_float, default=0.0, help="Initial Ca, mmol/kgw.")
    parser.add_argument("--s6-mmol-per-kgw", type=nonnegative_float, default=0.0, help="Initial S(6), mmol/kgw.")
    parser.add_argument("--alkalinity-mmol-per-kgw", type=nonnegative_float, default=10.0, help="Initial alkalinity as HCO3, mmol/kgw.")
    parser.add_argument("--gypsum-k", type=positive_float, default=1.0e-7, help="Gypsum dissolution rate constant, mol/m2/s.")
    parser.add_argument("--calcite-k", type=positive_float, default=1.0e-7, help="Calcite precipitation rate constant, mol/m2/s.")
    parser.add_argument("--gypsum-order", type=positive_float, default=1.0, help="Gypsum undersaturation reaction order.")
    parser.add_argument("--calcite-order", type=positive_float, default=2.0, help="Calcite oversaturation reaction order.")
    parser.add_argument("--gypsum-initial-moles", type=positive_float, default=1.0e9, help="Available gypsum kinetic reactant moles.")
    parser.add_argument("--calcite-molar-volume", type=positive_float, default=VM_CALCITE_M3_PER_MOL, help="Calcite molar volume, m3/mol.")
    parser.add_argument("--gypsum-molar-volume", type=positive_float, default=VM_GYPSUM_M3_PER_MOL, help="Gypsum molar volume, m3/mol.")
    parser.add_argument("--step-times", default=None, help="Comma-separated target PHREEQC output times, s.")
    parser.add_argument("--t-max", type=positive_float, default=1.0e6, help="PHREEQC simulation duration, s.")
    parser.add_argument("--phreeqc-exe", type=Path, default=DEFAULT_PHREEQC_EXE, help="PHREEQC executable path.")
    parser.add_argument("--phreeqc-db", type=Path, default=DEFAULT_PHREEQC_DB, help="PHREEQC database path.")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR, help="Output directory.")
    parser.add_argument("--skip-existing", action="store_true", help="Reuse selected output if present.")
    return parser


def main() -> int:
    args = build_parser().parse_args()
    if not args.phreeqc_exe.exists():
        raise FileNotFoundError(f"PHREEQC executable not found: {args.phreeqc_exe}")
    if not args.phreeqc_db.exists():
        raise FileNotFoundError(f"PHREEQC database not found: {args.phreeqc_db}")

    output_dir = args.output_dir
    phreeqc_dir = output_dir / "phreeqc"
    output_dir.mkdir(parents=True, exist_ok=True)
    pqi, pqo, sel = generate_phreeqc_input(args, phreeqc_dir)
    if not (args.skip_existing and sel.exists()):
        run_phreeqc(args.phreeqc_exe, args.phreeqc_db, pqi, pqo)
    data = parse_selected_output(sel)
    write_curve_csv(output_dir / "phreeqc_extracted_volume_curves.csv", data)
    calcite_fit = fit_signed_exp_linear_curve(data["Time_s"], data["F_calcite_m3"], "calcite")
    gypsum_fit = fit_signed_exp_linear_curve(data["Time_s"], data["F_gypsum_m3"], "gypsum")
    write_outputs(output_dir, args, calcite_fit, gypsum_fit)

    print(f"[done] output: {output_dir}")
    print(f"[done] calcite A1={calcite_fit.a1:.6e}, A2={calcite_fit.a2:.6e}, L={calcite_fit.linear:.6e}, R2={calcite_fit.r2:.6f}")
    print(f"[done] gypsum A1={gypsum_fit.a1:.6e}, A2={gypsum_fit.a2:.6e}, L={gypsum_fit.linear:.6e}, R2={gypsum_fit.r2:.6f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
