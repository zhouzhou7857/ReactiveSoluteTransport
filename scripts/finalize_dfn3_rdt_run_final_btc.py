#!/usr/bin/env python3
from __future__ import annotations

import csv
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np


REPO_ROOT = Path(__file__).resolve().parents[1]
OUTPUT_DIR = REPO_ROOT / "Output"
INPUT_DIR = REPO_ROOT / "Input"
EXECUTABLE = REPO_ROOT / "Code" / "Release" / "ReactiveTransportPart"
EXEC_CWD = REPO_ROOT / "Code" / "Release"
CASE = "p16_a2p5"
THICKNESS = 1.0
NB_PART = 1_000_000
PROBA_TRANSFER = 0.05
SIMU_OPTION = 0
T_MIN = 1.0e-1
T_TOTAL = 1.0e7
NT = 200
SEED = 1
BTC_INJECTION_TIME = 0.0
OUTPUT_INTERVAL = 1.0e6


def parse_diagnostics(path: Path) -> dict[str, float]:
    values: dict[str, float] = {}
    for line in path.read_text(encoding="ascii").splitlines():
        parts = line.split()
        if len(parts) == 2 and parts[0] != "initial_transport_diagnostics":
            values[parts[0]] = float(parts[1])
    return values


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


def write_btc_sim(run_root: Path, run_tag: str, vref_m3: float, reaction_dt: float) -> str:
    name = f"{run_tag}_{CASE}_final_btc_sim.txt"
    path = INPUT_DIR / "Simulation_files" / name
    path.write_text(
        f"{NB_PART}\n"
        f"{PROBA_TRANSFER}\n"
        f"{SIMU_OPTION}\n"
        f"{T_MIN:.12e}\n"
        f"{T_TOTAL:.12e}\n"
        f"{NT}\n"
        f"{SEED}\n"
        f"{BTC_INJECTION_TIME:.12e}\n"
        f"{OUTPUT_INTERVAL:.12e}\n"
        f"{reaction_dt:.12e}\n"
        f"{vref_m3:.12e}\n"
        f"{THICKNESS:.12e}\n"
        "2\n",
        encoding="ascii",
    )
    dst = run_root / "new_inputs" / "Simulation_files" / name
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(path, dst)
    return name


def write_file_names(run_root: Path, domain_name: str, sim_name: str, dfn_name: str) -> Path:
    path = run_root / "new_inputs" / "file_names" / f"{CASE}_final_btc.txt"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join([domain_name, sim_name, dfn_name]) + "\n", encoding="ascii")
    return path


def run_final_btc(run_root: Path, run_tag: str, reaction_dt: float, vref_m3: float) -> None:
    domain_files = sorted((run_root / "new_inputs" / "Domain_files").glob(f"{run_tag}_{CASE}_domain.txt"))
    final_files = sorted((run_root / "new_inputs" / "DFN_files").glob(f"{run_tag}_{CASE}_final_geometry.txt"))
    if not domain_files or not final_files:
        raise FileNotFoundError("Missing domain or final geometry file")
    domain_name = domain_files[0].name
    final_name = final_files[0].name
    shutil.copy2(domain_files[0], INPUT_DIR / "Domain_files" / domain_name)
    shutil.copy2(final_files[0], INPUT_DIR / "DFN_files" / final_name)
    sim_name = write_btc_sim(run_root, run_tag, vref_m3, reaction_dt)
    names = write_file_names(run_root, domain_name, sim_name, final_name)
    case_dir = run_root / "btc_cases" / CASE / "final"
    env = dict(os.environ)
    env.update(
        {
            "RST_CHEM_MODE": "custom_delta_v",
            "RST_DELTA_V_A1": "0.0",
            "RST_DELTA_V_K1": "0.0",
            "RST_DELTA_V_A2": "0.0",
            "RST_DELTA_V_K2": "0.0",
            "RST_DELTA_V_L": "0.0",
            "RST_DELTA_V_VREF": f"{vref_m3:.16e}",
            "RST_FRACTURE_THICKNESS": f"{THICKNESS:.16e}",
            "RST_USE_VP_WIDTH_CORRECTION": "0",
            "RST_USE_EFFECTIVE_DIFFUSION_HEIGHT_FACTOR": "0",
        }
    )
    clean_main_output()
    completed = subprocess.run(
        [str(EXECUTABLE), str(names)],
        cwd=EXEC_CWD,
        text=True,
        capture_output=True,
        env=env,
        check=False,
    )
    case_dir.mkdir(parents=True, exist_ok=True)
    (case_dir / "run.log").write_text(completed.stdout + "\n\n[stderr]\n" + completed.stderr, encoding="utf-8")
    if completed.returncode != 0:
        raise RuntimeError(f"Final BTC failed; see {case_dir / 'run.log'}")
    copy_main_output(case_dir / "raw_output")
    input_dir = case_dir / "input"
    input_dir.mkdir(parents=True, exist_ok=True)
    shutil.copy2(domain_files[0], input_dir / domain_name)
    shutil.copy2(INPUT_DIR / "Simulation_files" / sim_name, input_dir / sim_name)
    shutil.copy2(final_files[0], input_dir / final_name)
    shutil.copy2(names, input_dir / "File_names.txt")


def write_summary(run_root: Path, run_tag: str, reaction_dt: float) -> None:
    raw_dir = run_root / "pt_cases" / CASE / "raw_output"
    diag = parse_diagnostics(raw_dir / "initial_transport_diagnostics.txt")
    fit = json.loads((run_root / "phreeqc" / CASE / f"{CASE}_fit_coefficients.json").read_text(encoding="utf-8"))
    delta = np.loadtxt(raw_dir / "DFN_aperture_delta.txt", comments="#")
    if delta.ndim == 1:
        delta = delta.reshape(1, -1)
    lengths = np.hypot(delta[:, 2] - delta[:, 0], delta[:, 3] - delta[:, 1])
    mineral_change = float(np.sum(2.0 * delta[:, 6] * lengths * THICKNESS))
    vref = float(diag["particle_volume"])
    a_ref = 2.0 * vref ** (2.0 / 3.0)
    row = {
        "case": CASE,
        "pressure_drop_pa": 100.0,
        "target_velocity_m_per_s": 1.0e-6,
        "calibrated_mean_velocity_m_per_s": diag["length_weighted_mean_velocity"],
        "head_drop_m": 100.0 / (1000.0 * 9.81),
        "q_in_m3_per_s": diag["inlet_flux_total"],
        "injection_duration_s": T_TOTAL,
        "vref_m3": vref,
        "total_injection_vref_m3": diag["inlet_flux_total"] * T_TOTAL,
        "nb_part": NB_PART,
        "particle_time_share_s": diag["particle_time_share"],
        "particle_volume_m3": vref,
        "sum_particle_volume_m3": vref * (NB_PART - 1),
        "active_total_length_m": diag["active_total_length"],
        "a_ref_m2": a_ref,
        "particle_surface_area_m2": a_ref,
        "reaction_dt_s": reaction_dt,
        "fit_a1_m3": fit["A1_m3"],
        "fit_k1_s_inv": fit["k1_s_inv"],
        "fit_a2_m3": fit["A2_m3"],
        "fit_k2_s_inv": fit["k2_s_inv"],
        "fit_rmse_m3": fit["rmse_m3"],
        "fit_r2": fit["r2"],
        "mineral_volume_change_m3": mineral_change,
        "precipitated_volume_m3": max(-mineral_change, 0.0),
        "min_delta_aperture_um": float(np.min(delta[:, 6]) * 1.0e6),
        "mean_delta_aperture_um": float(np.mean(delta[:, 6]) * 1.0e6),
        "pt_output_dir": str(run_root / "pt_cases" / CASE),
        "phreeqc_input": str(run_root / "phreeqc" / CASE / f"{CASE}.pqi"),
        "phreeqc_output": str(run_root / "phreeqc" / CASE / f"{CASE}.pqo"),
        "phreeqc_selected_output": str(run_root / "phreeqc" / CASE / f"{CASE}.sel"),
        "fit_curve_csv": str(run_root / "phreeqc" / CASE / f"{CASE}_fit_curve.csv"),
    }
    with (run_root / "summary.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(row.keys()))
        writer.writeheader()
        writer.writerow(row)


def main() -> None:
    if len(sys.argv) != 3:
        raise SystemExit("usage: finalize_dfn3_rdt_run_final_btc.py RUN_ROOT REACTION_DT_S")
    run_root = Path(sys.argv[1]).resolve()
    reaction_dt = float(sys.argv[2])
    run_tag = run_root.name
    raw_dir = run_root / "pt_cases" / CASE / "raw_output"
    diag = parse_diagnostics(raw_dir / "initial_transport_diagnostics.txt")
    write_summary(run_root, run_tag, reaction_dt)
    run_final_btc(run_root, run_tag, reaction_dt, float(diag["particle_volume"]))
    print(f"[done] finalized {run_root}")


if __name__ == "__main__":
    main()
