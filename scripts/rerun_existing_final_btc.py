#!/usr/bin/env python3
from __future__ import annotations

import csv
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
OUTPUT_DIR = REPO_ROOT / "Output"
INPUT_DIR = REPO_ROOT / "Input"
EXECUTABLE = REPO_ROOT / "Code" / "Release" / "ReactiveTransportPart"
EXEC_CWD = REPO_ROOT / "Code" / "Release"

CASE = os.environ.get("RST_BTC_CASE", "p16_a2p5")
THICKNESS = float(os.environ.get("RST_FRACTURE_THICKNESS", "1.0"))
NB_PART = int(float(os.environ.get("RST_BTC_NB_PART", "1000000")))
PROBA_TRANSFER = float(os.environ.get("RST_BTC_PROBA_TRANSFER", "0.05"))
SIMU_OPTION = int(float(os.environ.get("RST_BTC_SIMU_OPTION", "0")))
T_MIN = float(os.environ.get("RST_BTC_T_MIN", "1e-1"))
T_TOTAL = float(os.environ.get("RST_BTC_T_TOTAL", "1e7"))
NT = int(float(os.environ.get("RST_BTC_NT", "250")))
SEED = int(float(os.environ.get("RST_BTC_SEED", "1")))
INJECTION_TIME = float(os.environ.get("RST_BTC_INJECTION_TIME", "0.0"))
OUTPUT_INTERVAL = float(os.environ.get("RST_BTC_OUTPUT_INTERVAL", "1e6"))
REACTION_DT = float(os.environ.get("RST_BTC_REACTION_DT", "500"))


def clean_main_output() -> None:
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


def read_vref(run_root: Path) -> float:
    summary = run_root / "summary.csv"
    if summary.exists():
        with summary.open(newline="", encoding="utf-8") as f:
            row = next(csv.DictReader(f))
        for key in ("vref_m3", "particle_volume_m3"):
            if key in row and str(row[key]).strip():
                return float(row[key])
    diag = run_root / "pt_cases" / CASE / "raw_output" / "initial_transport_diagnostics.txt"
    for line in diag.read_text(encoding="ascii").splitlines():
        parts = line.split()
        if len(parts) == 2 and parts[0] == "particle_volume":
            return float(parts[1])
    raise FileNotFoundError(f"Could not determine vref for {run_root}")


def find_one(paths: list[Path], what: str) -> Path:
    if not paths:
        raise FileNotFoundError(f"Missing {what}")
    return sorted(paths)[0]


def write_simulation(run_root: Path, run_tag: str, vref_m3: float) -> str:
    name = f"{run_tag}_{CASE}_final_btc_dt{REACTION_DT:g}_nt{NT}_sim.txt"
    path = INPUT_DIR / "Simulation_files" / name
    path.write_text(
        f"{NB_PART}\n"
        f"{PROBA_TRANSFER}\n"
        f"{SIMU_OPTION}\n"
        f"{T_MIN:.12e}\n"
        f"{T_TOTAL:.12e}\n"
        f"{NT}\n"
        f"{SEED}\n"
        f"{INJECTION_TIME:.12e}\n"
        f"{OUTPUT_INTERVAL:.12e}\n"
        f"{REACTION_DT:.12e}\n"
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
    path = run_root / "new_inputs" / "file_names" / f"{CASE}_final_btc_dt{REACTION_DT:g}_nt{NT}.txt"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join([domain_name, sim_name, dfn_name]) + "\n", encoding="ascii")
    return path


def rerun_final_btc(run_root: Path) -> None:
    run_root = run_root.resolve()
    run_tag = run_root.name
    case_dir = run_root / "btc_cases" / CASE / "final"
    settings_path = case_dir / "btc_recompute_settings.json"
    if settings_path.exists() and (case_dir / "raw_output" / "cdf.txt").exists() and (case_dir / "raw_output" / "pdf.txt").exists():
        previous = json.loads(settings_path.read_text(encoding="utf-8"))
        if (
            int(previous.get("nb_part", -1)) == NB_PART
            and float(previous.get("reaction_dt_s", -1.0)) == REACTION_DT
            and int(previous.get("nt", -1)) == NT
            and float(previous.get("t_total_s", -1.0)) == T_TOTAL
        ):
            print(f"[skip] {run_root}", flush=True)
            return
    domain_file = find_one(
        list((run_root / "new_inputs" / "Domain_files").glob(f"{run_tag}_{CASE}_domain.txt")),
        f"domain file in {run_root}",
    )
    final_file = find_one(
        list((run_root / "new_inputs" / "DFN_files").glob(f"{run_tag}_{CASE}_final_geometry.txt")),
        f"final geometry in {run_root}",
    )
    vref_m3 = read_vref(run_root)

    shutil.copy2(domain_file, INPUT_DIR / "Domain_files" / domain_file.name)
    shutil.copy2(final_file, INPUT_DIR / "DFN_files" / final_file.name)
    sim_name = write_simulation(run_root, run_tag, vref_m3)
    file_names = write_file_names(run_root, domain_file.name, sim_name, final_file.name)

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
            "RST_STORE_ARRIVAL_TIMES": "1",
        }
    )
    clean_main_output()
    completed = subprocess.run(
        [str(EXECUTABLE), str(file_names)],
        cwd=EXEC_CWD,
        text=True,
        capture_output=True,
        env=env,
        check=False,
    )
    case_dir.mkdir(parents=True, exist_ok=True)
    (case_dir / "run.log").write_text(completed.stdout + "\n\n[stderr]\n" + completed.stderr, encoding="utf-8")
    if completed.returncode != 0:
        raise RuntimeError(f"Final BTC failed for {run_root}; see {case_dir / 'run.log'}")

    copy_main_output(case_dir / "raw_output")
    input_dir = case_dir / "input"
    input_dir.mkdir(parents=True, exist_ok=True)
    shutil.copy2(domain_file, input_dir / domain_file.name)
    shutil.copy2(INPUT_DIR / "Simulation_files" / sim_name, input_dir / sim_name)
    shutil.copy2(final_file, input_dir / final_file.name)
    shutil.copy2(file_names, input_dir / "File_names.txt")
    settings = {
        "case": CASE,
        "nb_part": NB_PART,
        "reaction_dt_s": REACTION_DT,
        "nt": NT,
        "t_total_s": T_TOTAL,
        "t_min_s": T_MIN,
        "seed": SEED,
        "injection_time_s": INJECTION_TIME,
        "output_interval_s": OUTPUT_INTERVAL,
        "vref_m3": vref_m3,
    }
    (case_dir / "btc_recompute_settings.json").write_text(json.dumps(settings, indent=2) + "\n", encoding="utf-8")
    print(f"[done] {run_root}", flush=True)


def run_roots_from_group(group_dir: Path) -> list[Path]:
    index = group_dir / "run_index.csv"
    if not index.exists():
        return [group_dir]
    with index.open(newline="", encoding="utf-8") as f:
        return [Path(row["run_folder"]) for row in csv.DictReader(f)]


def main() -> None:
    if len(sys.argv) < 2:
        raise SystemExit("usage: rerun_existing_final_btc.py RUN_ROOT_OR_GROUP [RUN_ROOT_OR_GROUP ...]")
    seen: set[Path] = set()
    run_roots: list[Path] = []
    for arg in sys.argv[1:]:
        for root in run_roots_from_group(Path(arg)):
            root = root.resolve()
            if root not in seen:
                seen.add(root)
                run_roots.append(root)
    for root in run_roots:
        rerun_final_btc(root)


if __name__ == "__main__":
    main()
