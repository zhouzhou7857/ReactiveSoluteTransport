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
REACTION_DT = float(os.environ.get("RST_BTC_REACTION_DT", "1e7"))
LABELS = [item.strip() for item in os.environ.get("RST_BTC_LABELS", "initial,final").split(",") if item.strip()]


def safe_run_tag(run_root: Path) -> str:
    raw = run_root.name.split()[0]
    return "".join(ch if ch.isascii() and (ch.isalnum() or ch in "._-") else "_" for ch in raw)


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


def copy2_if_different(src: Path, dst: Path) -> None:
    src = src.resolve()
    dst = dst.resolve()
    if src == dst:
        return
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dst)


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


def load_summary_rows(run_root: Path) -> dict[str, dict[str, str]]:
    with (run_root / "summary.csv").open(newline="", encoding="utf-8") as f:
        return {row["case"]: row for row in csv.DictReader(f)}


def vref_for_case(run_root: Path, case: str, summaries: dict[str, dict[str, str]]) -> float:
    row = summaries.get(case)
    if row:
        for key in ("vref_m3", "particle_volume_m3"):
            if key in row and str(row[key]).strip():
                return float(row[key])
    diag = run_root / "pt_cases" / case / "raw_output" / "initial_transport_diagnostics.txt"
    for line in diag.read_text(encoding="ascii").splitlines():
        parts = line.split()
        if len(parts) == 2 and parts[0] == "particle_volume":
            return float(parts[1])
    raise FileNotFoundError(f"Could not determine vref for {run_root} {case}")


def resolve_reference(run_root: Path, input_dir: Path, subdir: str, ref: str, case: str) -> Path:
    rel = Path(ref)
    candidates = [
        input_dir / rel.name,
        input_dir / rel,
        run_root / "new_inputs" / subdir / rel.name,
        run_root / "new_inputs" / subdir / rel,
        INPUT_DIR / subdir / rel,
        INPUT_DIR / subdir / rel.name,
        run_root / "copied_original_inputs" / rel,
        run_root / "pt_cases" / case / "input" / rel.name,
    ]
    for path in candidates:
        if path.exists():
            return path
    raise FileNotFoundError(f"Could not resolve {ref} in {run_root}")


def find_input_files(run_root: Path, case: str, label: str) -> tuple[Path, Path]:
    input_dir = run_root / "btc_cases" / case / label / "input"
    names = input_dir / "File_names.txt"
    if not names.exists():
        names = run_root / "new_inputs" / "file_names" / f"{case}_{label}_btc.txt"
    if names.exists():
        lines = [line.strip() for line in names.read_text(encoding="utf-8").splitlines() if line.strip()]
        if len(lines) >= 3:
            domain = resolve_reference(run_root, input_dir, "Domain_files", lines[0], case)
            dfn = resolve_reference(run_root, input_dir, "DFN_files", lines[2], case)
            return domain, dfn
    domain_files = sorted(path for path in input_dir.glob("*_domain.txt") if path.is_file())
    dfn_files = sorted(
        path
        for path in input_dir.glob("*.txt")
        if path.is_file()
        and path.name != "File_names.txt"
        and "_sim" not in path.name
        and "_domain" not in path.name
    )
    if not domain_files or not dfn_files:
        raise FileNotFoundError(f"Missing domain or DFN file in {input_dir}")
    return domain_files[0], dfn_files[0]


def write_simulation(run_root: Path, case: str, label: str, vref_m3: float) -> str:
    name = f"{safe_run_tag(run_root)}_{case}_{label}_btc_dt{REACTION_DT:g}_nt{NT}_sim.txt"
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
        encoding="utf-8",
    )
    dst = run_root / "new_inputs" / "Simulation_files" / name
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(path, dst)
    return name


def write_file_names(run_root: Path, case: str, label: str, domain_name: str, sim_name: str, dfn_name: str) -> Path:
    path = run_root / "new_inputs" / "file_names" / f"{case}_{label}_btc_dt{REACTION_DT:g}_nt{NT}.txt"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join([domain_name, sim_name, dfn_name]) + "\n", encoding="utf-8")
    return path


def settings_match(settings_path: Path) -> bool:
    if not settings_path.exists():
        return False
    settings = json.loads(settings_path.read_text(encoding="utf-8"))
    return (
        int(settings.get("nb_part", -1)) == NB_PART
        and float(settings.get("reaction_dt_s", -1.0)) == REACTION_DT
        and int(settings.get("nt", -1)) == NT
        and float(settings.get("t_total_s", -1.0)) == T_TOTAL
        and float(settings.get("injection_time_s", -1.0)) == INJECTION_TIME
    )


def rerun_btc(run_root: Path, case: str, label: str, summaries: dict[str, dict[str, str]]) -> None:
    case_dir = run_root / "btc_cases" / case / label
    raw_dir = case_dir / "raw_output"
    settings_path = case_dir / "btc_recompute_settings.json"
    if settings_match(settings_path) and (raw_dir / "cdf.txt").exists() and (raw_dir / "pdf.txt").exists():
        print(f"[skip] {run_root.name} {case} {label}", flush=True)
        return

    input_dir = case_dir / "input"
    domain_file, dfn_file = find_input_files(run_root, case, label)
    vref_m3 = vref_for_case(run_root, case, summaries)

    copy2_if_different(domain_file, INPUT_DIR / "Domain_files" / domain_file.name)
    copy2_if_different(dfn_file, INPUT_DIR / "DFN_files" / dfn_file.name)
    sim_name = write_simulation(run_root, case, label, vref_m3)
    file_names = write_file_names(run_root, case, label, domain_file.name, sim_name, dfn_file.name)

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
        raise RuntimeError(f"BTC failed for {run_root} {case} {label}; see {case_dir / 'run.log'}")

    copy_main_output(raw_dir)
    if not (raw_dir / "cdf.txt").exists() or not (raw_dir / "pdf.txt").exists():
        raise RuntimeError(f"BTC did not produce cdf.txt/pdf.txt for {run_root} {case} {label}; see {case_dir / 'run.log'}")
    input_dir.mkdir(parents=True, exist_ok=True)
    copy2_if_different(domain_file, input_dir / domain_file.name)
    copy2_if_different(INPUT_DIR / "Simulation_files" / sim_name, input_dir / sim_name)
    copy2_if_different(dfn_file, input_dir / dfn_file.name)
    copy2_if_different(file_names, input_dir / "File_names.txt")
    settings = {
        "case": case,
        "label": label,
        "nb_part": NB_PART,
        "reaction_dt_s": REACTION_DT,
        "nt": NT,
        "t_total_s": T_TOTAL,
        "t_min_s": T_MIN,
        "seed": SEED,
        "injection_time_s": INJECTION_TIME,
        "output_interval_s": OUTPUT_INTERVAL,
        "vref_m3": vref_m3,
        "domain_file": domain_file.name,
        "dfn_file": dfn_file.name,
    }
    settings_path.write_text(json.dumps(settings, indent=2) + "\n", encoding="utf-8")
    print(f"[done] {run_root.name} {case} {label}", flush=True)


def cases_for_run(run_root: Path) -> list[str]:
    cases = sorted(path.name for path in (run_root / "btc_cases").iterdir() if path.is_dir())
    env_cases = os.environ.get("RST_BTC_CASES")
    if env_cases:
        wanted = [item.strip() for item in env_cases.split(",") if item.strip()]
        cases = [case for case in wanted if case in cases]
    return cases


def main() -> None:
    if len(sys.argv) < 2:
        raise SystemExit("usage: rerun_existing_btc_cases.py RUN_ROOT [RUN_ROOT ...]")
    seen: set[Path] = set()
    for arg in sys.argv[1:]:
        run_root = Path(arg).resolve()
        if run_root in seen:
            continue
        seen.add(run_root)
        summaries = load_summary_rows(run_root)
        for case in cases_for_run(run_root):
            for label in LABELS:
                rerun_btc(run_root, case, label, summaries)


if __name__ == "__main__":
    main()
