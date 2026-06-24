#!/usr/bin/env python3
"""Run manuscript single-fracture gypsum benchmarks with total-reference chemistry.

Both benchmarks use one PHREEQC reference system per velocity:

    V_ref = Q_in * t_injection
    V_mineral,0 = V_ref
    A_ref = 2 * fracture_length * out_of_plane_thickness
    or A_ref = V_ref * 2 / b_mean_initial

Particle tracking then distributes the fixed PHREEQC cumulative law with
DeltaV_particle = DeltaV_ref * V_particle / V_ref.
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import os
import shutil
import subprocess
import sys
from dataclasses import asdict
from datetime import datetime
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
OUTPUT_DIR = REPO_ROOT / "Output"
PRECIP_SOURCE = (
    REPO_ROOT
    / "Output"
    / "Manuscript2_gypsum_single_fracture_10cm_ap5mm_precipitation_total_reference_initial_AoverV（沉淀bench使用，新增局部体积修正）"
    / "scripts_snapshot"
    / "run_total_injection_reference_volume_precipitation_benchmark.py"
)
DISS_SOURCE_DIR = (
    REPO_ROOT
    / "Output"
    / "Manuscript2_gypsum_single_fracture_10cm_ap5mm_dissolution_total_reference_initial_AoverV（溶解bench使用，新增局部体积修正）"
)
DISS_SOURCE = DISS_SOURCE_DIR / "run_fixed_np1e5_gypsum_dissolution.py"
DISS_PLOT_SOURCE = DISS_SOURCE_DIR / "plot_and_analyze_results.py"

AREA_RULE_LABELS = {
    "fixed_fracture_area": "total_reference_area",
    "initial_aoverv": "total_reference_initial_AoverV",
}


def area_rule_description(area_rule: str) -> str:
    if area_rule == "initial_aoverv":
        return "total injected water volume and initial local A/V = 2 / b_mean_initial"
    return "total injected water volume and fixed two-wall fracture area"


def initial_aoverv_area(vref_m3: float, aperture_m: float) -> float:
    if aperture_m <= 0.0:
        raise ValueError(f"Initial mean aperture must be positive, got {aperture_m}")
    return vref_m3 * 2.0 / aperture_m


def load_module(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load module from {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def common_runtime_env() -> dict[str, str]:
    env = dict(os.environ)
    env.update(
        {
            "RST_RECORD_PARTICLE_POSITIONS": env.get("RST_RECORD_PARTICLE_POSITIONS", "0"),
            "RST_RECORD_INITIAL_PARTICLE_POSITIONS": env.get("RST_RECORD_INITIAL_PARTICLE_POSITIONS", "0"),
            "RST_WRITE_PARTICLE_CHEMISTRY_SNAPSHOTS": env.get("RST_WRITE_PARTICLE_CHEMISTRY_SNAPSHOTS", "0"),
            "RST_RECORD_PARTICLE_HISTORIES": env.get("RST_RECORD_PARTICLE_HISTORIES", "0"),
            "RST_USE_PROJECTION_CACHE": env.get("RST_USE_PROJECTION_CACHE", "0"),
            "RST_RECORD_SEGMENT_TIMES": env.get("RST_RECORD_SEGMENT_TIMES", "0"),
            "RST_ACTIVE_ONLY_PARTICLES": env.get("RST_ACTIVE_ONLY_PARTICLES", "1"),
            "RST_ACTIVE_PARTICLE_COMPACT_INTERVAL": env.get("RST_ACTIVE_PARTICLE_COMPACT_INTERVAL", "100"),
        }
    )
    return env


def configure_precipitation_module(
    base,
    timestamp: str,
    area_rule: str,
    thickness_m: float | None = None,
    porosity: float | None = None,
):
    run_tag = (
        "Manuscript_gypsum_single_fracture_10cm_ap5mm_precipitation_"
        f"{AREA_RULE_LABELS[area_rule]}_{timestamp}"
    )
    bench_dir = REPO_ROOT / "Output" / "Benchmark" / "gypsum_single_fracture_10cm_ap5mm"
    run_root = bench_dir / f"results_{run_tag}"
    output_root = OUTPUT_DIR / run_tag

    base.REPO_ROOT = REPO_ROOT
    base.INPUT_DIR = REPO_ROOT / "Input"
    base.OUTPUT_DIR = OUTPUT_DIR
    base.BENCH_DIR = bench_dir
    base.OLD_RESULTS_DIR = bench_dir / "results_snapshot"
    base.OLD_OUTPUT_RESULTS_DIR = OUTPUT_DIR / "benchmark_gypsum_single_fracture_10cm_ap5mm"
    base.EXECUTABLE = REPO_ROOT / "Code" / "Release" / "ReactiveTransportPart"
    base.EXEC_CWD = REPO_ROOT / "Code" / "Release"

    base.RUN_TIMESTAMP = timestamp
    base.RUN_TAG = run_tag
    base.RUN_ROOT = run_root
    base.RUN_OUTPUT_ROOT = output_root
    base.PHREEQC_DIR = run_root / "phreeqc"
    base.PT_CASE_DIR = run_root / "pt_cases"
    base.FIG_DIR = run_root / "figures"
    base.VALIDATION_DIR = run_root / "validation"
    base.LOG_DIR = run_root / "logs"
    base.ORIGINAL_INPUT_COPY_DIR = run_root / "copied_original_inputs"
    base.NEW_INPUT_COPY_DIR = run_root / "new_inputs"
    base.SCRIPT_SNAPSHOT_DIR = run_root / "scripts_snapshot"
    base.DOMAIN_NAME = f"{run_tag}_domain_{{label}}.txt"
    base.SIM_NAME = f"{run_tag}_sim_{{label}}.txt"
    base.DFN_NAME = f"{run_tag}_dfn_n{{segments}}.txt"
    if thickness_m is not None:
        base.THICKNESS = thickness_m
        base.A_REF_M2 = 2.0 * base.LENGTH * base.THICKNESS
        base.A_REF_CM2 = base.A_REF_M2 * 1.0e4
    if porosity is not None:
        base.POROSITY = porosity

    return output_root


def patch_precipitation_area_rule(base, area_rule: str) -> None:
    if area_rule != "initial_aoverv":
        return

    original_compute_setup = base.compute_setup

    def compute_setup_initial_aoverv(travel_time: float):
        setup = original_compute_setup(travel_time)
        area_m2 = initial_aoverv_area(setup.vref_m3, base.APERTURE)
        setup.reactive_area_m2 = area_m2
        setup.reactive_area_cm2 = area_m2 * 1.0e4
        return setup

    original_generate_phreeqc_input = base.generate_phreeqc_input

    def generate_phreeqc_input_initial_aoverv(setup):
        pqi, pqo, fit_csv = original_generate_phreeqc_input(setup)
        text = pqi.read_text(encoding="utf-8")
        text = text.replace(
            "Reactive surface area is fixed to the two-wall fracture area",
            "Reactive surface area preserves the initial local A/V = 2/b_mean",
        )
        text = text.replace("# A_ref        =", "# A_ref = V_ref*2/b_mean_initial =")
        pqi.write_text(text, encoding="utf-8")
        return pqi, pqo, fit_csv

    base.compute_setup = compute_setup_initial_aoverv
    base.generate_phreeqc_input = generate_phreeqc_input_initial_aoverv


def patch_precipitation_reaction_dt(base, reaction_dt_s: float | None) -> None:
    if reaction_dt_s is None:
        return

    def write_simulation_file_fixed_rdt(label: str, travel_time: float, vref: float) -> str:
        name = base.SIM_NAME.format(label=label)
        path = base.INPUT_DIR / "Simulation_files" / name
        output_interval = min(1.0e4, max(travel_time / 10.0, 1.0))
        path.write_text(
            f"{base.NB_PART}\n"
            f"{base.PROBA_TRANSFER}\n"
            f"{base.SIMU_OPTION}\n"
            f"{base.T_MIN:.6e}\n"
            f"{base.GLOBAL_TOTAL_TIME:.6e}\n"
            f"{base.NT}\n"
            f"{base.SEED}\n"
            f"{base.GLOBAL_INJECTION_TIME:.6e}\n"
            f"{output_interval:.6e}\n"
            f"{reaction_dt_s:.6e}\n"
            f"{vref:.12e}\n"
            f"{base.THICKNESS:.12e}\n",
            encoding="ascii",
        )
        base.mirror_new_input(path, "Simulation_files")
        return name

    base.write_simulation_file = write_simulation_file_fixed_rdt


def run_precipitation(
    timestamp: str,
    prepare_only: bool,
    area_rule: str,
    thickness_m: float | None = None,
    reaction_dt_s: float | None = None,
    porosity: float | None = None,
) -> Path:
    base = load_module(PRECIP_SOURCE, "manuscript_precip_total_reference")
    output_root = configure_precipitation_module(base, timestamp, area_rule, thickness_m, porosity)
    patch_precipitation_area_rule(base, area_rule)
    patch_precipitation_reaction_dt(base, reaction_dt_s)
    if prepare_only:
        base.ensure_dirs()
        setups = [base.compute_setup(travel_time) for travel_time in base.TRAVEL_TIMES]
        base.write_json(
            base.RUN_ROOT / "parameter_summary.json",
            {
                "run_tag": base.RUN_TAG,
                "nb_part": base.NB_PART,
                "porosity": base.POROSITY,
                "segment_counts": base.SEGMENT_COUNTS,
                "travel_time_cases": [asdict(setup) for setup in setups],
                "area_rule": area_rule,
                "chemistry_reference": area_rule_description(area_rule),
            },
        )
        shutil.copytree(base.RUN_ROOT, output_root, dirs_exist_ok=True)
        return output_root

    old_env = os.environ.copy()
    os.environ.update(common_runtime_env())
    try:
        base.main()
    finally:
        os.environ.clear()
        os.environ.update(old_env)
    return output_root


def configure_dissolution_module(
    diss,
    timestamp: str,
    area_rule: str,
    thickness_m: float | None = None,
    porosity: float | None = None,
):
    run_tag = (
        "Manuscript_gypsum_single_fracture_10cm_ap5mm_dissolution_"
        f"{AREA_RULE_LABELS[area_rule]}_{timestamp}"
    )
    run_root = OUTPUT_DIR / run_tag
    diss.RUN_ROOT = run_root
    diss.REPO_ROOT = REPO_ROOT
    diss.INPUT_DIR = REPO_ROOT / "Input"
    diss.OUTPUT_DIR = OUTPUT_DIR
    diss.EXECUTABLE = REPO_ROOT / "Code" / "Release" / "ReactiveTransportPart"
    diss.EXEC_CWD = REPO_ROOT / "Code" / "Release"
    diss.RUN_TAG = run_tag
    diss.NEW_INPUT_DIR = run_root / "generated_inputs"
    diss.PHREEQC_DIR = run_root / "phreeqc"
    diss.PT_DIR = run_root / "pt_cases"
    diss.LOG_DIR = run_root / "logs"
    if thickness_m is not None:
        diss.THICKNESS_M = thickness_m
    if porosity is not None:
        diss.POROSITY = porosity
    return run_root


def patch_dissolution_total_reference(diss, area_rule: str):
    def build_case_parameters_total_reference(reaction_dt_s: float):
        rows = []
        particle_time_share_s = diss.T_INJECTION_S / (diss.NB_PART - 1)
        fixed_fracture_area_m2 = 2.0 * diss.LENGTH_M * diss.THICKNESS_M
        for travel_time_s in diss.TRAVEL_TIMES_S:
            label = diss.label_for_time(travel_time_s)
            velocity_m_s = diss.LENGTH_M / travel_time_s
            q_in_m3_s = velocity_m_s * diss.APERTURE_M * diss.THICKNESS_M
            injected_volume_m3 = q_in_m3_s * diss.T_INJECTION_S
            particle_volume_m3 = q_in_m3_s * particle_time_share_s
            head_drop_m = diss.head_drop_for_velocity(velocity_m_s)
            pressure_drop_pa = diss.RHO_KG_M3 * diss.GRAVITY_M_S2 * head_drop_m
            gypsum_moles = injected_volume_m3 / diss.GYPSUM_MOLAR_VOLUME_M3_MOL
            if area_rule == "initial_aoverv":
                phreeqc_area_m2 = initial_aoverv_area(injected_volume_m3, diss.APERTURE_M)
            else:
                phreeqc_area_m2 = fixed_fracture_area_m2
            rows.append(
                diss.CaseParameters(
                    case=label,
                    travel_time_s=travel_time_s,
                    velocity_m_s=velocity_m_s,
                    reynolds=diss.RHO_KG_M3 * velocity_m_s * diss.APERTURE_M / diss.MU_PA_S,
                    head_drop_m=head_drop_m,
                    pressure_drop_pa=pressure_drop_pa,
                    q_in_m3_s=q_in_m3_s,
                    nb_part=diss.NB_PART,
                    particle_time_share_s=particle_time_share_s,
                    particle_volume_m3=particle_volume_m3,
                    sum_particle_volume_m3=particle_volume_m3 * diss.NB_PART,
                    sum_particle_volume_over_injected_volume=(particle_volume_m3 * diss.NB_PART) / injected_volume_m3,
                    injection_duration_s=diss.T_INJECTION_S,
                    total_time_s=diss.T_TOTAL_S,
                    reaction_dt_s=reaction_dt_s,
                    output_interval_s=diss.OUTPUT_INTERVAL_S,
                    length_m=diss.LENGTH_M,
                    aperture_m=diss.APERTURE_M,
                    thickness_m=diss.THICKNESS_M,
                    segments=diss.SEGMENTS,
                    segment_length_m=diss.LENGTH_M / diss.SEGMENTS,
                    phreeqc_water_kg=injected_volume_m3 * 1000.0,
                    phreeqc_gypsum_solid_volume_m3=injected_volume_m3,
                    phreeqc_gypsum_moles=gypsum_moles,
                    phreeqc_surface_area_m2=phreeqc_area_m2,
                    phreeqc_rate_mol_m2_s=diss.GYPSUM_RATE_MOL_M2_S,
                    vref_m3=injected_volume_m3,
                    domain_file=f"{diss.RUN_TAG}_{label}_domain.txt",
                    simulation_file=f"{diss.RUN_TAG}_{label}_sim.txt",
                    dfn_file=f"{diss.RUN_TAG}_n{diss.SEGMENTS}_dfn.txt",
                    file_names=str(diss.NEW_INPUT_DIR / "file_names" / f"{label}.txt"),
                )
            )
        return rows

    def write_readme_total_reference(cases, prepared_only: bool) -> None:
        fixed_fracture_area_m2 = 2.0 * diss.LENGTH_M * diss.THICKNESS_M
        lines = [
            f"# {diss.RUN_TAG}",
            "",
            "Purpose: manuscript gypsum dissolution benchmark rerun using total-reference chemistry.",
            "",
            "Core setup:",
            f"- fracture length: {diss.LENGTH_M:.6e} m",
            f"- initial aperture: {diss.APERTURE_M:.6e} m",
            f"- out-of-plane thickness: {diss.THICKNESS_M:.6e} m",
            f"- segments: {diss.SEGMENTS}",
            f"- injected water: pure water",
            f"- total/injection time: {diss.T_TOTAL_S:.6e} s",
            f"- particle count: {diss.NB_PART}",
            f"- matrix porosity parameter: {diss.POROSITY:.12e}",
            "- PHREEQC reference volume: Vref = Q_in * t_injection for each velocity case",
            "- PHREEQC mineral amount: initial gypsum solid volume = Vref",
            f"- PHREEQC area rule: {area_rule_description(area_rule)}",
            f"- fixed two-wall area: {fixed_fracture_area_m2:.12e} m2",
            f"- initial A/V value: {2.0 / diss.APERTURE_M:.12e} 1/m",
            "- PT scaling: dV_particle = dV_ref * V_particle / Vref",
            f"- gypsum kinetic dissolution rate constant: {diss.GYPSUM_RATE_MOL_M2_S:.6e} mol/m2/s",
            "",
            "Velocity cases:",
        ]
        for case in cases:
            lines.append(
                f"- {case.case}: t_cross={case.travel_time_s:.6e} s, "
                f"u={case.velocity_m_s:.6e} m/s, Vref={case.vref_m3:.12e} m3, "
                f"Aref={case.phreeqc_surface_area_m2:.12e} m2, "
                f"V_particle={case.particle_volume_m3:.12e} m3"
            )
        if prepared_only:
            lines.extend(["", "Status: prepare-only completed; PHREEQC and PT were not run."])
        (diss.RUN_ROOT / "README.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    diss.build_case_parameters = build_case_parameters_total_reference
    diss.write_readme = write_readme_total_reference


def run_dissolution(
    timestamp: str,
    prepare_only: bool,
    area_rule: str,
    thickness_m: float | None = None,
    reaction_dt_s: float | None = None,
    porosity: float | None = None,
) -> Path:
    diss = load_module(DISS_SOURCE, "manuscript_dissolution_total_reference")
    run_root = configure_dissolution_module(diss, timestamp, area_rule, thickness_m, porosity)
    patch_dissolution_total_reference(diss, area_rule)

    diss.ensure_dirs()
    cases = diss.build_case_parameters(reaction_dt_s if reaction_dt_s is not None else diss.DEFAULT_REACTION_DT_S)
    diss.write_input_parameter_summary(cases)
    diss.write_all_inputs(cases)
    diss.write_readme(cases, prepared_only=prepare_only)
    shutil.copy2(DISS_SOURCE, run_root / DISS_SOURCE.name)
    shutil.copy2(DISS_PLOT_SOURCE, run_root / DISS_PLOT_SOURCE.name)
    if thickness_m is not None:
        plot_path = run_root / DISS_PLOT_SOURCE.name
        plot_text = plot_path.read_text(encoding="utf-8")
        plot_text = plot_text.replace("THICKNESS_M = 0.1", f"THICKNESS_M = {thickness_m:.16g}")
        plot_path.write_text(plot_text, encoding="utf-8")
    shutil.copy2(Path(__file__), run_root / Path(__file__).name)
    (run_root / "algorithm_summary.json").write_text(
        json.dumps(
            {
                "area_rule": area_rule,
                "chemistry_reference": area_rule_description(area_rule),
                "pt_scaling_rule": "dV_particle = dV_ref * V_particle / V_ref",
                "fixed_fracture_area_m2": 2.0 * diss.LENGTH_M * diss.THICKNESS_M,
                "initial_mean_aperture_m": diss.APERTURE_M,
                "initial_a_over_v_1_per_m": 2.0 / diss.APERTURE_M,
                "porosity": diss.POROSITY,
                "source_case": str(DISS_SOURCE_DIR),
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    if prepare_only:
        return run_root

    old_env = os.environ.copy()
    os.environ.update(common_runtime_env())
    try:
        diss.run_all(cases)
    finally:
        os.environ.clear()
        os.environ.update(old_env)
    diss.write_readme(cases, prepared_only=False)

    subprocess.run(
        [sys.executable, str(run_root / DISS_PLOT_SOURCE.name)],
        cwd=run_root,
        check=True,
        text=True,
    )
    return run_root


def write_group_readme(group_root: Path, precip_root: Path | None, diss_root: Path | None, area_rule: str) -> None:
    group_root.mkdir(parents=True, exist_ok=True)
    lines = [
        "# Manuscript Single-Fracture Total-Reference Benchmarks",
        "",
        "This folder indexes the gypsum single-fracture benchmark reruns that use total-reference chemistry.",
        "",
        "Algorithm:",
        "- PHREEQC water volume is the total injected volume for the velocity case.",
        "- Initial reactive mineral volume is set equal to that water volume.",
        f"- PHREEQC reactive surface area rule: {area_rule_description(area_rule)}.",
        "- Particle tracking distributes the PHREEQC law by `V_particle / V_ref`.",
        "",
        "Runs:",
    ]
    if precip_root is not None:
        lines.append(f"- Precipitation: `{precip_root}`")
    if diss_root is not None:
        lines.append(f"- Dissolution: `{diss_root}`")
    (group_root / "README.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--case",
        choices=["both", "precipitation", "dissolution"],
        default="both",
        help="benchmark case to run",
    )
    parser.add_argument("--prepare-only", action="store_true", help="write inputs/summaries without running PHREEQC/PT")
    parser.add_argument("--timestamp", default=datetime.now().strftime("%Y%m%d_%H%M%S"))
    parser.add_argument(
        "--area-rule",
        choices=["fixed_fracture_area", "initial_aoverv"],
        default="fixed_fracture_area",
        help="PHREEQC reference-area rule",
    )
    parser.add_argument(
        "--thickness-m",
        type=float,
        default=None,
        help="Override out-of-plane fracture thickness in meters.",
    )
    parser.add_argument(
        "--reaction-dt",
        type=float,
        default=None,
        help="Override operator-split RTM time step in seconds.",
    )
    parser.add_argument(
        "--porosity",
        type=float,
        default=None,
        help="Override matrix porosity parameter written to domain files.",
    )
    args = parser.parse_args()

    if not PRECIP_SOURCE.exists():
        raise FileNotFoundError(PRECIP_SOURCE)
    if not DISS_SOURCE.exists():
        raise FileNotFoundError(DISS_SOURCE)

    precip_root = None
    diss_root = None
    if args.case in {"both", "precipitation"}:
        print("[precipitation] total-reference benchmark", flush=True)
        precip_root = run_precipitation(
            args.timestamp,
            args.prepare_only,
            args.area_rule,
            args.thickness_m,
            args.reaction_dt,
            args.porosity,
        )
        print(precip_root, flush=True)
    if args.case in {"both", "dissolution"}:
        print("[dissolution] total-reference benchmark", flush=True)
        diss_root = run_dissolution(
            args.timestamp,
            args.prepare_only,
            args.area_rule,
            args.thickness_m,
            args.reaction_dt,
            args.porosity,
        )
        print(diss_root, flush=True)

    group_root = OUTPUT_DIR / f"Manuscript_gypsum_single_fracture_{AREA_RULE_LABELS[args.area_rule]}_benchmarks_{args.timestamp}"
    write_group_readme(group_root, precip_root, diss_root, args.area_rule)
    print(group_root, flush=True)


if __name__ == "__main__":
    main()
