#!/usr/bin/env python3
from __future__ import annotations

import csv
import os
import shutil
import subprocess
import tempfile
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
CHEMISTRY_CPP = REPO_ROOT / "Code" / "src" / "Chemistry" / "Chemistry.cpp"
RELEASE_DIR = REPO_ROOT / "Code" / "Release"
EXECUTABLE = RELEASE_DIR / "ReactiveTransportPart"
PROJECT_INCLUDE_FLAGS = [
    "-I",
    "/home/zhouw/softs/",
    "-I",
    "/home/zhouw/softs/boost/py37/gcc95/1.76.0/include/",
    "-I",
    "/home/zhouw/softs/cgal/gcc95/5.5.2/include/",
    "-I",
    str(REPO_ROOT / "Library"),
    "-I",
    "/usr/include/suitesparse/",
    "-I",
    "/usr/include/GL/",
]


def run(cmd: list[str], *, cwd: Path | None = None, env: dict[str, str] | None = None, timeout: int = 120) -> subprocess.CompletedProcess[str]:
    completed = subprocess.run(
        cmd,
        cwd=str(cwd) if cwd is not None else None,
        env=env,
        text=True,
        capture_output=True,
        timeout=timeout,
        check=False,
    )
    if completed.returncode != 0:
        print(completed.stdout)
        print(completed.stderr)
        raise RuntimeError(f"command failed with status {completed.returncode}: {' '.join(cmd)}")
    return completed


def compile_and_run_harness(source: Path, binary_dir: Path, env: dict[str, str]) -> None:
    binary = binary_dir / source.stem
    run(
        [
            "g++",
            "-std=gnu++14",
            "-O2",
            "-frounding-math",
            *PROJECT_INCLUDE_FLAGS,
            str(source),
            str(CHEMISTRY_CPP),
            "-o",
            str(binary),
        ],
        cwd=REPO_ROOT,
        timeout=120,
    )
    run([str(binary)], cwd=REPO_ROOT, env=env, timeout=30)


def write_runtime_inputs(runtime_root: Path, simulation_mode: int = 2) -> Path:
    input_dir = runtime_root / "Input"
    (input_dir / "Domain_files").mkdir(parents=True, exist_ok=True)
    (input_dir / "Simulation_files").mkdir(parents=True, exist_ok=True)
    (input_dir / "DFN_files").mkdir(parents=True, exist_ok=True)
    (runtime_root / "Output").mkdir(parents=True, exist_ok=True)
    (runtime_root / "Code" / "Release").mkdir(parents=True, exist_ok=True)

    domain_name = "coscale_test_domain.txt"
    simulation_name = "coscale_test_simulation.txt"
    dfn_name = "coscale_test_dfn.txt"

    (input_dir / "Domain_files" / domain_name).write_text(
        "\n".join(
            [
                "0.1 0.1",
                "1.0e-30 0.05",
                "1.0e-3 0.0",
                "",
            ]
        ),
        encoding="ascii",
    )
    (input_dir / "Simulation_files" / simulation_name).write_text(
        "\n".join(
            [
                "20",       # particles
                "0.05",     # transfer probability
                "0",        # infinite matrix
                "1.0e-3",   # t_min
                "20.0",     # t_max
                "10",       # Nt
                "1",        # seed
                "0.0",      # instantaneous injection
                "10.0",     # output interval
                "5.0",      # reaction_dt
                "1.0e-6",   # Vref
                "1.0",      # thickness
                str(simulation_mode),
                "",
            ]
        ),
        encoding="ascii",
    )
    (input_dir / "DFN_files" / dfn_name).write_text(
        "\n".join(
            [
                "file",
                "1",
                "-5.0e-2 0.0 5.0e-2 0.0 1.0e-3",
                "",
            ]
        ),
        encoding="ascii",
    )
    file_names = input_dir / "File_names.txt"
    file_names.write_text(
        "\n".join([domain_name, simulation_name, dfn_name, ""]),
        encoding="ascii",
    )
    return file_names


def write_artificial_surface(path: Path) -> None:
    with path.open("w", newline="", encoding="ascii") as f:
        writer = csv.writer(f)
        writer.writerow(
            [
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
        )
        writer.writerow(["1", "-1e-8", "0", "0", "1e9", "-1e-8", "0", "0", "1e9"])
        writer.writerow(["2", "-1e-8", "0", "0", "1e9", "-1e-8", "0", "0", "1e9"])


def read_first_aperture(path: Path) -> float:
    lines = [line.strip() for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
    for line in lines:
        if line.startswith("#") or line.startswith("x1 "):
            continue
        parts = line.split()
        if len(parts) >= 5:
            return float(parts[4])
    raise RuntimeError(f"no aperture row found in {path}")


def assert_nonzero_segment_output(path: Path) -> float:
    with path.open(newline="", encoding="ascii") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        raise AssertionError(f"{path} has no segment rows")
    total = sum(float(row["cumulative_volume_change_m3"]) for row in rows)
    if total == 0.0:
        raise AssertionError(f"{path} has zero accumulated volume")
    return total


def build_release_executable() -> None:
    run(["make", "-C", str(RELEASE_DIR), "all", "-j2"], cwd=REPO_ROOT, timeout=240)
    if not EXECUTABLE.exists():
        raise FileNotFoundError(EXECUTABLE)


def run_existing_gypsum_pilot_smoke(runtime_root: Path) -> None:
    input_dir = runtime_root / "Input"
    (input_dir / "Domain_files").mkdir(parents=True, exist_ok=True)
    (input_dir / "Simulation_files").mkdir(parents=True, exist_ok=True)
    (input_dir / "DFN_files").mkdir(parents=True, exist_ok=True)
    (runtime_root / "Output").mkdir(parents=True, exist_ok=True)
    (runtime_root / "Code" / "Release").mkdir(parents=True, exist_ok=True)

    domain_name = "benchmark_gsf10_domain_pilot_fast2_t1e3.txt"
    simulation_name = "benchmark_gsf10_sim_pilot_fast2_t1e3.txt"
    dfn_name = "benchmark_gsf10_dfn_n10.txt"
    shutil.copy2(REPO_ROOT / "Input" / "Domain_files" / domain_name, input_dir / "Domain_files" / domain_name)
    shutil.copy2(REPO_ROOT / "Input" / "Simulation_files" / simulation_name, input_dir / "Simulation_files" / simulation_name)
    shutil.copy2(REPO_ROOT / "Input" / "DFN_files" / dfn_name, input_dir / "DFN_files" / dfn_name)
    file_names = input_dir / "File_names.txt"
    file_names.write_text("\n".join([domain_name, simulation_name, dfn_name, ""]), encoding="ascii")

    env = os.environ.copy()
    env["RST_CHEM_MODE"] = "gypsum_fast2"
    env.pop("RST_COSCALE_TABLE", None)
    run([str(EXECUTABLE), str(file_names)], cwd=runtime_root / "Code" / "Release", env=env, timeout=120)
    for required_output in ["DFN.txt", "DFN_aperture_delta.txt", "mineral_volume_timeseries.csv"]:
        if not (runtime_root / "Output" / required_output).exists():
            raise AssertionError(f"existing gypsum pilot did not write {required_output}")


def run_missing_csv_check(runtime_root: Path) -> None:
    file_names = write_runtime_inputs(runtime_root, simulation_mode=1)
    env = os.environ.copy()
    env["RST_CHEM_MODE"] = "coscaling_response_surface"
    env.pop("RST_COSCALE_TABLE", None)
    completed = subprocess.run(
        [str(EXECUTABLE), str(file_names)],
        cwd=runtime_root / "Code" / "Release",
        env=env,
        text=True,
        capture_output=True,
        timeout=30,
        check=False,
    )
    combined = completed.stdout + completed.stderr
    if completed.returncode == 0:
        raise AssertionError("co-scaling mode without RST_COSCALE_TABLE unexpectedly succeeded")
    if "RST_COSCALE_TABLE is required" not in combined:
        raise AssertionError(f"missing clear RST_COSCALE_TABLE error, output was:\n{combined}")


def run_minimal_integration(runtime_root: Path) -> None:
    file_names = write_runtime_inputs(runtime_root, simulation_mode=2)
    surface = runtime_root / "coscaling_response_surface_params.csv"
    write_artificial_surface(surface)
    env = os.environ.copy()
    env["RST_CHEM_MODE"] = "coscaling_response_surface"
    env["RST_COSCALE_TABLE"] = str(surface)
    env["RST_INIT_CA_MOL_PER_M3"] = "1e9"
    env["RST_INIT_ALK_MOL_PER_M3"] = "1e9"
    env["RST_INIT_SO4_MOL_PER_M3"] = "1e9"
    run([str(EXECUTABLE), str(file_names)], cwd=runtime_root / "Code" / "Release", env=env, timeout=120)

    output_dir = runtime_root / "Output"
    initial_aperture = read_first_aperture(output_dir / "DFN_step000000.txt")
    final_aperture = read_first_aperture(output_dir / "DFN.txt")
    if not final_aperture < initial_aperture:
        raise AssertionError(f"expected aperture decrease, initial={initial_aperture}, final={final_aperture}")

    calcite_total = assert_nonzero_segment_output(output_dir / "segment_calcite_volume_change.csv")
    gypsum_total = assert_nonzero_segment_output(output_dir / "segment_gypsum_volume_change.csv")
    total = assert_nonzero_segment_output(output_dir / "segment_total_mineral_volume_change.csv")
    if abs(total - (calcite_total + gypsum_total)) > 1.0e-18:
        raise AssertionError("total mineral output does not equal calcite + gypsum")
    if calcite_total >= 0.0 or gypsum_total >= 0.0 or total >= 0.0:
        raise AssertionError("minimal co-scaling integration should precipitate both minerals")


def main() -> int:
    env = os.environ.copy()
    env.pop("RST_CHEM_MODE", None)
    env.pop("RST_COSCALE_TABLE", None)

    with tempfile.TemporaryDirectory(prefix="rst_coscaling_tests_") as tmp:
        tmp_path = Path(tmp)
        compile_and_run_harness(REPO_ROOT / "tests" / "chemistry_scaling_validation.cpp", tmp_path, env)
        compile_and_run_harness(REPO_ROOT / "tests" / "chemistry_coscaling_validation.cpp", tmp_path, env)

        build_release_executable()
        gypsum_root = tmp_path / "gypsum_pilot_runtime"
        run_existing_gypsum_pilot_smoke(gypsum_root)
        missing_csv_root = tmp_path / "missing_csv_runtime"
        run_missing_csv_check(missing_csv_root)
        integration_root = tmp_path / "integration_runtime"
        run_minimal_integration(integration_root)

    print("All calcite-gypsum co-scaling validation tests passed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
