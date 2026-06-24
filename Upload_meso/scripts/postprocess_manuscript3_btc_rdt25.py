#!/usr/bin/env python3
from __future__ import annotations

import csv
import importlib.util
import os
import subprocess
import sys
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
OUTPUT_DIR = REPO_ROOT / "Output"

RUNS = [
    ("500 Pa", "500", "Manuscript3_dfn_flow_aperture_btc_ca25_dp500_np1e6_rdt25_n2_20260614_fixed"),
    ("1500 Pa", "1500", "Manuscript3_dfn_flow_aperture_btc_ca25_dp1500_np1e6_rdt25_n2_20260614_fixed"),
    ("3000 Pa", "3000", "Manuscript3_dfn_flow_aperture_btc_ca25_dp3000_np1e6_rdt25_n2_20260614_fixed"),
]
CASES = ["p9_a1p5", "p12_a2p0", "p16_a2p5"]


def load_workflow_module(run_tag: str, pressure: str):
    env_updates = {
        "RST_RUN_TAG": run_tag,
        "RST_CASES": ",".join(CASES),
        "RST_PRESSURE_DROP_PA": pressure,
        "RST_T_INJECTION": "1e7",
        "RST_T_TOTAL": "1e7",
        "RST_CA_MMOL_PER_KGW": "25",
        "RST_S6_MMOL_PER_KGW": "25",
        "RST_NB_PART": "1000000",
        "RST_BTC_NB_PART": "1000000",
        "RST_REACTION_DT": "25",
        "RST_SEGMENTATION_N": "2",
        "RST_SKIP_INITIAL_BTC": "0",
        "RST_PHREEQC_REFERENCE_MODE": "total_initial_aoverv",
        "RST_BTC_T_MAX": "1e7",
        "RST_BTC_REACTION_DT": "25",
        "RST_BTC_NT": "250",
    }
    old_env = {key: os.environ.get(key) for key in env_updates}
    os.environ.update(env_updates)
    try:
        module_name = f"_m3_workflow_{pressure}"
        spec = importlib.util.spec_from_file_location(
            module_name,
            REPO_ROOT / "scripts" / "run_manuscript_single_particle_segmentation.py",
        )
        if spec is None or spec.loader is None:
            raise RuntimeError("Could not load run_manuscript_single_particle_segmentation.py")
        module = importlib.util.module_from_spec(spec)
        sys.modules[module_name] = module
        spec.loader.exec_module(module)
        return module
    finally:
        for key, value in old_env.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value


def check_btc_settings(run_root: Path) -> None:
    for case in CASES:
        for label in ("initial", "final"):
            case_dir = run_root / "btc_cases" / case / label
            settings = case_dir / "btc_recompute_settings.json"
            cdf = case_dir / "raw_output" / "cdf.txt"
            pdf = case_dir / "raw_output" / "pdf.txt"
            if not settings.exists() or not cdf.exists() or not pdf.exists():
                raise FileNotFoundError(f"Missing recomputed BTC output: {case_dir}")
            text = settings.read_text(encoding="utf-8")
            if '"reaction_dt_s": 25.0' not in text or '"nt": 250' not in text:
                raise RuntimeError(f"Unexpected BTC settings: {settings}")


def rebuild_single_run_figures(label: str, pressure: str, run_tag: str) -> None:
    module = load_workflow_module(run_tag, pressure)
    run_root = OUTPUT_DIR / run_tag
    check_btc_settings(run_root)
    with (run_root / "summary.csv").open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    pt_dirs = {case: module.PT_DIR / case for case in module.CASES}
    btc_dirs = {}
    for case in module.CASES:
        btc_dirs[(case, "initial")] = module.BTC_DIR / case / "initial"
        btc_dirs[(case, "final")] = module.BTC_DIR / case / "final"
    module.FIG_DIR.mkdir(parents=True, exist_ok=True)
    module.plot_figures(rows, pt_dirs, btc_dirs)
    module.write_readme()
    print(f"[single-run figures] {label}: {run_root / 'figures'}", flush=True)


def run_plot_script(script_name: str, env: dict[str, str]) -> None:
    merged = os.environ.copy()
    merged.update(env)
    subprocess.run([sys.executable, str(REPO_ROOT / "scripts" / script_name)], cwd=REPO_ROOT, env=merged, check=True)


def rebuild_pressure_comparison() -> None:
    compare_root = OUTPUT_DIR / "Manuscript3_pressure_comparison_dp500_1500_3000_ca25_np1e6_rdt25_n2_20260614_fixed"
    fig_dir = compare_root / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    pressure_runs = ";".join(f"{label}|{pressure}|Output/{tag}" for label, pressure, tag in RUNS)
    base_env = {
        "RST_PRESSURE_RUNS": pressure_runs,
        "RST_PRESSURE_COMPARE_OUT": str(fig_dir),
        "RST_PRESSURE_BASELINE_LABEL": "1500 Pa",
    }
    run_plot_script("plot_manuscript_pressure_comparison.py", {**base_env, "RST_PRESSURE_BTC_KIND": "pdf"})
    run_plot_script("plot_manuscript_pressure_comparison.py", {**base_env, "RST_PRESSURE_BTC_KIND": "cdf"})
    run_plot_script("plot_manuscript_pressure_volume_vs_x.py", {"RST_PRESSURE_RUNS": pressure_runs, "RST_PRESSURE_COMPARE_OUT": str(fig_dir)})
    print(f"[pressure figures] {fig_dir}", flush=True)


def main() -> None:
    for label, pressure, run_tag in RUNS:
        rebuild_single_run_figures(label, pressure, run_tag)
    rebuild_pressure_comparison()


if __name__ == "__main__":
    main()
