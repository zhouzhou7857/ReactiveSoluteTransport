#!/usr/bin/env python3
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
OUTPUT_DIR = REPO_ROOT / "Output"

RUNS = [
    ("500 Pa", "500", "Manuscript3_dfn_flow_aperture_btc_ca25_dp500_np1e6_rdt10_n4_20260620_stricttopo_server"),
    ("1500 Pa", "1500", "Manuscript3_dfn_flow_aperture_btc_ca25_dp1500_np1e6_rdt10_n4_20260620_stricttopo_server"),
    ("3000 Pa", "3000", "Manuscript3_dfn_flow_aperture_btc_ca25_dp3000_np1e6_rdt10_n4_20260620_stricttopo_server"),
]
CASES = ["p9_a1p5", "p12_a2p0", "p16_a2p5"]
COMPARE_TAG = "Manuscript3_pressure_comparison_dp500_1500_3000_ca25_np1e6_rdt10_n4_20260620_stricttopo_server"


def require(path: Path) -> None:
    if not path.exists():
        raise FileNotFoundError(path)


def run_plot_script(script_name: str, env: dict[str, str]) -> None:
    merged = os.environ.copy()
    merged.update(env)
    subprocess.run([sys.executable, str(REPO_ROOT / "scripts" / script_name)], cwd=REPO_ROOT, env=merged, check=True)


def check_single_run(run_root: Path) -> None:
    require(run_root / "summary.csv")
    for case in CASES:
        require(run_root / "pt_cases" / case / "raw_output" / "DFN_aperture_delta.txt")
        require(run_root / "pt_cases" / case / "raw_output" / "mineral_volume_timeseries.csv")
        for label in ("initial", "final"):
            btc_dir = run_root / "btc_cases" / case / label
            require(btc_dir / "raw_output" / "cdf.txt")
            require(btc_dir / "raw_output" / "pdf.txt")
            settings = btc_dir / "btc_recompute_settings.json"
            if settings.exists():
                text = settings.read_text(encoding="utf-8")
                if '"nt": 250' not in text:
                    raise RuntimeError(f"Unexpected BTC Nt in {settings}")


def plot_mechanism_overview() -> None:
    run_root = OUTPUT_DIR / RUNS[1][2]
    check_single_run(run_root)
    base_env = {
        "RST_RUN_ROOT": str(run_root),
        "RST_MECHANISM_BTC_XMIN": "1e2",
        "RST_MECHANISM_BTC_XMAX": "1e7",
        "RST_MECHANISM_BTC_YMAX_SCALED": "25",
        "RST_MECHANISM_VERTICAL_BTC_TICK_STEP_SCALED": "5",
    }
    run_plot_script(
        "plot_song_selected_paper_mechanism_figures.py",
        {**base_env, "RST_MECHANISM_BTC_KIND": "pdf"},
    )
    run_plot_script(
        "plot_song_selected_paper_mechanism_figures.py",
        {**base_env, "RST_MECHANISM_BTC_KIND": "cdf"},
    )
    print(f"[mechanism figures] {run_root / 'figures' / 'paper_mechanism'}", flush=True)


def plot_pressure_comparison() -> None:
    for _, _, tag in RUNS:
        check_single_run(OUTPUT_DIR / tag)
    compare_root = OUTPUT_DIR / COMPARE_TAG
    fig_dir = compare_root / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    pressure_runs = ";".join(f"{label}|{pressure}|Output/{tag}" for label, pressure, tag in RUNS)
    base_env = {
        "RST_PRESSURE_RUNS": pressure_runs,
        "RST_PRESSURE_COMPARE_OUT": str(fig_dir),
        "RST_PRESSURE_BASELINE_LABEL": "1500 Pa",
        "RST_PRESSURE_BTC_XMIN": "1e2",
        "RST_PRESSURE_BTC_XMAX": "1e7",
        "RST_PRESSURE_SHOW_INITIAL_BTC": "0",
    }
    run_plot_script("plot_manuscript_pressure_comparison.py", {**base_env, "RST_PRESSURE_BTC_KIND": "pdf"})
    run_plot_script("plot_manuscript_pressure_comparison.py", {**base_env, "RST_PRESSURE_BTC_KIND": "cdf"})
    run_plot_script(
        "plot_manuscript_pressure_volume_vs_x.py",
        {"RST_PRESSURE_RUNS": pressure_runs, "RST_PRESSURE_COMPARE_OUT": str(fig_dir)},
    )
    readme = compare_root / "README.md"
    readme.write_text(
        "\n".join(
            [
                "# Manuscript3 pressure comparison, np1e6 rdt10 n4",
                "",
                "This comparison repeats the Manuscript2 pressure-comparison workflow with:",
                "",
                "- Cases: DFN 1 `p9_a1p5`, DFN 2 `p12_a2p0`, DFN 3 `p16_a2p5`",
                "- Pressure drops: `500 Pa`, `1500 Pa`, `3000 Pa`",
                "- Ca/SO4: `25 mmol/kgw`",
                "- Particle count: `np = 1e6`",
                "- Reaction/geometric update interval: `rdt = 10 s`",
                "- Segmentation number: `n = 4`",
                "- Injection duration: `1e7 s`",
                "- PHREEQC reference mode: `total_initial_aoverv`",
                "- BTC particles: `1e6`, `Nt = 250`",
                "",
                "Source runs:",
                *[f"- `{label}`: `Output/{tag}`" for label, _, tag in RUNS],
                "",
                "Main outputs:",
                "- `figures/paper_fig_pressure_comparison_vertical.png`",
                "- `figures/paper_fig_pressure_comparison_vertical_cdf.png`",
                "- `figures/paper_fig_cumulative_volume_vs_x_pressure_panels.png`",
                "",
            ]
        ),
        encoding="utf-8",
    )
    print(f"[pressure figures] {fig_dir}", flush=True)


def main() -> None:
    plot_mechanism_overview()
    plot_pressure_comparison()


if __name__ == "__main__":
    main()
