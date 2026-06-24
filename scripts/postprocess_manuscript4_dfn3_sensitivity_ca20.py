#!/usr/bin/env python3
from __future__ import annotations

import csv
import os
import shutil
import subprocess
import sys
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
OUTPUT_DIR = REPO_ROOT / "Output"
FIG_DIR = REPO_ROOT / "local_publish_artifacts" / "Figure"
CASE = "p16_a2p5"

DATE_TAG = os.environ.get("RST_CAMPAIGN_DATE", "20260624")

RDT_VALUES = [10, 25, 50, 100, 500, 1000, 2000]
NP_VALUES = [100000, 1000000, 10000000, 20000000]
SEG_VALUES = [1, 2, 3, 4]

RDT_GROUP = OUTPUT_DIR / f"Manuscript4_dfn3_reaction_dt_sensitivity_ca20_dp1500_np1e7_n2_{DATE_TAG}"
NP_GROUP = OUTPUT_DIR / f"Manuscript4_dfn3_particle_number_sensitivity_ca20_dp1500_rdt25_n2_{DATE_TAG}"
SEG_GROUP = OUTPUT_DIR / f"Manuscript4_dfn3_segmentation_number_sensitivity_ca20_dp1500_np1e7_rdt25_{DATE_TAG}"


def np_label(value: int) -> str:
    mapping = {
        100000: "np1e5",
        1000000: "np1e6",
        10000000: "np1e7",
        20000000: "np2e7",
    }
    return mapping.get(value, f"np{value}")


def require_case_outputs(run_folder: Path) -> None:
    required = [
        run_folder / "summary.csv",
        run_folder / "pt_cases" / CASE / "raw_output" / "DFN_aperture_delta.txt",
        run_folder / "btc_cases" / CASE / "final" / "raw_output" / "cdf.txt",
        run_folder / "btc_cases" / CASE / "final" / "raw_output" / "pdf.txt",
    ]
    missing = [path for path in required if not path.exists()]
    if missing:
        raise FileNotFoundError(
            "Missing required outputs for "
            f"{run_folder.name}:\n" + "\n".join(f"  - {path}" for path in missing)
        )


def write_run_index(group_dir: Path, field: str, rows: list[tuple[object, str, Path]]) -> None:
    group_dir.mkdir(parents=True, exist_ok=True)
    index_path = group_dir / "run_index.csv"
    with index_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=[field, "run_tag", "run_folder"])
        writer.writeheader()
        for value, run_tag, run_folder in rows:
            require_case_outputs(run_folder)
            writer.writerow({field: value, "run_tag": run_tag, "run_folder": str(run_folder)})


def build_indexes() -> None:
    rdt_rows = []
    for value in RDT_VALUES:
        run_tag = f"{RDT_GROUP.name}_rdt{value}s"
        rdt_rows.append((value, run_tag, OUTPUT_DIR / run_tag))
    write_run_index(RDT_GROUP, "reaction_dt_s", rdt_rows)

    np_rows = []
    for value in NP_VALUES:
        run_tag = f"{NP_GROUP.name}_{np_label(value)}"
        np_rows.append((value, run_tag, OUTPUT_DIR / run_tag))
    write_run_index(NP_GROUP, "nb_part", np_rows)

    seg_rows = []
    for value in SEG_VALUES:
        run_tag = f"{SEG_GROUP.name}_n{value}"
        seg_rows.append((value, run_tag, OUTPUT_DIR / run_tag))
    write_run_index(SEG_GROUP, "segmentation_n", seg_rows)


def write_readme() -> None:
    text = f"""# Manuscript4 DFN3 sensitivity rerun

Generated from the random flux-weighted continuous inlet injection update.

Common settings:
- DFN: p16_a2p5
- Ca/SO4: 20 mmol/kgw
- Pressure drop: 1500 Pa
- Total injection/reference time: 1e7 s
- PHREEQC reference mode: total_initial_aoverv
- Strict topology backbone: enabled
- Final BTC settings: RST_BTC_REACTION_DT=1e8 s, RST_BTC_NT=200, RST_BTC_NB_PART=1e6, RST_BTC_T_MAX=1e8 s

Groups:
- {RDT_GROUP.name}: rdt = {", ".join(str(v) for v in RDT_VALUES)} s, Np = 1e7, n = 2
- {NP_GROUP.name}: Np = {", ".join(str(v) for v in NP_VALUES)}, rdt = 25 s, n = 2
- {SEG_GROUP.name}: n = {", ".join(str(v) for v in SEG_VALUES)}, Np = 1e7, rdt = 25 s
"""
    for group in [RDT_GROUP, NP_GROUP, SEG_GROUP]:
        (group / "README.md").write_text(text, encoding="utf-8")


def run_plot(script: str, env: dict[str, str]) -> None:
    merged_env = os.environ.copy()
    merged_env.update(env)
    subprocess.run([sys.executable, str(REPO_ROOT / "scripts" / script)], check=True, cwd=REPO_ROOT, env=merged_env)


def plot_all() -> None:
    run_plot("plot_dfn3_reaction_dt_sensitivity_single_particle.py", {"RST_DFN3_RDT_GROUP_DIR": str(RDT_GROUP)})
    run_plot("plot_dfn3_particle_number_sensitivity_single_particle.py", {"RST_DFN3_NP_GROUP_DIR": str(NP_GROUP)})
    run_plot("plot_dfn3_segmentation_number_sensitivity_total_initial_aoverv.py", {"RST_DFN3_SEG_GROUP_DIR": str(SEG_GROUP)})
    run_plot(
        "plot_manuscript3_dfn3_sensitivity_btc_2x3.py",
        {
            "RST_SENS_RDT_GROUP_DIR": str(RDT_GROUP),
            "RST_SENS_NP_GROUP_DIR": str(NP_GROUP),
            "RST_SENS_SEG_GROUP_DIR": str(SEG_GROUP),
        },
    )

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    for suffix in ["png", "pdf"]:
        src = FIG_DIR / f"fig_manuscript3_dfn3_sensitivity_btc_pdf_cdf_2x3.{suffix}"
        dst = FIG_DIR / f"fig_manuscript4_ca20_dfn3_sensitivity_btc_pdf_cdf_2x3.{suffix}"
        if src.exists():
            shutil.copy2(src, dst)


def main() -> None:
    build_indexes()
    write_readme()
    plot_all()
    print("Postprocessed Manuscript4 Ca20 sensitivity groups:")
    print(f"  {RDT_GROUP}")
    print(f"  {NP_GROUP}")
    print(f"  {SEG_GROUP}")


if __name__ == "__main__":
    main()
