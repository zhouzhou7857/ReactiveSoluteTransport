#!/usr/bin/env python3
from __future__ import annotations

import csv
import os
import subprocess
import sys
from datetime import datetime
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
OUTPUT_DIR = REPO_ROOT / "Output"
RUN_SCRIPT = REPO_ROOT / "scripts" / "run_manuscript_single_particle_segmentation.py"

DATE_TAG = os.environ.get("RST_MANUSCRIPT4_DATE", datetime.now().strftime("%Y%m%d"))
RDT_GROUP = os.environ.get(
    "RST_MANUSCRIPT4_RDT_GROUP",
    f"Manuscript4_dfn3_reaction_dt_sensitivity_ca25_dp1500_np1e7_n2_{DATE_TAG}",
)
NP_GROUP = os.environ.get(
    "RST_MANUSCRIPT4_NP_GROUP",
    f"Manuscript4_dfn3_particle_number_sensitivity_ca25_dp1500_rdt25_n2_{DATE_TAG}",
)
SEG_GROUP = os.environ.get(
    "RST_MANUSCRIPT4_SEG_GROUP",
    f"Manuscript4_dfn3_segmentation_number_sensitivity_ca25_dp1500_np1e7_rdt25_{DATE_TAG}",
)

REACTION_DTS = [10.0, 25.0, 50.0, 100.0, 500.0, 1000.0, 2000.0]
PARTICLE_NUMBERS = [100_000, 1_000_000, 10_000_000, 20_000_000]
SEGMENTATION_NUMBERS = [1, 2, 3, 4]

BASE_ENV = {
    "RST_CASES": "p16_a2p5",
    "RST_PRESSURE_DROP_PA": "1500",
    "RST_T_INJECTION": "1e7",
    "RST_T_TOTAL": "1e7",
    "RST_CA_MMOL_PER_KGW": "25",
    "RST_S6_MMOL_PER_KGW": "25",
    "RST_BTC_NB_PART": "1000000",
    "RST_SKIP_INITIAL_BTC": "1",
    "RST_PHREEQC_REFERENCE_MODE": "total_initial_aoverv",
    "RST_RESUME_EXISTING": "1",
    "RST_BTC_T_MAX": "1e7",
    "RST_BTC_T_TOTAL": "1e7",
    "RST_BTC_REACTION_DT": "1e7",
    "RST_BTC_NT": "250",
    "RST_BTC_OUTPUT_INTERVAL": "1e6",
    "RST_BTC_INJECTION_TIME": "0",
    "RST_RECORD_PARTICLE_POSITIONS": "0",
    "RST_RECORD_INITIAL_PARTICLE_POSITIONS": "0",
    "RST_WRITE_PARTICLE_CHEMISTRY_SNAPSHOTS": "0",
    "RST_RECORD_PARTICLE_HISTORIES": "0",
    "RST_USE_PROJECTION_CACHE": "0",
    "RST_RECORD_SEGMENT_TIMES": "0",
    "RST_RTM_STORE_ARRIVAL_TIMES": "0",
    "RST_ACTIVE_ONLY_PARTICLES": "1",
    "RST_ACTIVE_PARTICLE_COMPACT_INTERVAL": "100",
    "RST_STRICT_TOPO_BACKBONE": "1",
}


def rdt_label(value: float) -> str:
    return f"rdt{int(value)}s" if float(value).is_integer() else f"rdt{value:g}s".replace(".", "p")


def np_label(value: int) -> str:
    coeff, exponent = f"{value:.3g}".split("e")
    coeff = coeff.rstrip("0").rstrip(".").replace(".", "p")
    return f"np{coeff}e{int(exponent)}"


def run_complete(run_folder: Path) -> bool:
    return (
        (run_folder / "summary.csv").exists()
        and (run_folder / "btc_cases" / "p16_a2p5" / "final" / "raw_output" / "cdf.txt").exists()
        and (run_folder / "btc_cases" / "p16_a2p5" / "final" / "raw_output" / "pdf.txt").exists()
    )


def stream_run(command: list[str], env: dict[str, str], log_path: Path) -> None:
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with log_path.open("w", encoding="utf-8") as log:
        proc = subprocess.Popen(
            command,
            cwd=REPO_ROOT,
            env=env,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            bufsize=1,
        )
        assert proc.stdout is not None
        for line in proc.stdout:
            print(line, end="")
            log.write(line)
            log.flush()
        rc = proc.wait()
    if rc != 0:
        raise subprocess.CalledProcessError(rc, command)


def run_one(run_tag: str, group_dir: Path, log_name: str, nb_part: int, reaction_dt: float, segmentation_n: int) -> Path:
    run_folder = OUTPUT_DIR / run_tag
    if run_complete(run_folder):
        print(f"[reuse] {run_tag}", flush=True)
        return run_folder

    env = os.environ.copy()
    env.update(BASE_ENV)
    env.update(
        {
            "RST_RUN_TAG": run_tag,
            "RST_NB_PART": str(nb_part),
            "RST_REACTION_DT": f"{reaction_dt:g}",
            "RST_SEGMENTATION_N": str(segmentation_n),
        }
    )
    print(
        f"[run] {run_tag}: np={nb_part:g}, rdt={reaction_dt:g}, n={segmentation_n}",
        flush=True,
    )
    stream_run([sys.executable, str(RUN_SCRIPT)], env, group_dir / f"{log_name}.log")
    if not run_complete(run_folder):
        raise RuntimeError(f"Run finished but expected outputs are missing: {run_folder}")
    return run_folder


def write_index(path: Path, fieldnames: list[str], rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def write_readme(group_dir: Path, title: str, bullets: list[str]) -> None:
    lines = [f"# {title}", ""]
    lines.extend(f"- {item}" for item in bullets)
    lines.extend(
        [
            "",
            "Common settings:",
            "- DFN: `p16_a2p5`",
            "- Ca/SO4: `25 mmol/kgw`",
            "- Pressure drop: `1500 Pa`",
            "- Total injection/reaction time: `1e7 s`",
            "- PHREEQC mode: `total_initial_aoverv`",
            "- Inlet particle allocation: stochastic flux-weighted inlet sampling",
            "- Representative volume: total active inlet flux times particle time share",
            "- Final BTC: `Np = 1e6`, `reaction_dt = 1e7 s`, `Nt = 250`",
            "",
        ]
    )
    (group_dir / "README.md").write_text("\n".join(lines), encoding="utf-8")


def plot_group_scripts(rdt_group: Path, np_group: Path, seg_group: Path) -> None:
    env = os.environ.copy()
    env["RST_DFN3_RDT_GROUP_DIR"] = str(rdt_group)
    subprocess.run([sys.executable, "scripts/plot_dfn3_reaction_dt_sensitivity_single_particle.py"], cwd=REPO_ROOT, env=env, check=True)
    env = os.environ.copy()
    env["RST_DFN3_NP_GROUP_DIR"] = str(np_group)
    subprocess.run([sys.executable, "scripts/plot_dfn3_particle_number_sensitivity_single_particle.py"], cwd=REPO_ROOT, env=env, check=True)
    env = os.environ.copy()
    env["RST_DFN3_SEG_GROUP_DIR"] = str(seg_group)
    subprocess.run([sys.executable, "scripts/plot_dfn3_segmentation_number_sensitivity_total_initial_aoverv.py"], cwd=REPO_ROOT, env=env, check=True)

    env = os.environ.copy()
    env.update(
        {
            "RST_SENS_RDT_GROUP_DIR": str(rdt_group),
            "RST_SENS_NP_GROUP_DIR": str(np_group),
            "RST_SENS_SEG_GROUP_DIR": str(seg_group),
        }
    )
    subprocess.run([sys.executable, "scripts/plot_manuscript3_dfn3_sensitivity_btc_2x3.py"], cwd=REPO_ROOT, env=env, check=True)


def main() -> int:
    rdt_group = OUTPUT_DIR / RDT_GROUP
    np_group = OUTPUT_DIR / NP_GROUP
    seg_group = OUTPUT_DIR / SEG_GROUP
    for group in [rdt_group, np_group, seg_group]:
        group.mkdir(parents=True, exist_ok=True)

    rdt_rows: list[dict[str, object]] = []
    shared_rdt25: Path | None = None
    for reaction_dt in REACTION_DTS:
        label = rdt_label(reaction_dt)
        run_tag = f"{RDT_GROUP}_{label}"
        run_folder = run_one(run_tag, rdt_group, label, 10_000_000, reaction_dt, 2)
        if reaction_dt == 25.0:
            shared_rdt25 = run_folder
        rdt_rows.append({"reaction_dt_s": f"{reaction_dt:g}", "run_tag": run_folder.name, "run_folder": str(run_folder)})
    if shared_rdt25 is None:
        raise RuntimeError("Internal error: missing shared rdt25 run")
    write_index(rdt_group / "run_index.csv", ["reaction_dt_s", "run_tag", "run_folder"], rdt_rows)

    np_rows: list[dict[str, object]] = []
    for nb_part in PARTICLE_NUMBERS:
        if nb_part == 10_000_000:
            run_folder = shared_rdt25
        else:
            label = np_label(nb_part)
            run_tag = f"{NP_GROUP}_{label}"
            run_folder = run_one(run_tag, np_group, label, nb_part, 25.0, 2)
        np_rows.append({"nb_part": nb_part, "run_tag": run_folder.name, "run_folder": str(run_folder)})
    write_index(np_group / "run_index.csv", ["nb_part", "run_tag", "run_folder"], np_rows)

    seg_rows: list[dict[str, object]] = []
    for segmentation_n in SEGMENTATION_NUMBERS:
        if segmentation_n == 2:
            run_folder = shared_rdt25
        else:
            label = f"n{segmentation_n}"
            run_tag = f"{SEG_GROUP}_{label}"
            run_folder = run_one(run_tag, seg_group, label, 10_000_000, 25.0, segmentation_n)
        seg_rows.append({"segmentation_n": segmentation_n, "run_tag": run_folder.name, "run_folder": str(run_folder)})
    write_index(seg_group / "run_index.csv", ["segmentation_n", "run_tag", "run_folder"], seg_rows)

    write_readme(
        rdt_group,
        "Manuscript4 DFN3 reaction update interval sensitivity",
        ["Sensitivity variable: `t_geo = 10, 25, 50, 100, 500, 1000, 2000 s`", "Base: `Np=1e7`, `n=2`"],
    )
    write_readme(
        np_group,
        "Manuscript4 DFN3 particle number sensitivity",
        ["Sensitivity variable: `Np = 1e5, 1e6, 1e7, 2e7`", "Base: `t_geo=25 s`, `n=2`"],
    )
    write_readme(
        seg_group,
        "Manuscript4 DFN3 segmentation number sensitivity",
        ["Sensitivity variable: `n = 1, 2, 3, 4`", "Base: `Np=1e7`, `t_geo=25 s`"],
    )

    plot_group_scripts(rdt_group, np_group, seg_group)
    print(f"[done] {rdt_group}")
    print(f"[done] {np_group}")
    print(f"[done] {seg_group}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
