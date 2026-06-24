#!/usr/bin/env python3
from __future__ import annotations

import os
import subprocess
import sys
from datetime import datetime
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
OUTPUT_DIR = REPO_ROOT / "Output"
RUN_SCRIPT = REPO_ROOT / "scripts" / "run_manuscript_single_particle_segmentation.py"

RUN_GROUP = os.environ.get(
    "RST_DFN3_SEG_GROUP",
    f"Manuscript_dfn3_segmentation_number_sensitivity_total_initial_AoverV_{datetime.now().strftime('%Y%m%d_%H%M%S')}",
)
SEGMENTATION_NUMBERS = [
    int(float(item))
    for item in os.environ.get("RST_DFN3_SEG_VALUES", "1,2,3,4,5").split(",")
    if item.strip()
]
BASELINE_N4_RUN_OVERRIDE = os.environ.get("RST_DFN3_SEG_BASELINE_N4_RUN")
NB_PART = os.environ.get("RST_NB_PART", "1000000")
BTC_NB_PART = os.environ.get("RST_BTC_NB_PART", "100000")
REACTION_DT = os.environ.get("RST_REACTION_DT", "100")
PHREEQC_REFERENCE_MODE = os.environ.get("RST_PHREEQC_REFERENCE_MODE", "total_initial_aoverv")
CA_MMOL_PER_KGW = os.environ.get("RST_CA_MMOL_PER_KGW", "50")
S6_MMOL_PER_KGW = os.environ.get("RST_S6_MMOL_PER_KGW", "50")
PRESSURE_DROP_PA = os.environ.get("RST_PRESSURE_DROP_PA", "100")


def main() -> None:
    group_dir = OUTPUT_DIR / RUN_GROUP
    group_dir.mkdir(parents=True, exist_ok=True)

    rows = ["segmentation_n,run_tag,run_folder"]
    for segmentation_n in SEGMENTATION_NUMBERS:
        label = f"n{segmentation_n}"
        if segmentation_n == 4 and BASELINE_N4_RUN_OVERRIDE:
            baseline = Path(BASELINE_N4_RUN_OVERRIDE)
            if not baseline.is_absolute():
                baseline = REPO_ROOT / baseline
            final_cdf = baseline / "btc_cases" / "p16_a2p5" / "final" / "raw_output" / "cdf.txt"
            if (baseline / "summary.csv").exists() and final_cdf.exists():
                print(f"[reuse] segmentation_n=4 -> {baseline}", flush=True)
                rows.append(f"{segmentation_n},{baseline.name},{baseline}")
                continue
        run_tag = f"{RUN_GROUP}_{label}"
        run_folder = OUTPUT_DIR / run_tag
        final_cdf = run_folder / "btc_cases" / "p16_a2p5" / "final" / "raw_output" / "cdf.txt"
        if (run_folder / "summary.csv").exists() and final_cdf.exists():
            print(f"[reuse] segmentation_n={segmentation_n} -> {run_folder}", flush=True)
            rows.append(f"{segmentation_n},{run_tag},{run_folder}")
            continue

        env = dict(os.environ)
        env.update(
            {
                "RST_RUN_TAG": run_tag,
                "RST_CASES": "p16_a2p5",
                "RST_PRESSURE_DROP_PA": PRESSURE_DROP_PA,
                "RST_T_INJECTION": "1e7",
                "RST_T_TOTAL": "1e7",
                "RST_CA_MMOL_PER_KGW": CA_MMOL_PER_KGW,
                "RST_S6_MMOL_PER_KGW": S6_MMOL_PER_KGW,
                "RST_NB_PART": NB_PART,
                "RST_BTC_NB_PART": BTC_NB_PART,
                "RST_REACTION_DT": REACTION_DT,
                "RST_SEGMENTATION_N": str(segmentation_n),
                "RST_SKIP_INITIAL_BTC": "1",
                "RST_PHREEQC_REFERENCE_MODE": PHREEQC_REFERENCE_MODE,
                "RST_RESUME_EXISTING": "1",
                "RST_BTC_T_MAX": os.environ.get("RST_BTC_T_MAX", "1e7"),
                "RST_BTC_REACTION_DT": os.environ.get("RST_BTC_REACTION_DT", "1e7"),
                "RST_BTC_NT": os.environ.get("RST_BTC_NT", "250"),
                "RST_RECORD_PARTICLE_POSITIONS": "0",
                "RST_RECORD_INITIAL_PARTICLE_POSITIONS": "0",
                "RST_WRITE_PARTICLE_CHEMISTRY_SNAPSHOTS": "0",
                "RST_RECORD_PARTICLE_HISTORIES": "0",
                "RST_USE_PROJECTION_CACHE": "0",
                "RST_RECORD_SEGMENT_TIMES": "0",
                "RST_RTM_STORE_ARRIVAL_TIMES": "0",
                "RST_ACTIVE_ONLY_PARTICLES": "1",
                "RST_ACTIVE_PARTICLE_COMPACT_INTERVAL": "100",
            }
        )
        log_path = group_dir / f"{label}.log"
        print(f"[run] segmentation_n={segmentation_n} -> {run_folder}", flush=True)
        completed = subprocess.run(
            [sys.executable, str(RUN_SCRIPT)],
            cwd=REPO_ROOT,
            text=True,
            capture_output=True,
            env=env,
            check=False,
        )
        log_path.write_text(completed.stdout + "\n\n[stderr]\n" + completed.stderr, encoding="utf-8")
        if completed.returncode != 0:
            raise RuntimeError(f"Run failed for {label}; see {log_path}")
        rows.append(f"{segmentation_n},{run_tag},{run_folder}")

    (group_dir / "run_index.csv").write_text("\n".join(rows) + "\n", encoding="utf-8")
    print(f"[done] wrote {group_dir}")


if __name__ == "__main__":
    main()
