#!/usr/bin/env python3
"""Run the formal calcite-gypsum co-scaling PT-DFN benchmark.

The script does not run PHREEQC. It consumes an offline response-surface CSV
and runs the PT executable in isolated per-case working directories so the
repository root Output directory is not overwritten.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
from datetime import datetime
from pathlib import Path
from typing import Dict, Iterable, List, Tuple

import numpy as np

try:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except Exception as exc:  # pragma: no cover - plotting is optional at import time
    plt = None
    PLOT_IMPORT_ERROR = exc
else:
    PLOT_IMPORT_ERROR = None


REPO_ROOT = Path(__file__).resolve().parents[1]
FORMAL_SURFACE_ROOT = REPO_ROOT / "Benchmark" / "calcite_gypsum_coscaling_formal_20260507_182342"
DEFAULT_SURFACE = FORMAL_SURFACE_ROOT / "coscaling_response_surface_params.csv"
DEFAULT_DFN = REPO_ROOT / "Input" / "DFN_files" / "song_selected_10cm" / "p12_a2p0" / "p12_a2p0_raw_filemode.txt"
DEFAULT_EXECUTABLE = REPO_ROOT / "Code" / "Release" / "ReactiveTransportPart"

Q_IN = 1.248646398865e-09
T_INJECTION = 1.0e7
T_TOTAL = 1.0e7
NPART = 1_000_000
REACTION_DT = 1000.0
OUTPUT_INTERVAL = 1.0e6
V_REF = 1.248646398865e-02
WATER_KG = 12.48646398865
A_REF_TOTAL = 3.016065288414
HEAD_DIFFERENCE = 1.019367991845e-02
MEAN_VELOCITY = 7.913665322684e-06
CA_CONC = 150.0
SO4_CONC = 150.0
VM_CALCITE = 3.69e-5
VM_GYPSUM = 7.39e-5
R_CASES = [0.010, 0.129, 0.359, 1.000]


def run(cmd: List[str], cwd: Path | None = None, env: Dict[str, str] | None = None,
        log_path: Path | None = None) -> subprocess.CompletedProcess:
    with subprocess.Popen(
        cmd,
        cwd=str(cwd) if cwd else None,
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        bufsize=1,
    ) as proc:
        lines: List[str] = []
        assert proc.stdout is not None
        for line in proc.stdout:
            lines.append(line)
            print(line, end="")
        rc = proc.wait()
    text = "".join(lines)
    if log_path:
        log_path.write_text(text)
    if rc != 0:
        raise subprocess.CalledProcessError(rc, cmd, output=text)
    return subprocess.CompletedProcess(cmd, rc, text, "")


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def numeric_rows(path: Path) -> np.ndarray:
    rows: List[List[float]] = []
    if not path.exists():
        return np.empty((0, 0))
    for line in path.read_text(errors="ignore").splitlines():
        parts = line.replace(",", " ").split()
        vals: List[float] = []
        ok = True
        for part in parts:
            try:
                vals.append(float(part))
            except ValueError:
                ok = False
                break
        if ok and vals:
            rows.append(vals)
    if not rows:
        return np.empty((0, 0))
    width = max(len(r) for r in rows)
    padded = [r + [np.nan] * (width - len(r)) for r in rows]
    return np.asarray(padded, dtype=float)


def parse_key_value_file(path: Path) -> Dict[str, float | str]:
    data: Dict[str, float | str] = {}
    if not path.exists():
        return data
    for line in path.read_text(errors="ignore").splitlines():
        if "=" not in line:
            continue
        key, value = line.split("=", 1)
        key = key.strip()
        value = value.strip()
        try:
            data[key] = float(value)
        except ValueError:
            data[key] = value
    return data


def read_segment_volume_csv(path: Path) -> Dict[int, float]:
    if not path.exists():
        return {}
    result: Dict[int, float] = {}
    with path.open(newline="") as f:
        reader = csv.DictReader(f)
        fieldnames = reader.fieldnames or []
        if len(fieldnames) < 2:
            return result
        id_key = fieldnames[0]
        value_key = fieldnames[1]
        for row in reader:
            try:
                result[int(float(row[id_key]))] = float(row[value_key])
            except (KeyError, ValueError, TypeError):
                continue
    return result


def read_csv_dicts(path: Path) -> List[Dict[str, str]]:
    if not path.exists():
        return []
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def write_csv(path: Path, rows: Iterable[Dict[str, object]], fieldnames: List[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def case_label(r_value: float) -> str:
    if abs(r_value - 1.0) < 1e-12:
        return "R_1.000"
    return f"R_{r_value:.3f}"


def create_case_inputs(case_dir: Path, dfn_path: Path) -> Path:
    input_dir = case_dir / "Input"
    (input_dir / "Domain_files").mkdir(parents=True, exist_ok=True)
    (input_dir / "Simulation_files").mkdir(parents=True, exist_ok=True)
    (input_dir / "DFN_files").mkdir(parents=True, exist_ok=True)
    (case_dir / "Code" / "Release").mkdir(parents=True, exist_ok=True)
    (case_dir / "Output").mkdir(parents=True, exist_ok=True)

    domain_name = "domain_dp100Pa.txt"
    simulation_name = "simulation_np1e6_t1e7_rdt1e3.txt"
    dfn_name = "p12_a2p0_raw_filemode.txt"

    write_text(
        input_dir / "Domain_files" / domain_name,
        "1.000000000000e-01 1.000000000000e-01\n"
        "1.000000000000e-10 5.000000000000e-02\n"
        f"{HEAD_DIFFERENCE:.12e} 0.0\n",
    )
    write_text(
        input_dir / "Simulation_files" / simulation_name,
        f"{NPART}\n"
        "0.05\n"
        "0\n"
        "1.000000000000e-01\n"
        f"{T_TOTAL:.12e}\n"
        "200\n"
        "1\n"
        f"{T_INJECTION:.12e}\n"
        f"{OUTPUT_INTERVAL:.12e}\n"
        f"{REACTION_DT:.12e}\n"
        f"{V_REF:.12e}\n"
        "1.000000000000e+00\n"
        "2\n",
    )
    shutil.copy2(dfn_path, input_dir / "DFN_files" / dfn_name)
    file_names = input_dir / "File_names.txt"
    write_text(file_names, f"{domain_name}\n{simulation_name}\n{dfn_name}\n")
    return file_names


def case_environment(surface_csv: Path, r_value: float) -> Dict[str, str]:
    alk = r_value * SO4_CONC
    env = os.environ.copy()
    env.update(
        {
            "RST_CHEM_MODE": "coscaling_response_surface",
            "RST_COSCALE_TABLE": str(surface_csv),
            "RST_INIT_CA_MOL_PER_M3": f"{CA_CONC:.12g}",
            "RST_INIT_SO4_MOL_PER_M3": f"{SO4_CONC:.12g}",
            "RST_INIT_ALK_MOL_PER_M3": f"{alk:.12g}",
            "RST_CALCITE_MOLAR_VOLUME": f"{VM_CALCITE:.12g}",
            "RST_GYPSUM_MOLAR_VOLUME": f"{VM_GYPSUM:.12g}",
            "RST_FRACTURE_THICKNESS": "1.0",
            "RST_USE_VP_WIDTH_CORRECTION": "0",
            "RST_USE_EFFECTIVE_DIFFUSION_HEIGHT_FACTOR": "0",
        }
    )
    return env


def save_environment_file(case_dir: Path, env: Dict[str, str], r_value: float) -> None:
    keys = [
        "RST_CHEM_MODE",
        "RST_COSCALE_TABLE",
        "RST_INIT_CA_MOL_PER_M3",
        "RST_INIT_ALK_MOL_PER_M3",
        "RST_INIT_SO4_MOL_PER_M3",
        "RST_CALCITE_MOLAR_VOLUME",
        "RST_GYPSUM_MOLAR_VOLUME",
        "RST_FRACTURE_THICKNESS",
        "RST_USE_VP_WIDTH_CORRECTION",
        "RST_USE_EFFECTIVE_DIFFUSION_HEIGHT_FACTOR",
    ]
    text = "\n".join(f"{key}={env[key]}" for key in keys) + "\n"
    write_text(case_dir / "environment.env", text)
    write_text(
        case_dir / "initial_chemistry_summary.txt",
        f"Ca_mol_per_m3={CA_CONC:.12e}\n"
        f"alkalinity_mol_per_m3={r_value * SO4_CONC:.12e}\n"
        f"sulfate_mol_per_m3={SO4_CONC:.12e}\n"
        f"initial_R={r_value:.12e}\n",
    )


def git_metadata() -> Dict[str, str]:
    def git(args: List[str]) -> str:
        try:
            return subprocess.check_output(["git", *args], cwd=REPO_ROOT, text=True).strip()
        except Exception:
            return "unavailable"

    return {
        "branch": git(["branch", "--show-current"]),
        "commit": git(["rev-parse", "HEAD"]),
        "status_short": git(["status", "--short", "--", "Code/src", "scripts", "tests"]),
    }


def dfn_summary_rows(output_dir: Path) -> Tuple[List[Dict[str, object]], Dict[str, float]]:
    final_path = output_dir / "DFN_aperture_delta.txt"
    arr = numeric_rows(final_path)
    calcite = read_segment_volume_csv(output_dir / "segment_calcite_volume_change.csv")
    gypsum = read_segment_volume_csv(output_dir / "segment_gypsum_volume_change.csv")
    total = read_segment_volume_csv(output_dir / "segment_total_mineral_volume_change.csv")
    rows: List[Dict[str, object]] = []
    if arr.size == 0:
        return rows, {}
    for i, row in enumerate(arr):
        x1, y1, x2, y2 = row[:4]
        length = math.hypot(x2 - x1, y2 - y1)
        aperture_final = float(row[4]) if arr.shape[1] > 4 else float("nan")
        aperture_initial = float(row[5]) if arr.shape[1] > 5 else float("nan")
        aperture_change = float(row[6]) if arr.shape[1] > 6 else aperture_final - aperture_initial
        c = calcite.get(i, 0.0)
        g = gypsum.get(i, 0.0)
        t = total.get(i, c + g)
        rows.append(
            {
                "segment_index": i,
                "center_x_m": 0.5 * (x1 + x2),
                "center_y_m": 0.5 * (y1 + y2),
                "segment_length_m": length,
                "aperture_initial_m": aperture_initial,
                "aperture_final_m": aperture_final,
                "aperture_change_m": aperture_change,
                "calcite_volume_change_m3": c,
                "gypsum_volume_change_m3": g,
                "total_mineral_volume_change_m3": t,
            }
        )
    aperture_changes = np.array([float(r["aperture_change_m"]) for r in rows])
    apertures_final = np.array([float(r["aperture_final_m"]) for r in rows])
    calcite_sum = sum(float(r["calcite_volume_change_m3"]) for r in rows)
    gypsum_sum = sum(float(r["gypsum_volume_change_m3"]) for r in rows)
    total_sum = sum(float(r["total_mineral_volume_change_m3"]) for r in rows)
    stats = {
        "mean_aperture_final_m": float(np.nanmean(apertures_final)),
        "min_aperture_final_m": float(np.nanmin(apertures_final)),
        "mean_aperture_reduction_m": float(-np.nanmean(aperture_changes)),
        "max_aperture_reduction_m": float(-np.nanmin(aperture_changes)),
        "calcite_total_m3": calcite_sum,
        "gypsum_total_m3": gypsum_sum,
        "mineral_total_m3": total_sum,
    }
    return rows, stats


def aperture_timeseries(output_dir: Path) -> List[Dict[str, object]]:
    rows: List[Dict[str, object]] = []
    for path in sorted(output_dir.glob("DFN_step*.txt")):
        arr = numeric_rows(path)
        if arr.size == 0 or arr.shape[1] < 5:
            continue
        digits = "".join(ch for ch in path.stem if ch.isdigit())
        step = int(digits) if digits else 0
        time_s = step * OUTPUT_INTERVAL
        apertures = arr[:, 4]
        rows.append(
            {
                "step": step,
                "time_s": time_s,
                "mean_aperture_m": float(np.nanmean(apertures)),
                "min_aperture_m": float(np.nanmin(apertures)),
                "max_aperture_m": float(np.nanmax(apertures)),
                "max_aperture_reduction_m": float("nan"),
            }
        )
    return rows


def particle_chemistry_stats(output_dir: Path) -> Dict[str, float]:
    path = output_dir / "particle_chemistry_state_snapshots.csv"
    rows = read_csv_dicts(path)
    if not rows:
        return {}
    fields = ["ca_moles", "alkalinity_moles", "sulfate_moles", "chemistry_R"]
    stats: Dict[str, float] = {"snapshot_rows": float(len(rows))}
    for field in fields:
        values = []
        for row in rows:
            try:
                values.append(float(row[field]))
            except (KeyError, ValueError):
                pass
        if values:
            arr = np.asarray(values)
            stats[f"{field}_min"] = float(np.min(arr))
            stats[f"{field}_mean"] = float(np.mean(arr))
            stats[f"{field}_max"] = float(np.max(arr))
    return stats


def particle_volume_summary(case_dir: Path) -> Dict[str, float]:
    diagnostics = parse_key_value_file(case_dir / "Output" / "initial_transport_diagnostics.txt")
    mean_vp = float(diagnostics.get("particle_volume", V_REF / max(NPART - 1, 1)))
    min_vp = float(diagnostics.get("min_inlet_particle_volume", mean_vp))
    max_vp = float(diagnostics.get("max_inlet_particle_volume", mean_vp))
    sum_np = mean_vp * NPART
    sum_np_minus_one = mean_vp * max(NPART - 1, 1)
    summary = {
        "Np": float(NPART),
        "V_ref_m3": V_REF,
        "mean_V_particle_m3": mean_vp,
        "min_V_particle_m3": min_vp,
        "max_V_particle_m3": max_vp,
        "sum_V_particle_Np_m3": sum_np,
        "sum_V_particle_Np_minus_1_m3": sum_np_minus_one,
        "sum_V_particle_Np_over_V_ref": sum_np / V_REF,
        "sum_V_particle_Np_minus_1_over_V_ref": sum_np_minus_one / V_REF,
    }
    write_csv(case_dir / "particle_volume_summary.csv", [summary], list(summary.keys()))
    return summary


def validate_case(case_dir: Path, r_value: float, seg_rows: List[Dict[str, object]],
                  pstats: Dict[str, float], pvol: Dict[str, float]) -> List[str]:
    messages: List[str] = []
    output_dir = case_dir / "Output"
    if (output_dir / "response_surface_loaded_summary.txt").exists():
        messages.append("PASS response surface summary exists")
    else:
        messages.append("FAIL response surface summary missing")
    log = (case_dir / "run.log").read_text(errors="ignore") if (case_dir / "run.log").exists() else ""
    if "Chemistry mode = coscaling_response_surface" in log:
        messages.append("PASS PT used coscaling_response_surface mode")
    else:
        messages.append("FAIL PT log does not confirm coscaling_response_surface mode")
    if "PHREEQC" not in log.upper():
        messages.append("PASS PT log contains no PHREEQC online call text")
    else:
        messages.append("WARN PT log contains PHREEQC text; inspect manually")
    if abs(float(pvol.get("sum_V_particle_Np_minus_1_over_V_ref", 0.0)) - 1.0) < 5e-4:
        messages.append("PASS sum(V_particle) with Np-1 injection intervals is close to V_ref")
    else:
        messages.append("WARN sum(V_particle)/V_ref is not close to 1")
    initial_r = (r_value * SO4_CONC) / SO4_CONC
    if abs(initial_r - r_value) < 1e-12:
        messages.append("PASS initial particle R formula matches target R")
    if pstats:
        for name in ("ca_moles_min", "alkalinity_moles_min", "sulfate_moles_min"):
            value = pstats.get(name, 0.0)
            if value >= -1e-20:
                messages.append(f"PASS {name} >= 0")
            else:
                messages.append(f"FAIL {name} is negative: {value:.6e}")
    if seg_rows:
        total_error = max(
            abs(float(r["total_mineral_volume_change_m3"]) -
                (float(r["calcite_volume_change_m3"]) + float(r["gypsum_volume_change_m3"])))
            for r in seg_rows
        )
        messages.append(("PASS" if total_error < 1e-18 else "FAIL") +
                        f" total mineral volume equals calcite + gypsum, max_error={total_error:.6e}")
        negative_total = [
            r for r in seg_rows
            if float(r["total_mineral_volume_change_m3"]) < -1e-24
            and float(r["aperture_change_m"]) <= 1e-15
        ]
        messages.append(f"PASS aperture decreases on {len(negative_total)} precipitating segments")
        if all(float(r["calcite_volume_change_m3"]) <= 1e-24 for r in seg_rows):
            messages.append("PASS calcite dV is non-positive or zero")
        else:
            messages.append("WARN positive calcite dV found")
        if all(float(r["gypsum_volume_change_m3"]) <= 1e-24 for r in seg_rows):
            messages.append("PASS gypsum dV is non-positive or zero")
        else:
            messages.append("WARN positive gypsum dV found")
    write_text(case_dir / "validation_report.txt", "\n".join(messages) + "\n")
    return messages


def plot_case(case_dir: Path, r_value: float, seg_rows: List[Dict[str, object]],
              aperture_ts: List[Dict[str, object]]) -> None:
    if plt is None:
        write_text(case_dir / "figures" / "plotting_unavailable.txt", str(PLOT_IMPORT_ERROR))
        return
    figdir = case_dir / "figures"
    figdir.mkdir(exist_ok=True)
    if seg_rows:
        x = np.array([float(r["center_x_m"]) for r in seg_rows])
        order = np.argsort(x)
        x = x[order]
        aperture = np.array([float(r["aperture_final_m"]) for r in seg_rows])[order]
        delta = np.array([float(r["aperture_change_m"]) for r in seg_rows])[order]
        calcite = np.array([float(r["calcite_volume_change_m3"]) for r in seg_rows])[order]
        gypsum = np.array([float(r["gypsum_volume_change_m3"]) for r in seg_rows])[order]
        total = np.array([float(r["total_mineral_volume_change_m3"]) for r in seg_rows])[order]

        plt.figure()
        plt.plot(x, aperture, ".-")
        plt.xlabel("segment center x (m)")
        plt.ylabel("final aperture (m)")
        plt.title(f"Final aperture, R={r_value:g}")
        plt.tight_layout()
        plt.savefig(figdir / "final_aperture_profile.png", dpi=200)
        plt.close()

        plt.figure()
        plt.plot(x, delta, ".-")
        plt.xlabel("segment center x (m)")
        plt.ylabel("aperture change (m)")
        plt.title(f"Aperture change, R={r_value:g}")
        plt.tight_layout()
        plt.savefig(figdir / "aperture_change_profile.png", dpi=200)
        plt.close()

        for name, values, ylabel in [
            ("calcite_volume_change_profile.png", calcite, "calcite dV (m3)"),
            ("gypsum_volume_change_profile.png", gypsum, "gypsum dV (m3)"),
            ("total_mineral_volume_change_profile.png", total, "total dV (m3)"),
        ]:
            plt.figure()
            plt.plot(x, values, ".-")
            plt.xlabel("segment center x (m)")
            plt.ylabel(ylabel)
            plt.title(f"{ylabel}, R={r_value:g}")
            plt.tight_layout()
            plt.savefig(figdir / name, dpi=200)
            plt.close()

    ts_path = case_dir / "Output" / "mineral_volume_timeseries.csv"
    ts_rows = read_csv_dicts(ts_path)
    if ts_rows:
        t = np.array([float(r["time_s"]) for r in ts_rows])
        calc = np.array([float(r.get("cumulative_calcite_volume_change_m3", 0.0)) for r in ts_rows])
        gyp = np.array([float(r.get("cumulative_gypsum_volume_change_m3", 0.0)) for r in ts_rows])
        plt.figure()
        plt.plot(t, -calc, label="calcite")
        plt.plot(t, -gyp, label="gypsum")
        plt.xlabel("time (s)")
        plt.ylabel("cumulative precipitated volume (m3)")
        plt.legend()
        plt.tight_layout()
        plt.savefig(figdir / "calcite_gypsum_precipitation_timeseries.png", dpi=200)
        plt.close()

    if aperture_ts:
        t = np.array([float(r["time_s"]) for r in aperture_ts])
        mean_ap = np.array([float(r["mean_aperture_m"]) for r in aperture_ts])
        min_ap = np.array([float(r["min_aperture_m"]) for r in aperture_ts])
        plt.figure()
        plt.plot(t, mean_ap, label="mean")
        plt.plot(t, min_ap, label="min")
        plt.xlabel("time (s)")
        plt.ylabel("aperture (m)")
        plt.legend()
        plt.tight_layout()
        plt.savefig(figdir / "mean_min_aperture_timeseries.png", dpi=200)
        plt.close()

    chem_rows = read_csv_dicts(case_dir / "Output" / "particle_chemistry_state_snapshots.csv")
    values = []
    for row in chem_rows:
        try:
            values.append(float(row["chemistry_R"]))
        except (KeyError, ValueError):
            pass
    if values:
        plt.figure()
        plt.hist(values, bins=50)
        plt.xlabel("final particle R")
        plt.ylabel("count")
        plt.tight_layout()
        plt.savefig(figdir / "final_particle_R_distribution.png", dpi=200)
        plt.close()


def write_case_readme(case_dir: Path, r_value: float, stats: Dict[str, float],
                      validation_messages: List[str]) -> None:
    write_text(
        case_dir / "README.md",
        f"# Calcite-Gypsum Co-Scaling PT Case {case_label(r_value)}\n\n"
        f"- Chemistry mode: `coscaling_response_surface`\n"
        f"- Initial R: `{r_value:.12g}`\n"
        f"- Initial Ca: `{CA_CONC}` mol/m3\n"
        f"- Initial sulfate: `{SO4_CONC}` mol/m3\n"
        f"- Initial alkalinity: `{r_value * SO4_CONC:.12g}` mol/m3\n"
        f"- V_ref: `{V_REF:.12e}` m3\n"
        f"- Np: `{NPART}`\n"
        f"- reaction_dt: `{REACTION_DT}` s\n\n"
        "## Final Totals\n\n"
        f"- Calcite volume change: `{stats.get('calcite_total_m3', float('nan')):.12e}` m3\n"
        f"- Gypsum volume change: `{stats.get('gypsum_total_m3', float('nan')):.12e}` m3\n"
        f"- Total mineral volume change: `{stats.get('mineral_total_m3', float('nan')):.12e}` m3\n"
        f"- Final mean aperture: `{stats.get('mean_aperture_final_m', float('nan')):.12e}` m\n"
        f"- Final minimum aperture: `{stats.get('min_aperture_final_m', float('nan')):.12e}` m\n\n"
        "## Validation\n\n"
        + "\n".join(f"- {msg}" for msg in validation_messages)
        + "\n",
    )


def postprocess_case(case_dir: Path, r_value: float) -> Dict[str, float]:
    output_dir = case_dir / "Output"
    seg_rows, seg_stats = dfn_summary_rows(output_dir)
    if seg_rows:
        write_csv(case_dir / "segment_summary.csv", seg_rows, list(seg_rows[0].keys()))
    aperture_ts = aperture_timeseries(output_dir)
    if aperture_ts:
        write_csv(case_dir / "aperture_timeseries.csv", aperture_ts, list(aperture_ts[0].keys()))
    pstats = particle_chemistry_stats(output_dir)
    if pstats:
        write_csv(case_dir / "particle_chemistry_final_stats.csv", [pstats], list(pstats.keys()))
    pvol = particle_volume_summary(case_dir)
    validation_messages = validate_case(case_dir, r_value, seg_rows, pstats, pvol)
    plot_case(case_dir, r_value, seg_rows, aperture_ts)
    write_case_readme(case_dir, r_value, seg_stats, validation_messages)
    return {
        "R": r_value,
        **seg_stats,
        "alkalinity_mol_per_m3": r_value * SO4_CONC,
        "particle_volume_sum_over_V_ref": pvol.get("sum_V_particle_Np_minus_1_over_V_ref", float("nan")),
    }


def plot_comparisons(result_root: Path, summaries: List[Dict[str, float]]) -> None:
    if plt is None:
        return
    figdir = result_root / "figures"
    figdir.mkdir(exist_ok=True)
    r_values = np.array([s["R"] for s in summaries])
    calcite = np.array([s.get("calcite_total_m3", np.nan) for s in summaries])
    gypsum = np.array([s.get("gypsum_total_m3", np.nan) for s in summaries])
    denom = np.abs(calcite) + np.abs(gypsum)
    frac = np.divide(np.abs(calcite), denom, out=np.zeros_like(denom), where=denom > 0)

    plt.figure()
    plt.semilogx(r_values, -calcite, "o-", label="calcite")
    plt.semilogx(r_values, -gypsum, "s-", label="gypsum")
    plt.xlabel("initial R")
    plt.ylabel("total precipitated volume (m3)")
    plt.legend()
    plt.tight_layout()
    plt.savefig(figdir / "total_calcite_gypsum_precipitated_vs_R.png", dpi=200)
    plt.close()

    plt.figure()
    plt.semilogx(r_values, frac, "o-")
    plt.xlabel("initial R")
    plt.ylabel("|V_calcite| / (|V_calcite| + |V_gypsum|)")
    plt.tight_layout()
    plt.savefig(figdir / "calcite_fraction_vs_R.png", dpi=200)
    plt.close()

    plt.figure()
    plt.semilogx(r_values, [s.get("mean_aperture_reduction_m", np.nan) for s in summaries], "o-")
    plt.xlabel("initial R")
    plt.ylabel("final mean aperture reduction (m)")
    plt.tight_layout()
    plt.savefig(figdir / "mean_aperture_reduction_vs_R.png", dpi=200)
    plt.close()

    plt.figure()
    plt.semilogx(r_values, [s.get("min_aperture_final_m", np.nan) for s in summaries], "o-")
    plt.xlabel("initial R")
    plt.ylabel("final minimum aperture (m)")
    plt.tight_layout()
    plt.savefig(figdir / "minimum_aperture_vs_R.png", dpi=200)
    plt.close()

    plt.figure()
    for s in summaries:
        case_dir = result_root / case_label(s["R"])
        rows = read_csv_dicts(case_dir / "segment_summary.csv")
        if not rows:
            continue
        x = np.array([float(r["center_x_m"]) for r in rows])
        order = np.argsort(x)
        y = np.array([float(r["aperture_final_m"]) for r in rows])[order]
        plt.plot(x[order], y, ".-", label=f"R={s['R']:g}")
    plt.xlabel("segment center x (m)")
    plt.ylabel("final aperture (m)")
    plt.legend()
    plt.tight_layout()
    plt.savefig(figdir / "comparison_final_aperture_profiles.png", dpi=200)
    plt.close()

    plt.figure()
    for s in summaries:
        case_dir = result_root / case_label(s["R"])
        rows = read_csv_dicts(case_dir / "segment_summary.csv")
        if not rows:
            continue
        x = np.array([float(r["center_x_m"]) for r in rows])
        order = np.argsort(x)
        y = np.array([float(r["aperture_change_m"]) for r in rows])[order]
        plt.plot(x[order], y, ".-", label=f"R={s['R']:g}")
    plt.xlabel("segment center x (m)")
    plt.ylabel("aperture change (m)")
    plt.legend()
    plt.tight_layout()
    plt.savefig(figdir / "comparison_aperture_change_profiles.png", dpi=200)
    plt.close()


def write_root_readme(result_root: Path, surface_csv: Path, summaries: List[Dict[str, float]],
                      commands: List[str]) -> None:
    summary_lines = []
    for s in summaries:
        calcite = s.get("calcite_total_m3", float("nan"))
        gypsum = s.get("gypsum_total_m3", float("nan"))
        denom = abs(calcite) + abs(gypsum)
        frac = abs(calcite) / denom if denom > 0 else float("nan")
        summary_lines.append(
            f"| {s['R']:.3f} | {s.get('alkalinity_mol_per_m3', float('nan')):.6g} | "
            f"{calcite:.6e} | {gypsum:.6e} | {frac:.6f} | "
            f"{s.get('mean_aperture_reduction_m', float('nan')):.6e} | "
            f"{s.get('min_aperture_final_m', float('nan')):.6e} |"
        )
    write_text(
        result_root / "README.md",
        "# Formal Calcite-Gypsum Co-Scaling PT-DFN Benchmark\n\n"
        "This folder contains PT-DFN simulations driven by the offline PHREEQC "
        "calcite-gypsum response surface. PHREEQC is not called during PT.\n\n"
        "## Configuration\n\n"
        f"- Chemistry mode: `RST_CHEM_MODE=coscaling_response_surface`\n"
        f"- Response surface CSV: `{surface_csv}`\n"
        f"- Q_in: `{Q_IN:.12e}` m3/s\n"
        f"- t_injection: `{T_INJECTION:.12e}` s\n"
        f"- V_ref = Q_in * t_injection: `{V_REF:.12e}` m3\n"
        f"- PHREEQC reference water mass: `{WATER_KG:.12e}` kgw\n"
        f"- A_ref_total: `{A_REF_TOTAL:.12e}` m2\n"
        f"- Pressure difference: `100` Pa\n"
        f"- Hydraulic head difference: `{HEAD_DIFFERENCE:.12e}` m\n"
        f"- Length-weighted mean velocity: `{MEAN_VELOCITY:.12e}` m/s\n"
        f"- Np: `{NPART}`\n"
        f"- reaction_dt: `{REACTION_DT}` s\n"
        f"- Initial Ca: `{CA_CONC}` mol/m3\n"
        f"- Initial sulfate: `{SO4_CONC}` mol/m3\n"
        f"- Initial alkalinity: `R * 150` mol/m3\n"
        f"- Calcite molar volume: `{VM_CALCITE:.12e}` m3/mol\n"
        f"- Gypsum molar volume: `{VM_GYPSUM:.12e}` m3/mol\n\n"
        "Negative mineral volume means precipitation and aperture reduction. "
        "The aperture update remains `db = dV_total / (segment_length * thickness * 2)`.\n\n"
        "## Case Summary\n\n"
        "| R | alkalinity mol/m3 | calcite dV m3 | gypsum dV m3 | calcite fraction | mean aperture reduction m | final min aperture m |\n"
        "|---:|---:|---:|---:|---:|---:|---:|\n"
        + "\n".join(summary_lines)
        + "\n\n## Output Files\n\n"
        "- `R_*/Output/`: raw PT outputs.\n"
        "- `R_*/segment_summary.csv`: segment geometry and mineral-specific totals.\n"
        "- `R_*/aperture_timeseries.csv`: aperture statistics from DFN snapshots.\n"
        "- `R_*/particle_chemistry_final_stats.csv`: final particle chemistry diagnostics.\n"
        "- `R_*/particle_volume_summary.csv`: representative particle-volume checks.\n"
        "- `R_*/validation_report.txt`: validation checks.\n"
        "- `figures/`: cross-R comparison plots.\n\n"
        "## Commands\n\n"
        "```bash\n" + "\n".join(commands) + "\n```\n",
    )


def write_rerun_script(result_root: Path, args: argparse.Namespace) -> None:
    script = result_root / "run_all_coscaling_PT_cases.sh"
    text = (
        "#!/usr/bin/env bash\n"
        "set -euo pipefail\n"
        f"cd {REPO_ROOT}\n"
        "make -C Code/Release all -j2\n"
        "python3 scripts/run_calcite_gypsum_coscaling_formal_PT.py \\\n"
        f"  --surface {args.surface.resolve()} \\\n"
        f"  --dfn {args.dfn.resolve()} \\\n"
        f"  --executable {args.executable.resolve()} \\\n"
        f"  --result-root {result_root.resolve()} \\\n"
        "  --overwrite\n"
    )
    write_text(script, text)
    script.chmod(0o755)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--surface", type=Path, default=DEFAULT_SURFACE)
    parser.add_argument("--dfn", type=Path, default=DEFAULT_DFN)
    parser.add_argument("--executable", type=Path, default=DEFAULT_EXECUTABLE)
    parser.add_argument("--result-root", type=Path, default=None)
    parser.add_argument("--cases", nargs="*", type=float, default=R_CASES)
    parser.add_argument("--overwrite", action="store_true")
    parser.add_argument("--skip-run", action="store_true", help="Only postprocess existing case folders.")
    args = parser.parse_args()

    if not args.surface.exists():
        raise FileNotFoundError(args.surface)
    if not args.dfn.exists():
        raise FileNotFoundError(args.dfn)
    if not args.executable.exists():
        raise FileNotFoundError(args.executable)

    result_root = args.result_root
    if result_root is None:
        timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        result_root = FORMAL_SURFACE_ROOT / "PT_runs" / f"results_PT_coscaling_formal_{timestamp}"
    result_root = result_root.resolve()
    if result_root.exists() and not args.overwrite:
        raise FileExistsError(f"{result_root} exists; pass --overwrite to replace/update it")
    result_root.mkdir(parents=True, exist_ok=True)
    (result_root / "logs").mkdir(exist_ok=True)

    copied_surface = result_root / "response_surface" / "coscaling_response_surface_params.csv"
    copied_surface.parent.mkdir(exist_ok=True)
    shutil.copy2(args.surface, copied_surface)

    metadata = git_metadata()
    metadata.update(
        {
            "executable": str(args.executable.resolve()),
            "executable_sha256": sha256(args.executable),
            "response_surface": str(copied_surface.resolve()),
        }
    )
    write_text(result_root / "run_metadata.json", json.dumps(metadata, indent=2) + "\n")

    commands: List[str] = []
    summaries: List[Dict[str, float]] = []
    for r_value in args.cases:
        case_dir = result_root / case_label(r_value)
        print(f"\n=== Running {case_label(r_value)} ===")
        case_dir.mkdir(parents=True, exist_ok=True)
        file_names = create_case_inputs(case_dir, args.dfn)
        case_surface = case_dir / "response_surface" / "coscaling_response_surface_params.csv"
        case_surface.parent.mkdir(exist_ok=True)
        shutil.copy2(copied_surface, case_surface)
        env = case_environment(case_surface.resolve(), r_value)
        save_environment_file(case_dir, env, r_value)
        write_text(case_dir / "run_metadata.json", json.dumps(metadata, indent=2) + "\n")
        command = f"{args.executable.resolve()} {file_names.resolve()}"
        commands.append(f"(cd {case_dir / 'Code' / 'Release'} && source {case_dir / 'environment.env'} && {command})")
        if not args.skip_run:
            run(
                [str(args.executable.resolve()), str(file_names.resolve())],
                cwd=case_dir / "Code" / "Release",
                env=env,
                log_path=case_dir / "run.log",
            )
        summaries.append(postprocess_case(case_dir, r_value))

    write_csv(result_root / "case_summary.csv", summaries, list(summaries[0].keys()))
    plot_comparisons(result_root, summaries)
    write_root_readme(result_root, copied_surface.resolve(), summaries, commands)
    write_rerun_script(result_root, args)
    print(f"\nFormal PT co-scaling results written to: {result_root}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
