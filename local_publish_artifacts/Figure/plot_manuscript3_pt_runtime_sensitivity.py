#!/usr/bin/env python3
"""Plot PT main-program runtime for Manuscript3 sensitivity cases."""

from __future__ import annotations

import csv
import re
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "local_publish_artifacts" / "Figure"

RDT_NP1E7_ROOT = ROOT / "Output/Manuscript3_dfn3_reaction_dt_sensitivity_ca25_dp1500_np1e7_n2_20260612"
RDT_NP1E5_ROOT = ROOT / "Output/Manuscript3_dfn3_reaction_dt_sensitivity_ca25_dp1500_np1e5_n2_20260611"
NP_ROOT = ROOT / "Output/Manuscript3_dfn3_particle_number_sensitivity_ca25_dp1500_rdt25_n2_20260612"
N_ROOT = ROOT / "Output/Manuscript3_dfn3_segmentation_number_sensitivity_ca25_dp1500_np1e7_rdt25_20260612"

N2_REFERENCE = (
    ROOT
    / "Output/Manuscript3_dfn3_particle_number_sensitivity_ca25_dp1500_rdt25_n2_20260612"
    / "Manuscript3_dfn3_particle_number_sensitivity_ca25_dp1500_rdt25_n2_20260612_np1e7"
)

RE_TOTAL = re.compile(r"Timing total for all steps:\s*([0-9.eE+-]+)\s*s")
RE_CPU = re.compile(r"CPU Time =\s*([0-9.eE+-]+)")


def parse_runtime(log_path: Path) -> tuple[float, float | None]:
    text = log_path.read_text(errors="ignore")
    totals = RE_TOTAL.findall(text)
    cpus = RE_CPU.findall(text)
    if not totals:
        raise ValueError(f"No PT total runtime found in {log_path}")
    total_s = float(totals[-1])
    cpu_s = float(cpus[-1]) if cpus else None
    return total_s, cpu_s


def collect_by_regex(root: Path, pattern: re.Pattern[str], label: str) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for log_path in sorted(root.glob("*/pt_cases/p16_a2p5/run.log")):
        case_dir = log_path.parents[2]
        match = pattern.search(case_dir.name)
        if not match:
            continue
        value_text = match.group(1)
        value = float(value_text.replace("e", "E")) if "e" in value_text.lower() else float(value_text)
        total_s, cpu_s = parse_runtime(log_path)
        rows.append(
            {
                "sensitivity": label,
                "parameter_value": value,
                "case_dir": str(case_dir.relative_to(ROOT)),
                "pt_total_s": total_s,
                "pt_cpu_s": cpu_s,
                "pt_total_h": total_s / 3600.0,
            }
        )
    return sorted(rows, key=lambda row: float(row["parameter_value"]))


def collect_rows() -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    rdt_np1e7 = collect_by_regex(RDT_NP1E7_ROOT, re.compile(r"_rdt([0-9]+)s"), "rdt_np1e7_n2")
    rdt_np1e5 = collect_by_regex(RDT_NP1E5_ROOT, re.compile(r"_rdt([0-9]+)s"), "rdt_np1e5_n2_supplement")
    np_rows = collect_by_regex(NP_ROOT, re.compile(r"_np([0-9.eE+-]+)$"), "particle_number")
    n_rows = collect_by_regex(N_ROOT, re.compile(r"_n([0-9]+)$"), "segmentation_number")

    n2_log = N2_REFERENCE / "pt_cases/p16_a2p5/run.log"
    if n2_log.exists():
        total_s, cpu_s = parse_runtime(n2_log)
        n_rows.append(
            {
                "sensitivity": "segmentation_number",
                "parameter_value": 2.0,
                "case_dir": str(N2_REFERENCE.relative_to(ROOT)),
                "pt_total_s": total_s,
                "pt_cpu_s": cpu_s,
                "pt_total_h": total_s / 3600.0,
            }
        )
        n_rows = sorted(n_rows, key=lambda row: float(row["parameter_value"]))

    plotted = rdt_np1e7 + np_rows + n_rows
    all_rows = plotted + rdt_np1e5
    return plotted, all_rows


def format_np(value: float, _pos: int) -> str:
    if value >= 1e7:
        return f"{value / 1e7:g}$\\times10^7$"
    if value >= 1e6:
        return f"{value / 1e6:g}$\\times10^6$"
    return f"{value / 1e5:g}$\\times10^5$"


def label_np(value: float) -> str:
    if value >= 1e7:
        return f"{value / 1e7:g}$\\times10^7$"
    if value >= 1e6:
        return f"{value / 1e6:g}$\\times10^6$"
    return f"{value / 1e5:g}$\\times10^5$"


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    plotted, all_rows = collect_rows()

    csv_path = OUT / "manuscript3_pt_runtime_sensitivity.csv"
    with csv_path.open("w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=[
                "sensitivity",
                "parameter_value",
                "pt_total_s",
                "pt_cpu_s",
                "pt_total_h",
                "case_dir",
            ],
        )
        writer.writeheader()
        writer.writerows(all_rows)

    by_sensitivity: dict[str, list[dict[str, object]]] = {}
    for row in plotted:
        by_sensitivity.setdefault(str(row["sensitivity"]), []).append(row)

    plt.rcParams.update(
        {
            "font.family": "serif",
            "font.size": 12,
            "axes.labelsize": 13,
            "axes.titlesize": 15,
            "xtick.labelsize": 10,
            "ytick.labelsize": 11,
            "legend.fontsize": 10,
        }
    )

    fig, axes = plt.subplots(1, 3, figsize=(13.2, 3.55), constrained_layout=True)

    specs = [
        ("rdt_np1e7_n2", axes[0], "Geometry update interval $t_{geo}$", "Geometry update interval (s)"),
        ("particle_number", axes[1], "Particle number $N_p$", "Particle number"),
        ("segmentation_number", axes[2], "Segmentation number $n$", "Segmentation number"),
    ]
    for sensitivity, ax, title, xlabel in specs:
        rows = by_sensitivity[sensitivity]
        values = [float(row["parameter_value"]) for row in rows]
        x = list(range(len(rows)))
        y = [float(row["pt_total_s"]) for row in rows]
        ax.plot(x, y, marker="o", lw=2.0, color="#2f6f9f")
        ax.set_xlabel(xlabel)
        ax.set_ylabel("Runtime (s)")
        ax.set_title(title, pad=10)
        ax.xaxis.set_label_coords(0.5, -0.19)
        ax.set_yticks([0, 2000, 4000, 6000, 8000, 10000])
        ax.set_ylim(0, 11000)
        ax.grid(True, alpha=0.25, lw=0.8)
        if sensitivity == "rdt_np1e7_n2":
            ax.set_xticks(x, [f"{v:g}" for v in values])
            ax.tick_params(axis="x", rotation=30)
        elif sensitivity == "particle_number":
            ax.set_xticks(x, [label_np(v) for v in values])
            ax.tick_params(axis="x", rotation=18)
        else:
            ax.set_xticks(x, [f"{int(v)}" for v in values])
        ax.set_xlim(-0.25, len(rows) - 0.75)

    png_path = OUT / "manuscript3_pt_runtime_sensitivity.png"
    pdf_path = OUT / "manuscript3_pt_runtime_sensitivity.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    print(f"Wrote {png_path}")
    print(f"Wrote {pdf_path}")
    print(f"Wrote {csv_path}")


if __name__ == "__main__":
    main()
