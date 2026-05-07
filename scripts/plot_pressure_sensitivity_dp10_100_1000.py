#!/usr/bin/env python3
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


REPO_ROOT = Path(__file__).resolve().parents[1]
OUTPUT_DIR = REPO_ROOT / "Output"
OUT_DIR = OUTPUT_DIR / "pressure_sensitivity_dp10_100_1000Pa_tinj1e07_ca150_np1e06_rdt1e03"

RUNS = {
    10: OUTPUT_DIR
    / "song_selected_10cm_total_injection_reference_volume_precipitation_dp10Pa_tinj1e07_ca150mmol_s6150mmol_np1e06_pressure_sensitivity_dp10Pa_rdt1e03",
    100: OUTPUT_DIR
    / "song_selected_10cm_total_injection_reference_volume_precipitation_dp100Pa_tinj1e07_ca150mmol_s6150mmol_np1e06_20260504_dp100Pa_clean_rdt1e03",
    1000: OUTPUT_DIR
    / "song_selected_10cm_total_injection_reference_volume_precipitation_dp1000Pa_tinj1e07_ca150mmol_s6150mmol_np1e06_pressure_sensitivity_dp1000Pa_rdt1e03",
}

CASE_NAMES = {
    "p9_a1p5": "DFN 1",
    "p12_a2p0": "DFN 2",
    "p16_a2p5": "DFN 3",
}

PRESSURE_COLORS = {
    10: "#4C78A8",
    100: "#59A14F",
    1000: "#E15759",
}

plt.rcParams.update(
    {
        "font.family": "serif",
        "mathtext.fontset": "stix",
        "axes.labelsize": 16,
        "xtick.labelsize": 14,
        "ytick.labelsize": 14,
        "legend.fontsize": 12,
    }
)


def read_summary(run: Path, pressure: int) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    with (run / "summary.csv").open(newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            parsed: dict[str, object] = {"pressure_pa": pressure}
            for key, value in row.items():
                if key == "case" or key.endswith("_dir") or key.endswith("_csv") or key.startswith("phreeqc_"):
                    parsed[key] = value
                else:
                    try:
                        parsed[key] = float(value)
                    except ValueError:
                        parsed[key] = value
            rows.append(parsed)
    return rows


def load_txt(path: Path) -> np.ndarray | None:
    if not path.exists():
        return None
    data = np.loadtxt(path)
    if data.ndim == 1:
        data = data.reshape(1, -1)
    return data


def write_combined_summary(rows: list[dict[str, object]]) -> None:
    keys = [
        "pressure_pa",
        "case",
        "calibrated_mean_velocity_m_per_s",
        "q_in_m3_per_s",
        "vref_m3",
        "precipitated_volume_m3",
        "min_delta_aperture_um",
        "mean_delta_aperture_um",
        "fit_a1_m3",
        "fit_k1_s_inv",
        "fit_a2_m3",
        "fit_k2_s_inv",
        "fit_r2",
        "pt_output_dir",
        "fit_curve_csv",
    ]
    with (OUT_DIR / "pressure_sensitivity_summary.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=keys)
        writer.writeheader()
        for row in rows:
            writer.writerow({key: row.get(key, "") for key in keys})


def plot_q_vref(rows: list[dict[str, object]]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.5), sharex=True)
    for case, name in CASE_NAMES.items():
        case_rows = sorted([row for row in rows if row["case"] == case], key=lambda r: float(r["pressure_pa"]))
        pressures = np.array([float(row["pressure_pa"]) for row in case_rows])
        q_in = np.array([float(row["q_in_m3_per_s"]) for row in case_rows])
        vref = np.array([float(row["vref_m3"]) for row in case_rows])
        axes[0].plot(pressures, q_in, "-o", lw=2.4, ms=6, label=name)
        axes[1].plot(pressures, vref, "-o", lw=2.4, ms=6, label=name)
    axes[0].set_ylabel(r"$Q_{in}$ [m$^3$ s$^{-1}$]")
    axes[1].set_ylabel(r"$V_{ref}$ [m$^3$]")
    for ax in axes:
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("Pressure drop [Pa]")
        ax.grid(True, which="both", alpha=0.25)
        ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig_pressure_qin_vref.png", dpi=260)
    plt.close(fig)


def plot_precip_aperture(rows: list[dict[str, object]]) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.5), sharex=True)
    for case, name in CASE_NAMES.items():
        case_rows = sorted([row for row in rows if row["case"] == case], key=lambda r: float(r["pressure_pa"]))
        pressures = np.array([float(row["pressure_pa"]) for row in case_rows])
        precip = np.array([float(row["precipitated_volume_m3"]) for row in case_rows]) * 1.0e9
        mean_reduction = -np.array([float(row["mean_delta_aperture_um"]) for row in case_rows])
        max_reduction = -np.array([float(row["min_delta_aperture_um"]) for row in case_rows])
        axes[0].plot(pressures, precip, "-o", lw=2.4, ms=6, label=name)
        axes[1].plot(pressures, mean_reduction, "-o", lw=2.4, ms=6, label=name)
        axes[2].plot(pressures, max_reduction, "-o", lw=2.4, ms=6, label=name)
    axes[0].set_ylabel(r"Precipitated volume [mm$^3$]")
    axes[1].set_ylabel(r"Mean aperture reduction [$\mu$m]")
    axes[2].set_ylabel(r"Max aperture reduction [$\mu$m]")
    for ax in axes:
        ax.set_xscale("log")
        ax.set_xlabel("Pressure drop [Pa]")
        ax.grid(True, which="both", alpha=0.25)
        ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig_pressure_precipitation_aperture_metrics.png", dpi=260)
    plt.close(fig)


def plot_phreeqc_curves(rows: list[dict[str, object]]) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.6), sharey=True)
    for ax, (case, name) in zip(axes, CASE_NAMES.items()):
        for pressure in sorted(RUNS):
            row = next(row for row in rows if row["case"] == case and int(row["pressure_pa"]) == pressure)
            curve = np.loadtxt(str(row["fit_curve_csv"]), delimiter=",", skiprows=1)
            if curve.ndim == 1:
                curve = curve.reshape(1, -1)
            ax.plot(
                curve[:, 0],
                -curve[:, 1] * 1.0e9,
                color=PRESSURE_COLORS[pressure],
                lw=2.3,
                label=f"{pressure} Pa",
            )
        ax.set_title(name)
        ax.set_xscale("log")
        ax.set_xlabel("Reaction time [s]")
        ax.grid(True, which="both", alpha=0.25)
        ax.legend(frameon=False)
    axes[0].set_ylabel(r"$-F_{ref}(t)$ [mm$^3$]")
    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig_pressure_phreeqc_reference_curves.png", dpi=260)
    plt.close(fig)


def plot_btc_response() -> None:
    for case, name in CASE_NAMES.items():
        fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.8))
        pdf_max = 0.0
        cdf_curves: list[tuple[int, str, np.ndarray]] = []
        pdf_curves: list[tuple[int, str, np.ndarray]] = []
        for pressure, run in RUNS.items():
            for label, linestyle in [("initial", "--"), ("final", "-")]:
                raw = run / "btc_cases" / case / label / "raw_output"
                cdf = load_txt(raw / "cdf.txt")
                pdf = load_txt(raw / "pdf.txt")
                if cdf is not None:
                    cdf_curves.append((pressure, linestyle, cdf))
                if pdf is not None:
                    pdf_curves.append((pressure, linestyle, pdf))
                    pdf_max = max(pdf_max, float(np.nanmax(pdf[:, 1])))
        for pressure, linestyle, cdf in cdf_curves:
            axes[0].plot(
                cdf[:, 0],
                cdf[:, 1],
                linestyle,
                color=PRESSURE_COLORS[pressure],
                lw=2.2,
                label=f"{pressure} Pa {'initial' if linestyle == '--' else 'final'}",
            )
        for pressure, linestyle, pdf in pdf_curves:
            axes[1].plot(
                pdf[:, 0],
                pdf[:, 1],
                linestyle,
                color=PRESSURE_COLORS[pressure],
                lw=2.2,
                label=f"{pressure} Pa {'initial' if linestyle == '--' else 'final'}",
            )
        axes[0].set_ylabel("CDF")
        axes[1].set_ylabel("PDF")
        for ax in axes:
            ax.set_xscale("log")
            ax.set_xlabel("Arrival time [s]")
            ax.grid(True, which="both", alpha=0.25)
            ax.legend(frameon=False, loc="best", fontsize=9)
        if pdf_max > 0.0:
            axes[1].set_ylim(0.0, pdf_max * 1.08)
        fig.suptitle(name, y=0.99)
        fig.tight_layout()
        fig.savefig(OUT_DIR / f"fig_pressure_btc_response_{case}.png", dpi=260)
        plt.close(fig)


def collect_btc_curves(case: str, kind: str) -> list[tuple[int, str, np.ndarray]]:
    curves: list[tuple[int, str, np.ndarray]] = []
    for pressure, run in RUNS.items():
        for label, linestyle in [("initial", "--"), ("final", "-")]:
            raw = run / "btc_cases" / case / label / "raw_output"
            data = load_txt(raw / f"{kind}.txt")
            if data is not None:
                curves.append((pressure, linestyle, data))
    return curves


def plot_btc_three_dfn_overview() -> None:
    fig, axes = plt.subplots(3, 2, figsize=(12.0, 12.0), sharex="col")
    pdf_max = 0.0
    for case in CASE_NAMES:
        for _, _, pdf in collect_btc_curves(case, "pdf"):
            pdf_max = max(pdf_max, float(np.nanmax(pdf[:, 1])))

    for row, (case, name) in enumerate(CASE_NAMES.items()):
        cdf_ax = axes[row, 0]
        pdf_ax = axes[row, 1]
        for pressure, linestyle, cdf in collect_btc_curves(case, "cdf"):
            cdf_ax.plot(
                cdf[:, 0],
                cdf[:, 1],
                linestyle,
                color=PRESSURE_COLORS[pressure],
                lw=2.2,
                label=f"{pressure} Pa {'initial' if linestyle == '--' else 'final'}",
            )
        for pressure, linestyle, pdf in collect_btc_curves(case, "pdf"):
            pdf_ax.plot(
                pdf[:, 0],
                pdf[:, 1],
                linestyle,
                color=PRESSURE_COLORS[pressure],
                lw=2.2,
                label=f"{pressure} Pa {'initial' if linestyle == '--' else 'final'}",
            )
        cdf_ax.set_title(f"{name} CDF")
        pdf_ax.set_title(f"{name} PDF")
        cdf_ax.set_ylabel("CDF")
        pdf_ax.set_ylabel("PDF")
        if pdf_max > 0.0:
            pdf_ax.set_ylim(0.0, pdf_max * 1.08)
        for ax in [cdf_ax, pdf_ax]:
            ax.set_xscale("log")
            ax.grid(True, which="both", alpha=0.25)
            ax.legend(frameon=False, loc="upper left", fontsize=8)
    axes[-1, 0].set_xlabel("Arrival time [s]")
    axes[-1, 1].set_xlabel("Arrival time [s]")
    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig_pressure_btc_three_dfn_cdf_pdf_overview.png", dpi=260)
    plt.close(fig)


def plot_btc_kind_three_dfn(kind: str) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.8), sharey=(kind == "cdf"))
    y_max = 0.0
    if kind == "pdf":
        for case in CASE_NAMES:
            for _, _, data in collect_btc_curves(case, kind):
                y_max = max(y_max, float(np.nanmax(data[:, 1])))

    for ax, (case, name) in zip(axes, CASE_NAMES.items()):
        for pressure, linestyle, data in collect_btc_curves(case, kind):
            ax.plot(
                data[:, 0],
                data[:, 1],
                linestyle,
                color=PRESSURE_COLORS[pressure],
                lw=2.3,
                label=f"{pressure} Pa {'initial' if linestyle == '--' else 'final'}",
            )
        ax.set_title(name)
        ax.set_xscale("log")
        ax.set_xlabel("Arrival time [s]")
        ax.grid(True, which="both", alpha=0.25)
        ax.legend(frameon=False, loc="upper left", fontsize=8)
        if kind == "pdf" and y_max > 0.0:
            ax.set_ylim(0.0, y_max * 1.08)
    axes[0].set_ylabel(kind.upper())
    fig.tight_layout()
    fig.savefig(OUT_DIR / f"fig_pressure_btc_three_dfn_{kind}_only.png", dpi=260)
    plt.close(fig)


def write_readme() -> None:
    text = """# Pressure sensitivity summary

Compared pressure drops: 10, 100, and 1000 Pa.

All cases use:

- `t_injection = t_total = 1e7 s`
- `Ca = S(6) = 150 mmol/kgw`
- `Np = 1e6`
- `reaction_dt = 1000 s`

The 10 Pa and 1000 Pa cases were newly calculated. The 100 Pa case is the existing clean run:

`song_selected_10cm_total_injection_reference_volume_precipitation_dp100Pa_tinj1e07_ca150mmol_s6150mmol_np1e06_20260504_dp100Pa_clean_rdt1e03`

For every pressure and DFN, `Q_in` was recomputed from the fixed pressure precheck, then `V_ref = Q_in * t_injection` was passed to PHREEQC as the reference water volume. Therefore each pressure has its own PHREEQC reference curve and fitted `F_ref(t)`.
"""
    (OUT_DIR / "README.md").write_text(text, encoding="utf-8")


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    rows: list[dict[str, object]] = []
    for pressure, run in RUNS.items():
        rows.extend(read_summary(run, pressure))
    rows.sort(key=lambda row: (str(row["case"]), float(row["pressure_pa"])))
    write_combined_summary(rows)
    plot_q_vref(rows)
    plot_precip_aperture(rows)
    plot_phreeqc_curves(rows)
    plot_btc_response()
    plot_btc_three_dfn_overview()
    plot_btc_kind_three_dfn("cdf")
    plot_btc_kind_three_dfn("pdf")
    write_readme()
    print(OUT_DIR)


if __name__ == "__main__":
    main()
