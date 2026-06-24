#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np


def load_curve(path: Path) -> np.ndarray:
    data = np.loadtxt(path, comments="#")
    if data.ndim == 1:
        data = data.reshape(1, -1)
    return data


def log_grid(t_min: float, t_max: float, n: int) -> np.ndarray:
    if n < 2:
        raise ValueError("target Nt must be at least 2")
    ratio = (t_max / t_min) ** (1.0 / (n - 1))
    return t_min * ratio ** np.arange(n, dtype=float)


def rebin_raw_output(raw_dir: Path, target_nt: int, suffix: str) -> bool:
    cdf_path = raw_dir / "cdf.txt"
    pdf_path = raw_dir / "pdf.txt"
    if not cdf_path.exists() or not pdf_path.exists():
        return False

    cdf = load_curve(cdf_path)
    times = cdf[:, 0]
    values = np.maximum.accumulate(cdf[:, 1])
    target_times = log_grid(float(times[0]), float(times[-1]), target_nt)
    target_cdf = np.interp(target_times, times, values)
    target_cdf = np.maximum.accumulate(target_cdf)
    target_cdf[0] = values[0]
    target_cdf[-1] = values[-1]

    target_pdf = np.zeros_like(target_cdf)
    dt = np.diff(target_times)
    dcdf = np.diff(target_cdf)
    target_pdf[:-1] = np.maximum(dcdf, 0.0) / dt
    target_pdf[-1] = 0.0

    np.savetxt(raw_dir / f"cdf_{suffix}.txt", np.column_stack([target_times, target_cdf]), fmt="%.12e")
    np.savetxt(raw_dir / f"pdf_{suffix}.txt", np.column_stack([target_times, target_pdf]), fmt="%.12e")
    return True


def main() -> None:
    parser = argparse.ArgumentParser(description="Rebin BTC cdf/pdf curves without rerunning transport.")
    parser.add_argument("roots", nargs="+", type=Path, help="Run root folders containing btc_cases/")
    parser.add_argument("--target-nt", type=int, default=250)
    parser.add_argument("--suffix", default="rebin250")
    args = parser.parse_args()

    total = 0
    for root in args.roots:
        btc_root = root / "btc_cases"
        if not btc_root.exists():
            continue
        for raw_dir in sorted(btc_root.glob("*/*/raw_output")):
            if rebin_raw_output(raw_dir, args.target_nt, args.suffix):
                total += 1
                print(f"[rebin] {raw_dir}")
    print(f"[done] wrote {total} rebinned BTC curve pairs with Nt={args.target_nt}")


if __name__ == "__main__":
    main()
