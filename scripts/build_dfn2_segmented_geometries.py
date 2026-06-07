#!/usr/bin/env python3
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np


REPO_ROOT = Path(__file__).resolve().parents[1]
SOURCE = REPO_ROOT / "Input" / "DFN_files" / "song_selected_10cm" / "p12_a2p0" / "p12_a2p0_raw_filemode.txt"
OUT_DIR = REPO_ROOT / "Input" / "DFN_files" / "song_selected_10cm" / "p12_a2p0" / "segmentation_sensitivity"
SEGMENTATION_FACTORS = [2, 3, 4, 5, 6, 7, 8, 9]


def load_filemode_dfn(path: Path) -> np.ndarray:
    lines = path.read_text(encoding="ascii").splitlines()
    if len(lines) < 2 or lines[0].strip() != "file":
        raise RuntimeError(f"Unsupported DFN file format: {path}")
    expected = int(lines[1].strip())
    data = np.loadtxt(path, skiprows=2)
    if data.ndim == 1:
        data = data.reshape(1, -1)
    if data.shape[0] != expected:
        raise RuntimeError(f"Header count {expected} does not match {data.shape[0]} rows in {path}")
    if data.shape[1] != 5:
        raise RuntimeError(f"Expected 5 columns in {path}, got {data.shape[1]}")
    return data


def segment_dfn(data: np.ndarray, n: int) -> np.ndarray:
    pieces: list[list[float]] = []
    for x1, y1, x2, y2, aperture in data:
        for i in range(n):
            f0 = i / n
            f1 = (i + 1) / n
            pieces.append(
                [
                    x1 + (x2 - x1) * f0,
                    y1 + (y2 - y1) * f0,
                    x1 + (x2 - x1) * f1,
                    y1 + (y2 - y1) * f1,
                    aperture,
                ]
            )
    return np.array(pieces, dtype=float)


def total_length(data: np.ndarray) -> float:
    return float(np.sum(np.hypot(data[:, 2] - data[:, 0], data[:, 3] - data[:, 1])))


def write_filemode(path: Path, data: np.ndarray) -> None:
    with path.open("w", encoding="ascii") as f:
        f.write("file\n")
        f.write(f"{data.shape[0]}\n")
        for row in data:
            f.write(" ".join(f"{value:.12e}" for value in row) + "\n")


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    original = load_filemode_dfn(SOURCE)
    original_length = total_length(original)
    rows = []
    for n in SEGMENTATION_FACTORS:
        segmented = segment_dfn(original, n)
        out_path = OUT_DIR / f"p12_a2p0_raw_filemode_seg_n{n}.txt"
        write_filemode(out_path, segmented)
        rows.append(
            {
                "segmentation_n": n,
                "source_segments": original.shape[0],
                "segmented_segments": segmented.shape[0],
                "expected_segments": original.shape[0] * n,
                "source_total_length_m": f"{original_length:.12e}",
                "segmented_total_length_m": f"{total_length(segmented):.12e}",
                "max_abs_aperture_difference_m": f"{float(np.max(np.abs(np.repeat(original[:, 4], n) - segmented[:, 4]))):.12e}",
                "file": str(out_path.relative_to(REPO_ROOT / "Input" / "DFN_files")),
            }
        )
    with (OUT_DIR / "segmentation_summary.csv").open("w", newline="", encoding="ascii") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    print(OUT_DIR)


if __name__ == "__main__":
    main()
