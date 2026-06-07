#!/usr/bin/env python3
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np


REPO_ROOT = Path(__file__).resolve().parents[1]
SOURCE = REPO_ROOT / "Input" / "DFN_files" / "song_selected_10cm" / "p12_a2p0" / "p12_a2p0_raw_filemode.txt"
OUT_DIR = REPO_ROOT / "Input" / "DFN_files" / "song_selected_10cm" / "p12_a2p0" / "max_segment_length_sensitivity"
MAX_LENGTHS_MM = [10.0, 5.0, 1.0, 0.5, 0.2, 0.1]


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


def max_length_label(max_length_mm: float) -> str:
    return f"{max_length_mm:g}".replace(".", "p")


def segment_dfn_by_max_length(data: np.ndarray, max_length_m: float) -> tuple[np.ndarray, np.ndarray]:
    pieces: list[list[float]] = []
    split_counts = []
    for x1, y1, x2, y2, aperture in data:
        length = float(np.hypot(x2 - x1, y2 - y1))
        n_split = max(1, int(np.ceil(length / max_length_m)))
        split_counts.append(n_split)
        for i in range(n_split):
            f0 = i / n_split
            f1 = (i + 1) / n_split
            pieces.append(
                [
                    x1 + (x2 - x1) * f0,
                    y1 + (y2 - y1) * f0,
                    x1 + (x2 - x1) * f1,
                    y1 + (y2 - y1) * f1,
                    aperture,
                ]
            )
    return np.array(pieces, dtype=float), np.array(split_counts, dtype=int)


def segment_lengths(data: np.ndarray) -> np.ndarray:
    return np.hypot(data[:, 2] - data[:, 0], data[:, 3] - data[:, 1])


def write_filemode(path: Path, data: np.ndarray) -> None:
    with path.open("w", encoding="ascii") as f:
        f.write("file\n")
        f.write(f"{data.shape[0]}\n")
        for row in data:
            f.write(" ".join(f"{value:.12e}" for value in row) + "\n")


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    original = load_filemode_dfn(SOURCE)
    original_lengths = segment_lengths(original)
    rows = []
    for max_length_mm in MAX_LENGTHS_MM:
        max_length_m = max_length_mm / 1000.0
        segmented, split_counts = segment_dfn_by_max_length(original, max_length_m)
        generated_lengths = segment_lengths(segmented)
        label = max_length_label(max_length_mm)
        out_path = OUT_DIR / f"p12_a2p0_raw_filemode_maxseg_{label}mm.txt"
        write_filemode(out_path, segmented)
        rows.append(
            {
                "max_segment_length_mm": f"{max_length_mm:g}",
                "source_segments": original.shape[0],
                "segmented_segments": segmented.shape[0],
                "source_total_length_m": f"{float(np.sum(original_lengths)):.12e}",
                "segmented_total_length_m": f"{float(np.sum(generated_lengths)):.12e}",
                "max_split_per_source_segment": int(np.max(split_counts)),
                "mean_split_per_source_segment": f"{float(np.mean(split_counts)):.6f}",
                "generated_max_segment_length_mm": f"{float(np.max(generated_lengths) * 1000.0):.12e}",
                "max_abs_aperture_difference_m": f"{float(np.max(np.abs(np.repeat(original[:, 4], split_counts) - segmented[:, 4]))):.12e}",
                "file": str(out_path.relative_to(REPO_ROOT / "Input" / "DFN_files")),
            }
        )
    with (OUT_DIR / "max_segment_length_summary.csv").open("w", newline="", encoding="ascii") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    print(OUT_DIR)


if __name__ == "__main__":
    main()
