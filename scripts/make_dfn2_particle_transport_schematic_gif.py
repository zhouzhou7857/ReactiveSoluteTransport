#!/usr/bin/env python3
from __future__ import annotations

import heapq
import subprocess
from dataclasses import dataclass
from io import BytesIO
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection
from PIL import Image


REPO_ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = (
    REPO_ROOT
    / "Output"
    / "song_selected_10cm_total_injection_reference_volume_precipitation_dp100Pa_tinj1e07_ca150mmol_s6150mmol_np1e06_sensitivity_dfn2_dp100Pa_rdt1e03_rdt1e03"
    / "pt_cases"
    / "p12_a2p0"
    / "raw_output"
)
OUT_DIR = REPO_ROOT / "Output" / "dfn2_particle_transport_schematic_gif_activity_2e5_500frames"
GIF_PATH = OUT_DIR / "dfn2_particle_pulse_activity_2e5_500frames.gif"
PREVIEW_PATH = OUT_DIR / "dfn2_particle_pulse_activity_2e5_preview.png"
LOW_RES_GIF_PATH = OUT_DIR / "dfn2_particle_pulse_activity_2e5_500frames_lowres.gif"
LOW_RES_PREVIEW_PATH = OUT_DIR / "dfn2_particle_pulse_activity_2e5_preview_lowres.png"
LOW_RES_SCALE = 0.4

N_FRAMES = 500
T_END = 2.0e5
N_PARTICLES = 520
INJECTION_FRAMES = 75
TRAIL_FRAMES = 0
RNG_SEED = 8
ACTIVE_COLOR = np.array([0.88, 0.08, 0.08])
INACTIVE_COLOR = np.array([0.10, 0.34, 0.86])
CONCENTRATION_CMAP = plt.get_cmap("bwr")
CONCENTRATION_DEPLETION_TIME_S = 3.0e4
COLOR_DESATURATION = 0.48


@dataclass(frozen=True)
class Particle:
    path_id: int
    start_time_s: float
    size: float


@dataclass(frozen=True)
class FlowPath:
    points_cm: np.ndarray
    segment_times_s: np.ndarray

    @property
    def total_time_s(self) -> float:
        return float(np.sum(self.segment_times_s))

    @property
    def total_length_cm(self) -> float:
        return float(np.sum(np.hypot(np.diff(self.points_cm[:, 0]), np.diff(self.points_cm[:, 1]))))


def load_dfn(path: Path) -> np.ndarray:
    data = np.loadtxt(path, comments="#")
    if data.ndim == 1:
        data = data.reshape(1, -1)
    return data


def node_key(x: float, y: float) -> tuple[float, float]:
    return (round(float(x), 10), round(float(y), 10))


def build_graph(
    dfn: np.ndarray,
) -> tuple[
    dict[tuple[float, float], list[tuple[tuple[float, float], float]]],
    dict[tuple[tuple[float, float], tuple[float, float]], float],
    list[tuple[float, float]],
    list[tuple[float, float]],
]:
    graph: dict[tuple[float, float], list[tuple[tuple[float, float], float]]] = {}
    edge_times: dict[tuple[tuple[float, float], tuple[float, float]], float] = {}
    for row in dfn:
        a = node_key(row[0], row[1])
        b = node_key(row[2], row[3])
        length = float(np.hypot(row[2] - row[0], row[3] - row[1]))
        signed_velocity = float(row[5]) if row.shape[0] > 5 and np.isfinite(row[5]) else 0.0
        velocity = abs(signed_velocity)
        aperture = max(float(row[4]), 1.0e-12)
        score = length / max(velocity, 1.0e-10) / (aperture / 1.0e-5)
        if signed_velocity >= 0.0:
            start, end = a, b
        else:
            start, end = b, a
        graph.setdefault(start, []).append((end, score))
        graph.setdefault(end, [])
        edge_times[(start, end)] = length / max(velocity, 1.0e-10)
    nodes = list(graph)
    left = [node for node in nodes if abs(node[0] + 0.05) < 1.0e-9]
    right = [node for node in nodes if abs(node[0] - 0.05) < 1.0e-9]
    return graph, edge_times, left, right


def shortest_path(
    graph: dict[tuple[float, float], list[tuple[tuple[float, float], float]]],
    source: tuple[float, float],
    targets: set[tuple[float, float]],
    jitter: float,
    rng: np.random.Generator,
) -> list[tuple[float, float]]:
    queue = [(0.0, source)]
    prev: dict[tuple[float, float], tuple[float, float] | None] = {source: None}
    dist = {source: 0.0}
    target: tuple[float, float] | None = None
    while queue:
        cost, node = heapq.heappop(queue)
        if cost != dist[node]:
            continue
        if node in targets:
            target = node
            break
        for neighbor, weight in graph.get(node, []):
            noisy_weight = weight * (1.0 + jitter * rng.random())
            new_cost = cost + noisy_weight
            if new_cost < dist.get(neighbor, float("inf")):
                dist[neighbor] = new_cost
                prev[neighbor] = node
                heapq.heappush(queue, (new_cost, neighbor))
    if target is None:
        return []
    path = [target]
    while prev[path[-1]] is not None:
        path.append(prev[path[-1]])  # type: ignore[arg-type]
    path.reverse()
    return path


def path_to_polyline(path: list[tuple[float, float]]) -> np.ndarray:
    points = np.array(path, dtype=float)
    points[:, 0] = (points[:, 0] + 0.05) * 100.0
    points[:, 1] = (points[:, 1] + 0.05) * 100.0
    return points


def point_on_polyline(points: np.ndarray, fraction: float) -> np.ndarray | None:
    if points.shape[0] < 2 or fraction < 0.0 or fraction > 1.0:
        return None
    seg = points[1:] - points[:-1]
    lengths = np.hypot(seg[:, 0], seg[:, 1])
    total = float(np.sum(lengths))
    if total <= 0.0:
        return None
    target = fraction * total
    cumulative = 0.0
    for i, length in enumerate(lengths):
        if cumulative + length >= target:
            local = (target - cumulative) / max(length, 1.0e-12)
            return points[i] + local * seg[i]
        cumulative += length
    return points[-1]


def path_to_flow_path(
    path: list[tuple[float, float]],
    edge_times: dict[tuple[tuple[float, float], tuple[float, float]], float],
) -> FlowPath:
    points_cm = path_to_polyline(path)
    times = []
    for start, end in zip(path[:-1], path[1:]):
        times.append(edge_times.get((start, end), 1.0e4))
    return FlowPath(points_cm=points_cm, segment_times_s=np.array(times, dtype=float))


def point_on_flow_path(path: FlowPath, elapsed_s: float) -> np.ndarray | None:
    if path.points_cm.shape[0] < 2 or elapsed_s < 0.0 or elapsed_s > path.total_time_s:
        return None
    cumulative = 0.0
    for i, segment_time in enumerate(path.segment_times_s):
        if cumulative + segment_time >= elapsed_s:
            local = (elapsed_s - cumulative) / max(segment_time, 1.0e-12)
            return path.points_cm[i] + local * (path.points_cm[i + 1] - path.points_cm[i])
        cumulative += segment_time
    return path.points_cm[-1]


def to_segments_cm(dfn: np.ndarray) -> np.ndarray:
    xy = dfn[:, :4].copy()
    xy[:, [0, 2]] += 0.05
    xy[:, [1, 3]] += 0.05
    xy *= 100.0
    return xy.reshape(-1, 2, 2)


def aperture_linewidths(dfn: np.ndarray) -> np.ndarray:
    apertures = dfn[:, 4]
    lo, hi = np.percentile(apertures, [2.0, 98.0])
    scaled = np.clip((apertures - lo) / max(hi - lo, 1.0e-12), 0.0, 1.0)
    return 0.35 + 2.25 * scaled


def random_walk_path(
    graph: dict[tuple[float, float], list[tuple[tuple[float, float], float]]],
    source: tuple[float, float],
    targets: set[tuple[float, float]],
    rng: np.random.Generator,
    max_steps: int = 70,
) -> list[tuple[float, float]]:
    path = [source]
    visited = {source}
    previous: tuple[float, float] | None = None
    node = source
    max_x_seen = source[0]
    for _ in range(max_steps):
        neighbors = graph.get(node, [])
        if not neighbors:
            break
        candidates = []
        weights = []
        for neighbor, cost in neighbors:
            if previous is not None and neighbor == previous and len(neighbors) > 1:
                continue
            if neighbor[0] < max_x_seen - 2.5e-4:
                continue
            dx = neighbor[0] - node[0]
            right_bias = np.exp(30.0 * max(dx, 0.0))
            explore_bias = 2.8 if neighbor not in visited else 0.45
            cost_bias = 1.0 / max(cost, 1.0e-9)
            candidates.append(neighbor)
            weights.append(max(right_bias * explore_bias * np.sqrt(cost_bias), 1.0e-12))
        if not candidates:
            break
        weights_arr = np.array(weights, dtype=float)
        weights_arr /= np.sum(weights_arr)
        next_node = candidates[int(rng.choice(len(candidates), p=weights_arr))]
        previous = node
        node = next_node
        path.append(node)
        visited.add(node)
        max_x_seen = max(max_x_seen, node[0])
        if node in targets and len(path) >= 5:
            break
    return path


def path_signature(path: FlowPath) -> tuple[tuple[float, float], ...]:
    return tuple((round(float(x), 3), round(float(y), 3)) for x, y in path.points_cm)


def is_forward_path(path: FlowPath) -> bool:
    dx = np.diff(path.points_cm[:, 0])
    x_span = float(np.max(path.points_cm[:, 0]) - np.min(path.points_cm[:, 0]))
    if x_span < 5.0:
        return False
    if np.any(dx < -0.025):
        return False
    if path.total_time_s > T_END * 0.95:
        return False
    return True


def make_paths(dfn: np.ndarray, rng: np.random.Generator) -> list[FlowPath]:
    graph, edge_times, left, right = build_graph(dfn)
    targets = set(right)
    paths: list[FlowPath] = []
    signatures: set[tuple[tuple[float, float], ...]] = set()
    for source in sorted(left, key=lambda p: p[1]):
        for jitter in [0.0, 0.18, 0.45, 0.9, 1.5]:
            path = shortest_path(graph, source, targets, jitter, rng)
            if len(path) >= 4:
                flow_path = path_to_flow_path(path, edge_times)
                if not is_forward_path(flow_path):
                    continue
                signature = path_signature(flow_path)
                if signature not in signatures:
                    signatures.add(signature)
                    paths.append(flow_path)
        for _ in range(80):
            path = random_walk_path(graph, source, targets, rng)
            if len(path) < 4:
                continue
            flow_path = path_to_flow_path(path, edge_times)
            x_span = float(np.max(flow_path.points_cm[:, 0]) - np.min(flow_path.points_cm[:, 0]))
            total_len = flow_path.total_length_cm
            if x_span < 2.0 or total_len < 4.0:
                continue
            if not is_forward_path(flow_path):
                continue
            signature = path_signature(flow_path)
            if signature not in signatures:
                signatures.add(signature)
                paths.append(flow_path)
    if not paths:
        raise RuntimeError("No left-to-right paths found in DFN 2")
    return paths


def make_particles(paths: list[FlowPath], rng: np.random.Generator) -> list[Particle]:
    lengths = np.array([path.total_length_cm for path in paths])
    weights = np.ones_like(lengths) / len(lengths)
    particles: list[Particle] = []
    for _ in range(N_PARTICLES):
        path_id = int(rng.choice(len(paths), p=weights))
        start_time_s = float(rng.uniform(0.0, INJECTION_FRAMES / (N_FRAMES - 1) * T_END))
        particles.append(
            Particle(
                path_id=path_id,
                start_time_s=start_time_s,
                size=float(rng.uniform(18.0, 30.0)),
            )
        )
    return particles


def activity_color(activity: np.ndarray) -> np.ndarray:
    colors = CONCENTRATION_CMAP(np.clip(activity, 0.0, 1.0))[:, :3]
    neutral = np.full_like(colors, 0.82)
    return colors * (1.0 - COLOR_DESATURATION) + neutral * COLOR_DESATURATION


def particle_points(paths: list[FlowPath], particles: list[Particle], frame: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    current = []
    sizes = []
    activities = []
    time_s = frame / (N_FRAMES - 1) * T_END
    for particle in particles:
        path = paths[particle.path_id]
        elapsed_s = time_s - particle.start_time_s
        if elapsed_s < 0.0 or elapsed_s > path.total_time_s:
            continue
        point = point_on_flow_path(path, elapsed_s)
        if point is not None:
            current.append(point)
            sizes.append(particle.size)
            concentration = max(0.0, 1.0 - elapsed_s / CONCENTRATION_DEPLETION_TIME_S)
            activities.append(concentration)
    if not current:
        return np.empty((0, 2)), np.empty(0), np.empty(0)
    return np.vstack(current), np.array(sizes), np.array(activities)


def render_frame(dfn: np.ndarray, paths: list[FlowPath], particles: list[Particle], frame: int, history: list[np.ndarray]) -> Image.Image:
    fig, ax = plt.subplots(figsize=(7.2, 7.2), dpi=110)
    fig.patch.set_facecolor("#07111f")
    ax.set_facecolor("#07111f")
    ax.add_collection(
        LineCollection(
            to_segments_cm(dfn),
            colors="#82a3c0",
            linewidths=aperture_linewidths(dfn),
            alpha=0.58,
            capstyle="round",
        )
    )

    points, sizes, activities = particle_points(paths, particles, frame)
    if points.size:
        colors = activity_color(activities)
        ax.scatter(points[:, 0], points[:, 1], s=sizes * 1.9, c=colors, alpha=0.14, edgecolors="none", zorder=3)
        ax.scatter(points[:, 0], points[:, 1], s=sizes, c=colors, alpha=0.96, edgecolors="none", zorder=4)

    time_s = frame / (N_FRAMES - 1) * T_END
    ax.text(0.045, 0.955, f"t = {time_s / 1.0e5:.2f} x 10$^5$ s", transform=ax.transAxes, ha="left", va="top", color="#dfe9f3", fontsize=15, family="serif")
    ax.text(0.045, 0.055, "concentration", transform=ax.transAxes, ha="left", va="bottom", color="#dfe9f3", fontsize=11, family="serif")
    gradient = np.linspace(0.0, 1.0, 256)
    gradient_rgb = activity_color(gradient)
    ax.imshow(
        gradient_rgb.reshape(1, -1, 3),
        extent=(0.045, 0.255, 0.033, 0.047),
        transform=ax.transAxes,
        origin="lower",
        aspect="auto",
        zorder=5,
    )
    ax.set_xlim(0.0, 10.0)
    ax.set_ylim(0.0, 10.0)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)
    fig.subplots_adjust(left=0, right=1, bottom=0, top=1)
    buffer = BytesIO()
    fig.savefig(buffer, format="png", dpi=110, facecolor=fig.get_facecolor())
    plt.close(fig)
    buffer.seek(0)
    history.append(points)
    return Image.open(buffer).convert("P", palette=Image.Palette.ADAPTIVE)


def resize_frames(frames: list[Image.Image], scale: float) -> list[Image.Image]:
    width, height = frames[0].size
    size = (max(1, int(width * scale)), max(1, int(height * scale)))
    return [
        frame.convert("RGB").resize(size, Image.Resampling.LANCZOS).convert("P", palette=Image.Palette.ADAPTIVE)
        for frame in frames
    ]


def save_optimized_low_res_gif() -> None:
    subprocess.run(
        [
            "convert",
            str(GIF_PATH),
            "-resize",
            f"{int(LOW_RES_SCALE * 100)}%",
            "-layers",
            "Optimize",
            str(LOW_RES_GIF_PATH),
        ],
        check=True,
    )


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(RNG_SEED)
    dfn = np.loadtxt(RAW_DIR / "DFN_init.txt", comments="#")
    paths = make_paths(dfn, rng)
    particles = make_particles(paths, rng)
    history: list[np.ndarray] = []
    frames = [render_frame(dfn, paths, particles, frame, history) for frame in range(N_FRAMES)]
    frames[0].save(GIF_PATH, save_all=True, append_images=frames[1:], duration=55, loop=0, optimize=True, disposal=2)
    frames[min(240, len(frames) - 1)].save(PREVIEW_PATH)
    low_res_frames = resize_frames(frames, LOW_RES_SCALE)
    low_res_frames[min(240, len(low_res_frames) - 1)].save(LOW_RES_PREVIEW_PATH)
    save_optimized_low_res_gif()
    print(GIF_PATH)
    print(PREVIEW_PATH)
    print(LOW_RES_GIF_PATH)
    print(LOW_RES_PREVIEW_PATH)


if __name__ == "__main__":
    main()
