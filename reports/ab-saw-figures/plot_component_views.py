"""ERATO資料5・6頁に対応する最大連結成分の実空間図と分子グラフを作る。"""

import argparse
import csv
from dataclasses import dataclass
import itertools
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from matplotlib.collections import LineCollection
from mpl_toolkits.mplot3d.art3d import Line3DCollection

from plot_erato_trace import load_structure, save
from plot_report_figures import plt, setup_font


HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
COLORS = {"A": "#28628e", "B": "#b34d57"}


@dataclass
class Snapshot:
    members: dict
    links: list
    metadata: dict

    @property
    def edges(self):
        """分子グラフでは、同じ分子対の複数の結合を1辺にまとめる。"""
        return sorted({tuple(sorted(edge)) for edge, _ in self.links})


def generate_snapshot(binary, config, case, work):
    """指定seedで試料を再生成し、最大成分の軌跡・成立結合と実測値を取得する。"""
    size, ratio, arm = config["L"], config["target_r"], config["arm_length"]
    phi, seed = case["target_phi"], int(case["seed"])
    sites = 1 + 4 * arm
    cfg = work / "network.cfg"
    cfg.write_text(f"dim=3\nL={size}\nseed={seed}\ntarget_phi={phi}\n"
                   f"arm_length={arm}\na_probability={ratio}\n", encoding="ascii")
    trajectories = work / "trajectories.csv"
    bonds = work / "bonds.csv"
    network = work / "network.csv"
    placement = work / "placement.csv"
    attempts = max(10000, 100 * int(phi * size**3 / sites))

    with trajectories.open("wb") as stream:
        result = subprocess.run(
            [str(binary), str(cfg), os.devnull, str(bonds), os.devnull, os.devnull,
             str(network), str(placement), str(attempts)],
            stdout=stream, stderr=subprocess.PIPE, text=True, timeout=180,
        )
    if result.returncode:
        raise ValueError(f"配置・結合に失敗しました (seed={seed}): {result.stderr.strip()}")

    members, links, total = load_structure(trajectories, bonds)
    with network.open(newline="", encoding="ascii") as stream:
        summary = next(csv.DictReader(stream))
    with placement.open(newline="", encoding="ascii") as stream:
        placed = next(csv.DictReader(stream))
    if (placed["completed"] != "1" or int(summary["molecules"]) != total
            or int(summary["largest"]) != len(members)):
        raise ValueError(f"生成と最大成分の集計が一致しません (seed={seed})")

    metadata = dict(L=size, target_r=ratio, actual_r=int(placed["type_A"]) / total,
                    target_phi=phi, actual_phi=float(placed["actual_phi"]), seed=seed,
                    S1_target=case["S1_target"], S1=sites * len(members) / size**3,
                    p=int(summary["bonds"]) / (2 * total), N=total, N1=len(members),
                    largest_bonds=len(links))
    snapshot = Snapshot(members, links, metadata)
    metadata["largest_simple_edges"] = len(snapshot.edges)
    metadata["largest_simple_cycle_rank"] = len(snapshot.edges) - len(members) + 1
    return snapshot


def draw_real_space(ax, snapshot):
    """最大成分を全格子共通のカメラ・縮尺で描く。"""
    size = snapshot.metadata["L"]
    corners = list(itertools.product((-0.5, size - 0.5), repeat=3))
    frame = [(a, b) for a, b in itertools.combinations(corners, 2)
             if sum(x != y for x, y in zip(a, b)) == 1]
    ax.add_collection3d(Line3DCollection(frame, colors="#a6aeb6", linewidths=.6,
                                        linestyles="dashed", alpha=.72))
    for kind, color in COLORS.items():
        arms = [path for _, category, paths in snapshot.members.values()
                if category == kind for path in paths.values()]
        if arms:
            ax.add_collection3d(Line3DCollection(arms, colors=color, linewidths=.65, alpha=.85))
    if snapshot.links:
        ax.add_collection3d(Line3DCollection([segment for _, segment in snapshot.links],
                                            colors="#4d5359", linewidths=.45, alpha=.62))
    ax.set(xlim=(-.5, size - .5), ylim=(-.5, size - .5), zlim=(-.5, size - .5))
    ax.set_box_aspect((1, 1, 1))
    ax.set_proj_type("ortho")
    ax.view_init(elev=22, azim=-56)
    ax.set_axis_off()


def graph_layout(centers, edges):
    """実座標の主軸投影を初期配置に使い、結合のばねと頂点間反発で配置を整える。"""
    count = len(centers)
    if count == 1:
        return np.zeros((1, 2))
    centered = centers - centers.mean(axis=0)
    _, _, axes = np.linalg.svd(centered, full_matrices=False)
    positions = centered @ axes[:2].T
    positions /= max(np.abs(positions).max(), 1)
    positions += np.random.default_rng(0).normal(0, .015, positions.shape)

    spacing = 1.7 / np.sqrt(count)
    a, b = np.asarray(edges).T
    for step in np.linspace(.12, .003, 85):
        delta = positions[:, None, :] - positions[None, :, :]
        distance_sq = np.maximum(np.sum(delta**2, axis=2), 1e-8)
        repulsion = (delta * (spacing**2 / distance_sq)[..., None]).sum(axis=1)
        edge_delta = positions[a] - positions[b]
        attraction = edge_delta * (np.linalg.norm(edge_delta, axis=1) / spacing)[:, None]
        force = repulsion
        np.add.at(force, a, -attraction)
        np.add.at(force, b, attraction)
        norm = np.maximum(np.linalg.norm(force, axis=1), 1e-8)
        positions += force * (np.minimum(norm, step) / norm)[:, None]
        positions -= positions.mean(axis=0)
    return positions


def draw_graph(ax, snapshot):
    """全頂点・全単純辺を描く。表示座標は格子座標ではない。"""
    ids = sorted(snapshot.members)
    indices = {key: i for i, key in enumerate(ids)}
    edges = [(indices[a], indices[b]) for a, b in snapshot.edges]
    centers = np.array([snapshot.members[key][0] for key in ids], dtype=float)
    positions = graph_layout(centers, edges)
    ax.add_collection(LineCollection([positions[list(edge)] for edge in edges],
                                     colors="#606973", linewidths=.58, alpha=.78))
    ax.scatter(*positions.T, s=9, c=[COLORS[snapshot.members[key][1]] for key in ids],
               linewidths=0, zorder=3)
    ax.autoscale_view()
    ax.margins(.09)
    ax.set_aspect("equal")
    ax.set_axis_off()


def draw_panels(snapshots, targets, plotter, name, title, output):
    fig, axes = plt.subplots(1, len(targets), figsize=(11, 4.2), layout="constrained",
                             subplot_kw={"projection": "3d"} if plotter == draw_real_space else {})
    first = snapshots[targets[0]].metadata
    fig.get_layout_engine().set(h_pad=.105)
    fig.suptitle(f"{title}（L = {first['L']}、A型：青・B型：赤）", fontsize=15)
    for ax, target in zip(axes, targets):
        snapshot = snapshots[target]
        plotter(ax, snapshot)
        meta = snapshot.metadata
        ax.set_title(f"S₁ = {100 * meta['S1']:.2f}%   p = {meta['p']:.3f}\n"
                     f"最大成分 {meta['N1']} 分子", fontsize=10)
    save(fig, output, name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=REPO / "build/demo_network")
    parser.add_argument("--config", type=Path,
                        default=REPO / "configs/experiments/erato-component-views.json")
    parser.add_argument("--output", type=Path, default=HERE / "figures/component_views")
    parser.add_argument("--font")
    args = parser.parse_args()
    try:
        config = json.loads(args.config.read_text(encoding="utf-8"))
        samples = config["samples"]
        targets = [case["S1_target"] for case in samples]
        real_targets = config["real_space_targets"]
        graph_targets = config["graph_targets"]
        if (len(targets) != len(set(targets)) or len(real_targets) != 3 or len(graph_targets) != 3
                or set(real_targets + graph_targets) != set(targets)):
            raise ValueError("各図に3条件、各目標S₁に一意な試料を指定してください")
        with TemporaryDirectory() as temp:
            work = Path(temp)
            snapshots = {case["S1_target"]: generate_snapshot(args.binary.resolve(), config, case, work)
                         for case in samples}
    except (OSError, KeyError, ValueError, StopIteration, subprocess.TimeoutExpired) as exc:
        parser.error(str(exc))

    setup_font(args.font)
    args.output.mkdir(parents=True, exist_ok=True)
    draw_panels(snapshots, real_targets, draw_real_space, "05_largest_component_real_space",
                "最大連結成分の実空間構造", args.output)
    draw_panels(snapshots, graph_targets, draw_graph, "06_largest_component_graph",
                "最大連結成分の分子グラフ", args.output)
    rows = [snapshots[target].metadata for target in sorted(snapshots)]
    with (args.output / "sample_conditions.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Figures: {args.output.resolve()}")


if __name__ == "__main__":
    main()
