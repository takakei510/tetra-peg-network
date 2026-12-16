"""ERATO公開シンポ資料5〜8・10頁に対応する図を出力する。"""

import argparse
import csv
import math
from pathlib import Path
import sys

from plot_report_figures import SIZES, load_trials, plt, setup_font, structural_series
from matplotlib.collections import LineCollection
from mpl_toolkits.mplot3d.art3d import Line3DCollection

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "scripts" / "visualization"))
from plot_molecules import read_bonds, read_molecules

COLORS = ("#216186", "#b04b26", "#25947d")


def critical_conversion(r):
    """4腕AB平均場の形式的な臨界末端結合率を返す。"""
    return (2 / 3) * math.sqrt(r * (1 - r))


def giant_fraction(r, p):
    """AB平均場で、全分子に占める巨大連結成分の割合を求める。"""
    if not 0 < r < 1 or not 0 <= p <= 2 * min(r, 1 - r):
        raise ValueError("p は 0 ≤ p ≤ 2 min(r, 1−r) を満たす必要があります")
    if p <= critical_conversion(r):
        return 0.0
    # 結合1本につきA末端とB末端を同数消費するため r*p_A = (1-r)*p_B = p/2。
    pa, pb = p / (2 * r), p / (2 * (1 - r))

    def reach_factor(probability, q):
        # 残り3腕の少なくとも1本が巨大成分に届く確率を q で割った多項式。
        z = probability * q
        return probability * (3 - z * (3 - z))

    # q_A、q_Bは結合をたどってA、Bに着いた先で巨大成分に届く確率。
    # q_A=0の自明解を除いた二段の式を二分法で解く。
    lo, hi = 0.0, 1.0
    for _ in range(54):
        qa = (lo + hi) / 2
        factor_b = reach_factor(pb, qa)
        qb = qa * factor_b
        if reach_factor(pa, qb) * factor_b > 1:
            lo = qa
        else:
            hi = qa
    qa = (lo + hi) / 2
    qb = qa * reach_factor(pb, qa)
    # 無作為に選んだ分子には4腕あり、A/Bの混合比で平均する。
    return r * (1 - (1 - pa * qb)**4) + (1 - r) * (1 - (1 - pb * qa)**4)


def save(fig, output, name):
    """同じ図をPNGとSVGの両方で保存する。"""
    for suffix in ("png", "svg"):
        fig.savefig(output / f"{name}.{suffix}", dpi=220)
    plt.close(fig)


def draw_mean_field(output):
    """7頁の臨界曲線と、r=0.3・0.5の巨大成分割合を描く。"""
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.2, 4.4), layout="constrained")
    ratios = [i / 1000 for i in range(100, 901)]
    a.plot(ratios, [critical_conversion(r) for r in ratios], color=COLORS[0])
    for r, color in zip((.3, .5), COLORS):
        pc = critical_conversion(r)
        a.scatter(r, pc, color=color, zorder=3)
        last = min(.6, 2 * min(r, 1 - r))
        values = [i * last / 450 for i in range(450)] + [last]
        b.plot(values, [giant_fraction(r, p) for p in values],
               color=color, label=f"r = {r:.1f}（臨界 {pc:.3f}）")
        b.axvline(pc, color=color, alpha=.65, linestyle=":")
    a.set(xlabel="A分子の混合比 r", ylabel="臨界末端結合率", xlim=(0, 1), ylim=(0, .5))
    b.set(xlabel="全末端結合率 p", ylabel="巨大連結成分の分子割合", xlim=(0, .6), ylim=(0, 1))
    b.legend(frameon=False)
    fig.suptitle("AB型4腕モデルの平均場理論", fontsize=17, fontweight="bold")
    save(fig, output, "07_ab_mean_field")


def load_structure(trajectories, bonds):
    """既存の生CSV検証を再利用し、最大成分の分子と成立結合を抽出する。"""
    molecules, _ = read_molecules(trajectories)
    segments = read_bonds(bonds, molecules)
    with bonds.open(encoding="utf-8-sig", newline="") as stream:
        edges = [(int(row["molecule_a"]), int(row["molecule_b"]))
                 for row in csv.DictReader(stream)]
    adjacent = {m: set() for m in molecules}
    for a, b in edges:
        adjacent[a].add(b)
        adjacent[b].add(a)
    seen, largest = set(), []
    # IDが小さい分子から成分を探し、同率最大なら最小分子IDの成分を選ぶ。
    for start in sorted(molecules):
        if start in seen:
            continue
        component = [start]
        seen.add(start)
        for point in component:
            new = adjacent[point] - seen
            seen.update(new)
            component.extend(sorted(new))
        if len(component) > len(largest):
            largest = component
    selected = set(largest)
    kept = [(edge, segment) for edge, segment in zip(edges, segments) if edge[0] in selected]
    return {m: molecules[m] for m in largest}, kept, len(molecules)


def draw_structure(trajectories, bonds, output):
    """5・6頁の実空間と連結構造を、同じ試料の同じ最大成分で表示する。"""
    members, links, total = load_structure(trajectories, bonds)
    fig = plt.figure(figsize=(11.2, 5.4), layout="constrained")
    real = fig.add_subplot(121, projection="3d")
    graph = fig.add_subplot(122)
    points = [point for _, _, arms in members.values()
              for path in arms.values() for point in path]
    bounds = list(zip(*points))
    center = [(min(v) + max(v)) / 2 for v in bounds]
    half = max(max(v) - min(v) for v in bounds) / 2 + 1
    # 実空間は3方向を同じ尺度で表示し、結合は腕と別色にする。
    for axis, c in zip("xyz", center):
        getattr(real, f"set_{axis}lim")(c - half, c + half)
        getattr(real, f"set_{axis}label")(axis)
    real.set_box_aspect((1, 1, 1))
    real.add_collection3d(Line3DCollection([s for _, s in links], colors="0.28", linewidths=.8))
    positions = {}
    for category, x, color in zip(("A", "B"), (0, 1), COLORS):
        ids = sorted(m for m in members if members[m][1] == category)
        if not ids:
            continue
        for i, m in enumerate(ids):
            positions[m] = (x, .5 if len(ids) == 1 else i / (len(ids) - 1))
        arms = [path for m in ids for path in members[m][2].values()]
        real.add_collection3d(Line3DCollection(arms, colors=color, linewidths=1.2))
        graph.scatter(*zip(*(positions[m] for m in ids)), c=color, label=f"{category}型",
                      zorder=3, s=52 if len(members) <= 80 else 14)
    unique = sorted({tuple(sorted(edge)) for edge, _ in links})
    graph.add_collection(LineCollection([(positions[a], positions[b]) for a, b in unique],
                                        colors="0.45", alpha=.55, linewidths=.8))
    graph.set(xlim=(-.24, 1.24), ylim=(-.12, 1.15))
    graph.set_axis_off()
    graph.legend(loc="upper center", frameon=False, ncols=2)
    real.set_title("実空間：分子の腕と末端結合")
    graph.set_title("ネットワーク：同じ分子対を1辺で表示")
    fig.suptitle(f"最大連結成分の可視化（{len(members)} / {total} 分子、{len(links)} 結合）",
                 fontsize=16, fontweight="bold")
    save(fig, output, "05_06_largest_component_views")


def draw_simulation(groups, output):
    """8頁の等混合比較と10頁のスケーリング前の測定量を描く。"""
    fig, ax = plt.subplots(figsize=(8, 5), layout="constrained")
    for size, color in zip(SIZES, COLORS):
        p, fraction, _, se = structural_series(groups, size, "allow", "Pmax", 1, True)
        ax.errorbar([x/100 for x in p], fraction, yerr=se, fmt="o", ms=3,
                    color=color, lw=.7, label=f"AB-SAW L = {size}（r = 0.5）")
    p = [i / 1000 for i in range(601)]
    ax.plot(p, [giant_fraction(.5, x) for x in p], color="0.20", label="平均場 r = 0.5")
    ax.set(xlabel="全末端結合率 p", ylabel="最大成分に入る分子の割合",
           title="AB-SAWモデルと平均場の比較（等混合・多重結合許可）")
    ax.legend(frameon=False)
    save(fig, output, "08_ab_saw_vs_mean_field_r050")

    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.4), layout="constrained")
    for size, color in zip(SIZES, COLORS):
        for ax, field in zip(axes, ("S1", "cluster_weighted_excl_one")):
            p, values, _, se = structural_series(groups, size, "allow", field, 1, True)
            ax.errorbar([x/100 for x in p], values, yerr=se, fmt="o", ms=3,
                        color=color, lw=.7, label=f"L = {size}")
    axes[0].set_ylabel("最大連結成分の格子占有率 S1")
    axes[1].set_ylabel("加重平均クラスターサイズ（分子）")
    for ax in axes:
        ax.set_xlabel("全末端結合率 p")
        ax.legend(frameon=False)
    fig.suptitle("最大成分と加重平均サイズの末端結合率依存性", fontsize=17, fontweight="bold")
    save(fig, output, "10_before_finite_size_scaling")


def draw_scaling(groups, output, pc, beta, gamma, nu, window):
    """確認済みのパラメータを受け取り、資料10頁の変数変換を行う。"""
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.4), layout="constrained")
    definitions = (("S1", beta/nu), ("cluster_weighted_excl_one", -gamma/nu))
    for size, color in zip(SIZES, COLORS):
        for ax, (field, exponent) in zip(axes, definitions):
            p, values, _, se = structural_series(groups, size, "allow", field, 1, True)
            factor = size**exponent
            selected = [(x/100, y, err) for x, y, err in zip(p, values, se)
                        if window[0] <= x/100 <= window[1]]
            if not selected:
                plt.close(fig)
                raise ValueError(f"L={size} には指定した p-window 内の測定点がありません")
            # 横軸は臨界点からの距離、縦軸とSEには測定量ごとの同じべき因子を掛ける。
            ax.errorbar([(x - pc)*size**(1/nu) for x, _, _ in selected],
                        [y*factor for _, y, _ in selected],
                        yerr=[err*factor for _, _, err in selected],
                        fmt="o", ms=3, color=color, lw=.7, label=f"L = {size}")
    axes[0].set_ylabel("S1 L^(β/ν)")
    axes[1].set_ylabel("Sfin L^(−γ/ν)")
    for ax in axes:
        ax.set_xlabel("(p − pc) L^(1/ν)")
        ax.legend(frameon=False)
    fig.suptitle(f"有限サイズスケーリングの比較（指定値：pc={pc:g}、β={beta:g}、γ={gamma:g}、ν={nu:g}）",
                 fontsize=14, fontweight="bold")
    save(fig, output, "10_finite_size_scaling_given_parameters")


def main():
    """資料の式と任意の入力CSVから、選択した範囲の図を生成する。"""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--paired-samples", type=Path, help="等混合条件の paired_samples.csv")
    parser.add_argument("--trajectories", type=Path, help="実試料の分子軌跡CSV")
    parser.add_argument("--bonds", type=Path, help="同じ試料の成立結合CSV")
    parser.add_argument("--demo-structure", action="store_true", help="リポジトリ付属の実行例を描画")
    parser.add_argument("--font", type=Path)
    parser.add_argument("--output", type=Path, default=HERE / "figures" / "erato_trace")
    parser.add_argument("--scaling", type=float, nargs=4, metavar=("PC", "BETA", "GAMMA", "NU"),
                        help="資料を確認して決めた臨界点と指数。指定値で変換し、自動フィットはしない")
    parser.add_argument("--p-window", type=float, nargs=2, metavar=("P_MIN", "P_MAX"),
                        help="スケーリング図に表示する元の末端結合率の範囲")
    args = parser.parse_args()
    if (args.trajectories is None) != (args.bonds is None):
        parser.error("--trajectories と --bonds は同じ試料の2ファイルを指定してください")
    if args.demo_structure and args.trajectories:
        parser.error("--demo-structure と実試料CSVの指定は同時に使えません")
    if args.p_window and not args.scaling:
        parser.error("--p-window には --scaling が必要です")
    if args.scaling:
        pc, beta, gamma, nu = args.scaling
        if not args.paired_samples or not all(math.isfinite(v) for v in args.scaling):
            parser.error("--scaling には有限の値と --paired-samples が必要です")
        if not 0 < pc < 1 or min(beta, gamma, nu) <= 0:
            parser.error("PC は0と1の間、指数は正で指定してください")
        window = args.p_window or (0, 1)
        if not 0 <= window[0] < pc < window[1] <= 1:
            parser.error("P_MIN < PC < P_MAX を満たす0〜1の範囲にしてください")
    args.output.mkdir(parents=True, exist_ok=True)
    setup_font(args.font)
    draw_mean_field(args.output)
    if args.demo_structure:
        fixture = REPO / "web" / "viewer" / "sample"
        draw_structure(fixture / "trajectories.csv", fixture / "bonds.csv", args.output)
    elif args.trajectories:
        draw_structure(args.trajectories, args.bonds, args.output)
    if args.paired_samples:
        with args.paired_samples.open(encoding="utf-8-sig", newline="") as stream:
            groups = load_trials(stream, args.paired_samples.name)
        draw_simulation(groups, args.output)
        if args.scaling:
            draw_scaling(groups, args.output, *args.scaling, window)


if __name__ == "__main__":
    main()
