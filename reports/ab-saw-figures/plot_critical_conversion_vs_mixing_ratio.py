"""ERATO資料8頁に対応する混合比と臨界結合率の比較図を作る。"""

import argparse
import csv
from collections import defaultdict
from math import isfinite
from pathlib import Path
from statistics import mean

from plot_erato_trace import COLORS, critical_conversion, save
from plot_report_figures import plt, setup_font

HERE = Path(__file__).resolve().parent


def read_peaks(path, ratio, *, size_filter=None, skip_unbracketed=False, use_actual_phi=False):
    """サイズごとに、平均S_finが最大の目標占有率とその点の平均pを返す。"""
    groups = defaultdict(dict)
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            if "target_r" in row and float(row["target_r"]) != ratio:
                raise ValueError(f"{path}: CSVの目標混合比と --paired の指定が不一致")
            size = int(row["L"])
            if size_filter is not None and size != size_filter:
                continue
            phi = float(row["target_phi"])
            seed = int(row["seed"])
            p = float(row["p_allow"])
            s_fin = float(row["cluster_weighted_excl_one_allow"])
            # ピークの探索は目標占有率ごとに行い、横軸が占有率の図では同じ条件の実値を使う。
            plotted_phi = float(row["actual_phi_allow"]) if use_actual_phi else phi
            if (size <= 0 or not 0 < phi <= 1 or not 0 <= p <= 1
                    or not 0 < plotted_phi <= 1
                    or not isfinite(s_fin) or s_fin < 0):
                raise ValueError(f"{path}: 不正な値 (L={size}, 目標占有率={phi}, seed={seed})")
            trials = groups[size, phi]
            if seed in trials:
                raise ValueError(f"{path}: 試料が重複 (L={size}, 目標占有率={phi}, seed={seed})")
            trials[seed] = p, s_fin, plotted_phi

    if not groups:
        raise ValueError(f"{path}: 試料がありません")

    by_size = defaultdict(list)
    for (size, phi), trials in sorted(groups.items()):
        if len(trials) < 2:
            raise ValueError(f"{path}: 各条件に2試料以上が必要 (L={size}, 目標占有率={phi})")
        values = trials.values()
        by_size[size].append((phi, mean(p for p, _, _ in values),
                              mean(s for _, s, _ in values),
                              mean(actual for _, _, actual in values)))

    peaks = {}
    for size, sweep in by_size.items():
        # 走査の端で最大ならピークを挟めていない。最大値が同率のときも確定しない。
        largest = max(s for _, _, s, _ in sweep)
        indices = [i for i, (_, _, s, _) in enumerate(sweep) if s == largest]
        if len(indices) != 1 or not 0 < indices[0] < len(sweep) - 1:
            message = f"{path}: ピークを一意に挟めていません (r={ratio:g}, L={size})"
            if skip_unbracketed:
                positions = ", ".join(f"{sweep[i][0]:g}" for i in indices)
                print(f"作図から除外: {message}; 最大値の目標占有率={positions}")
                continue
            raise ValueError(message)
        _, p, _, phi = sweep[indices[0]]
        peaks[size] = phi, p
    return peaks


def draw(peaks, output):
    """平均場の理論曲線に、AB-SAWの有限サイズのピーク点を重ねる。"""
    fig, ax = plt.subplots(figsize=(6.7, 4.9), layout="constrained")
    lo = min([.2, *peaks])
    hi = max([.8, *peaks])
    ratios = [lo + (hi - lo) * i / 600 for i in range(601)]
    # AB結合の上限を超える形式解は描かない。
    theory = [(r, critical_conversion(r)) for r in ratios if .1 <= r <= .9]
    ax.plot(*zip(*theory), "--", color="#424242", label="平均場の理論")
    sizes = sorted({size for values in peaks.values() for size in values})
    markers = ("o", "s", "D", "^")
    for i, size in enumerate(sizes):
        points = [(r, values[size][1]) for r, values in sorted(peaks.items()) if size in values]
        ax.scatter(*zip(*points), color=COLORS[i % len(COLORS)], marker=markers[i % len(markers)],
                   s=48, zorder=3, label=f"AB-SAW L = {size}（ピーク）")
    ax.set(title="混合比と末端結合率の転移指標", xlabel="A分子の混合比 r",
           ylabel="理論臨界・ピーク位置の末端結合率", xlim=(lo - .02, hi + .02))
    ax.legend(frameon=False)
    save(fig, output, "08_critical_conversion_vs_mixing_ratio")


def draw_reference(peaks, output, size):
    """資料に合わせて、単一サイズの測定点と平均場の破線を描く。"""
    from matplotlib.ticker import MultipleLocator

    fig, ax = plt.subplots(figsize=(5.6, 4.9), layout="constrained")
    points = [(r, values[size][1]) for r, values in sorted(peaks.items()) if size in values]
    lo = min(.2, points[0][0])
    hi = max(.8, points[-1][0])
    ratios = [lo + (hi - lo) * i / 600 for i in range(601)]
    theory = [(r, critical_conversion(r)) for r in ratios if .1 <= r <= .9]
    # 補間や左右反転によるデータの追加は行わず、測定点間だけを直線で結ぶ。
    ax.plot(*zip(*points), "o-", color="#ad4257", linewidth=1.25, markersize=4.4,
            zorder=3, label=f"AB-SAW L = {size}（ピーク）")
    ax.plot(*zip(*theory), "--", color="#454545", linewidth=1.2,
            dashes=(4, 4), label="平均場の理論")
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color("#666666")
    ax.tick_params(top=True, right=True, direction="in")
    ax.xaxis.set_major_locator(MultipleLocator(.1))
    ax.yaxis.set_major_locator(MultipleLocator(.05))
    ax.set(xlabel=r"混合比率 $r$", ylabel="末端結合率",
           xlim=(lo - .02, hi + .02),
           ylim=(min(.24, min(p for _, p in points) - .01),
                 max(.44, max(p for _, p in points) + .02)))
    ax.grid(alpha=.16, linewidth=.55)
    ax.legend(frameon=False, loc="lower center", fontsize=9)
    save(fig, output, "08_critical_conversion_vs_mixing_ratio_reference")


def draw_occupancy_panels(peaks, output, size):
    """資料9頁の2図を、有限サイズのピーク位置から作図する。"""
    points = [(r, *values[size]) for r, values in sorted(peaks.items()) if size in values]
    ratios, phis, _ = zip(*points)
    # 資料の右図に合わせ、A分子が少数派または等混合の側を混合比順に結ぶ。
    branch = [(phi, p) for r, phi, p in points if r <= .5]
    fig, (left, right) = plt.subplots(1, 2, figsize=(9, 4.5), sharex=True,
                                     layout="constrained")
    style = dict(color="#ad4257", linewidth=1.25, markersize=4.4, marker="o")
    left.plot(phis, ratios, **style)
    right.plot(*zip(*branch), **style)
    endpoint_labels = {0.50: (28, 2), 0.20: (-28, 17)}
    for r, phi, p in points:
        if r in endpoint_labels:
            dx, dy = endpoint_labels[r]
            right.annotate(f"$r = {r:.2f}$", xy=(phi, p), xytext=(dx, dy),
                           textcoords="offset points", ha="left" if dx > 0 else "right",
                           va="center", fontsize=9, color="#293d4b",
                           arrowprops={"arrowstyle": "->", "color": "#52646e", "lw": .85})
    for ax in (left, right):
        ax.set_xlabel(r"ピーク位置の占有率 $\phi_{\mathrm{peak}}$")
        ax.grid(alpha=.16, linewidth=.55)
        for spine in ax.spines.values():
            spine.set_visible(True)
            spine.set_color("#666666")
    left.set(title="占有率と混合比", ylabel=r"混合比率 $r$")
    right.set(title=r"占有率と末端結合率（$r\leq0.5$）",
              ylabel=r"ピーク位置の末端結合率 $p_{\mathrm{peak}}$")
    fig.suptitle(f"AB-SAW  L = {size}")
    save(fig, output, "09_peak_occupancy_mixing_ratio_and_conversion")


def directory_pairs(directory):
    """走査の出力フォルダ直下から、混合比とCSVの組を取り出す。"""
    if not directory.is_dir():
        raise ValueError(f"CSVフォルダがありません: {directory}")
    paths = sorted(path for path in directory.glob("samples_r*.csv") if path.is_file())
    if not paths:
        raise ValueError(f"samples_r*.csv がありません: {directory}")
    return [(path.stem[len("samples_r"):], path) for path in paths]


def main():
    """混合比とCSVの組を受け取り、集計と作図を実行する。"""
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--paired", nargs=2, action="append", metavar=("R", "CSV"),
                        help="各CSVの目標混合比とパス。混合比が複数ある場合は繰り返す")
    source.add_argument("--samples-dir", type=Path,
                        help="samples_r*.csv が入っている走査の出力フォルダ")
    parser.add_argument("--reference-size", type=int, metavar="L",
                        help="資料に合わせた形式で、指定サイズのみ描く")
    figures = parser.add_mutually_exclusive_group()
    figures.add_argument("--occupancy-panels", action="store_true",
                         help="資料9頁に対応する占有率の2図を出力する")
    figures.add_argument("--both", action="store_true",
                         help="資料8頁・9頁に対応する図をまとめて出力する")
    parser.add_argument("--skip-unbracketed", action="store_true",
                        help="走査端や同率最大の条件を表示して作図から除外する")
    parser.add_argument("--font")
    parser.add_argument("--output", type=Path, default=HERE / "figures" / "erato_trace")
    args = parser.parse_args()
    include_occupancy = args.occupancy_panels or args.both
    if include_occupancy and args.reference_size is None:
        parser.error("--occupancy-panels と --both には --reference-size が必要です")

    peaks = {}
    try:
        pairs = directory_pairs(args.samples_dir) if args.samples_dir is not None else args.paired
        for raw_ratio, name in pairs:
            ratio = float(raw_ratio)
            if not 0 < ratio < 1 or ratio in peaks:
                raise ValueError("混合比は0と1の間で指定し、同じ混合比を繰り返さないでください")
            peaks[ratio] = read_peaks(Path(name), ratio, size_filter=args.reference_size,
                                     skip_unbracketed=args.skip_unbracketed,
                                     use_actual_phi=include_occupancy)
        if not any(peaks.values()):
            raise ValueError("作図できるピークがありません")
        if include_occupancy and not any(r <= .5 and values for r, values in peaks.items()):
            raise ValueError("右図の作図には r <= 0.5 のピークが必要です")
    except (OSError, ValueError, KeyError) as exc:
        parser.error(str(exc))

    setup_font(args.font)
    args.output.mkdir(parents=True, exist_ok=True)
    if not args.occupancy_panels:
        if args.reference_size is None:
            draw(peaks, args.output)
        else:
            draw_reference(peaks, args.output, args.reference_size)
    if include_occupancy:
        draw_occupancy_panels(peaks, args.output, args.reference_size)

    phi_name = "actual_phi_peak" if include_occupancy else "target_phi_peak"
    for ratio, values in sorted(peaks.items()):
        for size, (phi, p) in values.items():
            print(f"r={ratio:g}  L={size}  {phi_name}={phi:.6f}  p_peak={p:.6f}")
    if args.samples_dir is not None:
        print(f"混合比: {sum(bool(values) for values in peaks.values())} / {len(peaks)} 点を作図")
    print(f"Figures: {args.output.resolve()}")


if __name__ == "__main__":
    main()
