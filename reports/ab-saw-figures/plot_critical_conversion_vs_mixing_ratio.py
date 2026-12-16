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


def read_peaks(path, ratio, *, size_filter=None, skip_unbracketed=False):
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
            if (size <= 0 or not 0 < phi <= 1 or not 0 <= p <= 1
                    or not isfinite(s_fin) or s_fin < 0):
                raise ValueError(f"{path}: 不正な値 (L={size}, 目標占有率={phi}, seed={seed})")
            trials = groups[size, phi]
            if seed in trials:
                raise ValueError(f"{path}: 試料が重複 (L={size}, 目標占有率={phi}, seed={seed})")
            trials[seed] = p, s_fin

    if not groups:
        raise ValueError(f"{path}: 試料がありません")

    by_size = defaultdict(list)
    for (size, phi), trials in sorted(groups.items()):
        if len(trials) < 2:
            raise ValueError(f"{path}: 各条件に2試料以上が必要 (L={size}, 目標占有率={phi})")
        by_size[size].append((phi, mean(p for p, _ in trials.values()),
                              mean(s for _, s in trials.values())))

    peaks = {}
    for size, sweep in by_size.items():
        # 走査の端で最大ならピークを挟めていない。最大値が同率のときも確定しない。
        largest = max(s for _, _, s in sweep)
        indices = [i for i, (_, _, s) in enumerate(sweep) if s == largest]
        if len(indices) != 1 or not 0 < indices[0] < len(sweep) - 1:
            message = f"{path}: ピークを一意に挟めていません (r={ratio:g}, L={size})"
            if skip_unbracketed:
                positions = ", ".join(f"{sweep[i][0]:g}" for i in indices)
                print(f"作図から除外: {message}; 最大値の目標占有率={positions}")
                continue
            raise ValueError(message)
        phi, p, _ = sweep[indices[0]]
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


def main():
    """混合比とCSVの組を受け取り、集計と作図を実行する。"""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--paired", nargs=2, action="append", required=True, metavar=("R", "CSV"),
                        help="各CSVの目標混合比とパス。混合比が複数ある場合は繰り返す")
    parser.add_argument("--reference-size", type=int, metavar="L",
                        help="資料に合わせた形式で、指定サイズのみ描く")
    parser.add_argument("--skip-unbracketed", action="store_true",
                        help="走査端や同率最大の条件を表示して作図から除外する")
    parser.add_argument("--font")
    parser.add_argument("--output", type=Path, default=HERE / "figures" / "erato_trace")
    args = parser.parse_args()
    peaks = {}
    try:
        for raw_ratio, name in args.paired:
            ratio = float(raw_ratio)
            if not 0 < ratio < 1 or ratio in peaks:
                raise ValueError("混合比は0と1の間で指定し、同じ混合比を繰り返さないでください")
            # 比較CSVに混合比列がないため、実行設定で確認した値を引数から受け取る。
            peaks[ratio] = read_peaks(Path(name), ratio, size_filter=args.reference_size,
                                     skip_unbracketed=args.skip_unbracketed)
        if not any(peaks.values()):
            raise ValueError("作図できるピークがありません")
    except (OSError, ValueError, KeyError) as exc:
        parser.error(str(exc))
    setup_font(args.font)
    args.output.mkdir(parents=True, exist_ok=True)
    if args.reference_size is None:
        draw(peaks, args.output)
    else:
        draw_reference(peaks, args.output, args.reference_size)
    for ratio, values in sorted(peaks.items()):
        for size, (phi, p) in values.items():
            print(f"r={ratio:g}  L={size}  target_phi_peak={phi:.6f}  p_peak={p:.6f}")
    print(f"Figures: {args.output.resolve()}")


if __name__ == "__main__":
    main()
