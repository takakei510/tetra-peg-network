"""平均場の理論曲線に、有限サイズの試料を重ねて描く。"""

import argparse
from collections import defaultdict
import csv
import math
from pathlib import Path

from plot_erato_trace import COLORS, critical_conversion, giant_fraction, save
from plot_report_figures import SIZES, load_trials, plt, setup_font, structural_series

HERE = Path(__file__).resolve().parent


def read_summary(paths):
    """条件別CSVをまとめ、実混合比と分子数でグループ化する。"""
    groups = defaultdict(list)
    seen = set()
    for path in paths:
        with path.open(encoding="utf-8-sig", newline="") as f:
            for line, row in enumerate(csv.DictReader(f), 2):
                try:
                    n = int(row["N"])
                    r = float(row["r_actual"])
                    p = float(row["p"])
                    target = (n, float(row["r_target"]), float(row["p_target"]))
                    value, se = float(row["Pmax_mean"]), float(row["Pmax_se"])
                    count = int(row["Pmax_n"])
                    if (row["model"] != "ab_mean_field" or not 0 < r < 1 or n < 2
                            or count != int(row["n_samples"]) or count < 2
                            or not 0 <= p <= 2 * min(r, 1-r) + 1e-12
                            or not 0 < value <= 1 or not math.isfinite(se) or se < 0):
                        raise ValueError("モデル、端点、試料数、または平均値が不正です")
                    if target in seen:
                        raise ValueError(f"条件 {target} が重複しています")
                except (KeyError, ValueError) as exc:
                    raise ValueError(f"{path.name}:{line}: {exc}") from exc
                seen.add(target)
                groups[r, n].append((p, value, se))
    if not groups:
        raise ValueError("平均場試料の集計行がありません")
    return {k: sorted(points) for k, points in sorted(groups.items())}


def theory_series(r, upper, lower=0):
    """少数派の末端数を超えない範囲で理論値を計算する。"""
    end = min(upper, 2 * min(r, 1-r))
    if lower >= end:
        return [], []
    p = [lower + (end-lower)*i/600 for i in range(600)] + [end]
    return p, [giant_fraction(r, x) for x in p]


def draw_mean_field_samples(groups, output):
    """資料7頁の閾値曲線と、理論・有限試料の比較図を並べる。"""
    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 4.8), layout="constrained")
    ratios = [i/1000 for i in range(100, 901)]
    left.plot(ratios, [critical_conversion(r) for r in ratios], color=COLORS[0])
    r_values = sorted({r for r, _ in groups})
    upper = min(1, max(.6, max(points[-1][0] for points in groups.values())))
    for j, r in enumerate(r_values):
        color = COLORS[j % len(COLORS)]
        pc = critical_conversion(r)
        if pc <= 2 * min(r, 1-r):
            left.scatter(r, pc, color=color, zorder=3)
            right.axvline(pc, color=color, linestyle=":", linewidth=.85, alpha=.6)
        x, y = theory_series(r, upper)
        right.plot(x, y, color=color, label=f"理論 r = {r:g}")
        for _, n in (key for key in groups if key[0] == r):
            p, means, se = zip(*groups[r, n])
            # CSVは条件内ですでに集計済みなので、有効試料の平均をそのまま描く。
            right.errorbar(p, means, yerr=se, fmt="o", ms=4, capsize=2, lw=.9,
                           color=color, mfc="white", label=f"試料 r = {r:g}, N = {n:,}")
    left.set(xlabel="A分子の混合比 r", ylabel="臨界末端結合率", xlim=(0, 1), ylim=(0, .5))
    right.set(xlabel="全末端結合率 p", ylabel="最大成分に入る分子の割合",
              xlim=(0, upper + .015), ylim=(0, 1.04))
    right.legend(frameon=False, fontsize=9)
    fig.suptitle("AB平均場の理論と有限サイズ試料", fontsize=17, fontweight="bold")
    save(fig, output, "07_mean_field_theory_and_samples")


def draw_ab_saw_comparison(groups, paired, output):
    """資料8頁と同じ横軸で、手元にある等混合条件の3系列を比較する。"""
    matching = {n: points for (r, n), points in groups.items() if r == .5}
    if not matching:
        raise ValueError("AB-SAWとの比較には r=0.5 の平均場集計CSVが必要です")
    fig, ax = plt.subplots(figsize=(8.8, 5.4), layout="constrained")
    lo, hi = 1.0, 0.0
    for size, color in zip(SIZES, COLORS):
        p, values, _, se = structural_series(paired, size, "allow", "Pmax", 1, True)
        p = [x/100 for x in p]
        lo, hi = min(lo, min(p)), max(hi, max(p))
        ax.errorbar(p, values, yerr=se, color=color, fmt="o", ms=3, lw=.7,
                    label=f"AB-SAW L = {size}")
    x, y = theory_series(.5, hi, lo)
    ax.plot(x, y, color="0.25", lw=1.25, label="平均場の理論")
    # モデル同士を比べる図ではAB-SAW側の測定範囲内にある平均場の点を表示する。
    plotted = False
    for n, points in matching.items():
        common = [row for row in points if lo <= row[0] <= hi]
        if common:
            x, y, se = zip(*common)
            ax.errorbar(x, y, yerr=se, color="0.15", mfc="white", fmt="D",
                        ms=4.5, capsize=2, lw=.9, label=f"平均場試料 N = {n:,}")
            plotted = True
    if not plotted:
        plt.close(fig)
        raise ValueError("AB-SAWの末端結合率範囲内に平均場試料がありません")
    ax.set(xlabel="全末端結合率 p", ylabel="最大成分に入る分子の割合", ylim=(0, 1.04),
           title="AB-SAWと平均場の比較（r = 0.5、多重結合許可）")
    ax.legend(frameon=False)
    save(fig, output, "08_ab_saw_vs_mean_field_with_samples_r050")


def main():
    """複数の完了済み集計CSVから報告図を作る。"""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summary", type=Path, nargs="+", required=True)
    parser.add_argument("--ab-saw-paired", type=Path, help="等混合の paired_samples.csv")
    parser.add_argument("--output", type=Path, default=HERE/"figures"/"erato_trace")
    parser.add_argument("--font", type=Path)
    args = parser.parse_args()
    try:
        groups = read_summary(args.summary)
        paired = None
        if args.ab_saw_paired:
            with args.ab_saw_paired.open(encoding="utf-8-sig", newline="") as f:
                paired = load_trials(f, args.ab_saw_paired.name)
        args.output.mkdir(parents=True, exist_ok=True)
        setup_font(args.font)
        draw_mean_field_samples(groups, args.output)
        if paired is not None:
            draw_ab_saw_comparison(groups, paired, args.output)
    except (ValueError, OSError) as error:
        parser.error(str(error))
    print(f"Figures: {args.output.resolve()}")


if __name__ == "__main__":
    main()
