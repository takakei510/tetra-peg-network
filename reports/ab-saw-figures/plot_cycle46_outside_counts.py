"""図4補足として最大連結成分外の閉路数と分子数を描く。"""

import argparse
from io import TextIOWrapper
from pathlib import Path
from statistics import mean
from zipfile import BadZipFile, ZipFile

from plot_report_figures import PHIS, load_trials, mean_se, plt, setup_font


HERE = Path(__file__).resolve().parent
CSV_NAME = "cycle46_samples.csv"
SIZE = 128


def load_source(csv_path, archive_path):
    """作図用CSVを単体または既存の再現ZIPから読み込む。"""
    if csv_path is not None:
        with csv_path.open(encoding="utf-8-sig", newline="") as stream:
            return load_trials(stream, csv_path.name)

    entry = f"data/{CSV_NAME}"
    with ZipFile(archive_path) as archive:
        if archive.namelist().count(entry) != 1:
            raise ValueError(f"{archive_path.name} に {entry} が一つ必要です")
        with archive.open(entry) as raw, TextIOWrapper(raw, encoding="utf-8-sig", newline="") as stream:
            return load_trials(stream, entry)


def summarize(groups):
    """各条件の分子数・閉路数と、試料ごとに割った外側密度を集計する。"""
    number_densities = []
    molecules = []
    counts = {4: [], 6: []}
    densities = {4: [], 6: []}
    for phi in PHIS:
        trials = groups[SIZE, phi].values()
        number_densities.append(mean(int(row["N"]) / SIZE**3 for row in trials))
        outside = [int(row["N"]) - int(row["N1"]) for row in trials]
        if any(n < 0 for n in outside):
            raise ValueError(f"最大成分外の分子数が負です: 目標占有率 {phi}")
        molecules.append(mean_se(outside))
        for k in (4, 6):
            loops = [int(row[f"C{k}_outside"]) for row in trials]
            if any(c < 0 or (n == 0 and c != 0) for c, n in zip(loops, outside)):
                raise ValueError(f"外側の閉路数が不正です: 目標占有率 {phi}、C{k}")
            counts[k].append(mean_se(loops))
            densities[k].append(mean_se([100 * c / n for c, n in zip(loops, outside) if n > 0])[0])
    return number_densities, molecules, counts, densities


def draw_series(ax, xs, points, color, marker, peaks, label=None):
    """平均とSEを描き、図4の外側密度がピークの占有率を丸で囲む。"""
    values, errors = zip(*points)
    ax.errorbar(xs, values, yerr=errors, fmt=marker, markersize=3.5, color=color,
                elinewidth=.7, capsize=1.35, label=label)
    ax.scatter([xs[i] for i in peaks], [values[i] for i in peaks],
               s=69, facecolors="none", edgecolors=color, linewidths=1, zorder=4)


def draw(output, xs, molecules, counts, densities):
    """分子数と閉路数を別パネルにして保存する。"""
    peaks = {k: (max(range(len(xs)), key=densities[k].__getitem__),) for k in (4, 6)}
    fig, (left, right) = plt.subplots(1, 2, figsize=(9, 4.1), layout="constrained")
    fig.get_layout_engine().set(h_pad=.105)
    fig.suptitle("最大連結成分外の閉路数と分子数（L = 128、多重結合許可）", fontsize=12)

    draw_series(left, xs, counts[4], "#26647c", "o", peaks[4], "C4")
    draw_series(left, xs, counts[6], "#a04e5e", "^", peaks[6], "C6")
    draw_series(right, xs, molecules, "#375a70", "o", sorted(set(peaks[4] + peaks[6])))
    left.set(title="外側の閉路数", ylabel="平均閉路数（個）", xlabel="平均分子数密度 ρ")
    right.set(title="外側の分子数", ylabel="平均分子数（個）", xlabel="平均分子数密度 ρ")
    for ax in (left, right):
        ax.grid(axis="y", alpha=.15)
        ax.set_ylim(bottom=0)
    right.ticklabel_format(axis="y", style="plain")
    left.legend(frameon=False)

    for suffix in ("png", "svg"):
        path = output / f"ABSAW_figure4_outside_counts.{suffix}"
        fig.savefig(path, dpi=240, facecolor="white")
        print(path.resolve())
    plt.close(fig)
    print(f"外側密度のピーク: C4={xs[peaks[4][0]]:.6f}, C6={xs[peaks[6][0]]:.6f}（分子数密度）")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--csv", type=Path, help=CSV_NAME)
    source.add_argument("--archive", type=Path, help="ABSAW_figures_code.zip")
    parser.add_argument("--font", help="日本語フォントのパス")
    parser.add_argument("--output", type=Path, default=HERE / "figures" / "cycle46_supplement")
    args = parser.parse_args()
    try:
        data = summarize(load_source(args.csv, args.archive))
    except (BadZipFile, KeyError, OSError, ValueError) as exc:
        parser.error(str(exc))
    setup_font(args.font)
    args.output.mkdir(parents=True, exist_ok=True)
    draw(args.output, *data)


if __name__ == "__main__":
    main()
