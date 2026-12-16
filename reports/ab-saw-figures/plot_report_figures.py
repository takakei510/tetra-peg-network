"""Regenerate the report figures from the two trial-level CSV files."""
import argparse
import csv
from io import TextIOWrapper
import math
from collections import defaultdict
from pathlib import Path
from statistics import mean, stdev
from zipfile import BadZipFile, ZipFile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager


SIZES = (32, 64, 128)
PHIS = tuple(i / 100 for i in range(10, 71))
CONDITIONS = (
    ("allow", "多重結合を許可", "#216186", "o"),
    ("ban", "多重結合を禁止", "#b04b26", "^"),
)
INPUT_FILES = ("paired_samples.csv", "cycle46_samples.csv")


def load_trials(stream, name):
    """Group trials by size and target occupancy, with exactly 100 unique seeds."""
    groups = defaultdict(dict)
    for row in csv.DictReader(stream):
        key = int(row["L"]), round(float(row["target_phi"]), 2)
        seed = int(row["seed"])
        if seed in groups[key]:
            raise ValueError(f"Duplicate trial in {name}: {key}, {seed}")
        groups[key][seed] = row
    expected = {(size, phi) for size in SIZES for phi in PHIS}
    if groups.keys() != expected or any(len(rows) != 100 for rows in groups.values()):
        raise ValueError(f"Unexpected condition or trial count: {name}")
    return groups


def load_inputs(data_dir, archive_path):
    if archive_path is None:
        tables = []
        for name in INPUT_FILES:
            with (data_dir / name).open(encoding="utf-8-sig", newline="") as stream:
                tables.append(load_trials(stream, name))
        return tables

    tables = []
    with ZipFile(archive_path) as archive:
        for name in INPUT_FILES:
            entry = f"data/{name}"
            if archive.namelist().count(entry) != 1:
                raise ValueError(f"{archive_path.name} must contain exactly one {entry}")
            with archive.open(entry) as raw, TextIOWrapper(raw, encoding="utf-8-sig", newline="") as stream:
                tables.append(load_trials(stream, name))
    return tables


def mean_se(values):
    """The standard error uses the sample SD with denominator n−1."""
    if len(values) < 2 or not all(math.isfinite(v) for v in values):
        raise ValueError("Need at least two finite observations")
    return mean(values), stdev(values) / math.sqrt(len(values))


def setup_font(font_path):
    if font_path:
        font_manager.fontManager.addfont(font_path)
        font = font_manager.FontProperties(fname=font_path).get_name()
    else:
        installed = set(font_manager.get_font_names())
        candidates = ("Yu Gothic", "Noto Sans CJK JP", "Noto Sans JP", "IPAexGothic",
                      "Hiragino Sans", "Meiryo")
        font = next((name for name in candidates if name in installed), None)
        if font is None:
            raise SystemExit("Install a Japanese font or provide --font PATH.")
    matplotlib.rcParams.update({"font.family": font, "axes.unicode_minus": False,
                                 "axes.spines.top": False, "axes.spines.right": False,
                                 "axes.labelcolor": "#172f40", "text.color": "#172f40",
                                 "font.size": 11, "pdf.fonttype": 42,
                                 "svg.fonttype": "path"})


def save(fig, out, name, title, legend_ax):
    fig.suptitle(title, fontsize=17, fontweight="bold")
    legend_ax.legend(frameon=False, fontsize=9)
    for ax in fig.axes:
        ax.grid(axis="y", alpha=.16)
    for suffix in ("png", "svg"):
        fig.savefig(out / f"{name}.{suffix}", dpi=200)
    plt.close(fig)


def structural_series(groups, size, condition, field, factor, use_p):
    x, y, y_se = [], [], []
    x_se = [] if field == "S1" else None
    for phi in PHIS:
        trials = groups[size, phi].values()
        if field == "S1":
            # Compute the occupied volume of the largest component per trial.
            values = [factor * float(row[f"actual_phi_{condition}"]) * float(row[f"Pmax_{condition}"])
                      for row in trials]
        else:
            values = [factor * float(row[f"{field}_{condition}"]) for row in trials]
        avg, se = mean_se(values)
        y.append(avg)
        y_se.append(se)
        if field == "S1":
            avg_p, se_p = mean_se([100 * float(row[f"p_{condition}"]) for row in trials])
            x.append(avg_p)
            x_se.append(se_p)
        else:
            x.append(mean(100 * float(row[f"p_{condition}"]) for row in trials) if use_p else phi)
    return x, y, x_se, y_se


def draw_structural_panel(ax, size, series, use_p, show_peaks):
    peaks = []
    for (_, label, color, marker), (x, y, x_se, y_se) in zip(CONDITIONS, series):
        ax.errorbar(x, y, xerr=x_se, yerr=y_se, fmt=marker, markersize=3.4,
                    linewidth=.8, capsize=1.5, color=color, label=label)
        if show_peaks:
            peak = max(range(len(y)), key=y.__getitem__)
            peaks.append(x[peak])
            ax.scatter(x[peak], y[peak], s=124, facecolors="none",
                       edgecolors=color, linewidths=1.6, zorder=5)
    ax.set(title=f"L = {size}", xlabel="平均末端結合率 (%)" if use_p else "目標占有率")
    if show_peaks:
        allow, ban = peaks
        ax.set_title(f"L = {size}\nピーク：許可 {allow:.2f} ／ 禁止 {ban:.2f}",
                     fontsize=11, pad=9)
        ax.set_xlim(.33, .58)
        ax.set_ylim(bottom=0)


def structural_figures(groups, out, separate=False):
    specifications = (
        ("01_bond_fraction", "目標占有率と末端結合率", "p", 100, "末端結合率 (%)", False),
        ("02_largest_component", "末端結合率と最大連結成分割合", "Pmax", 100,
         "最大連結成分割合 (%)", True),
        ("03_weighted_cluster", "目標占有率と加重平均クラスターサイズ",
         "cluster_weighted_excl_one", 1, "加重平均サイズ (分子)", False),
        ("05_largest_volume_vs_bonding", "末端結合率と最大連結成分の格子占有率",
         "S1", 100, "最大連結成分の格子占有率 S1 (%)", True),
    )
    for name, title, field, factor, ylabel, use_p in specifications:
        show_peaks = field == "cluster_weighted_excl_one"
        fig, axes = plt.subplots(1, 3, figsize=(12, 4.4 if show_peaks else 3.9),
                                 sharey=not show_peaks, layout="constrained")
        for size, ax in zip(SIZES, axes):
            series = [structural_series(groups, size, cond, field, factor, use_p)
                      for cond, *_ in CONDITIONS]
            draw_structural_panel(ax, size, series, use_p, show_peaks)
            if separate:
                destination = out / "by_size" / f"L{size}"
                destination.mkdir(parents=True, exist_ok=True)
                single, single_ax = plt.subplots(figsize=(7.2, 4.8), layout="constrained")
                draw_structural_panel(single_ax, size, series, use_p, show_peaks)
                single_ax.set_ylabel(ylabel)
                save(single, destination, name, title, single_ax)
        axes[0].set_ylabel(ylabel)
        save(fig, out, name, title, axes[0])


def cycle_figure(groups, out):
    """Calculate each sample's regional density before averaging over samples."""
    fig, axes = plt.subplots(1, 2, figsize=(12, 3.9), layout="constrained")
    for cycle, ax in zip((4, 6), axes):
        for region, label, color, marker in (
            ("largest", "最大成分内", "#216186", "o"),
            ("outside", "最大成分外", "#b04b26", "^"),
        ):
            xs, ys, errors = [], [], []
            for phi in PHIS:
                values = []
                for row in groups[128, phi].values():
                    n, n1 = int(row["N"]), int(row["N1"])
                    denominator = n1 if region == "largest" else n - n1
                    if denominator > 0:
                        values.append(100 * int(row[f"C{cycle}_{region}"]) / denominator)
                if len(values) >= 2:
                    avg, se = mean_se(values)
                    xs.append(phi)
                    ys.append(avg)
                    errors.append(se)
            ax.errorbar(xs, ys, yerr=errors, fmt=marker, markersize=3.4,
                        linewidth=.8, capsize=1.5, color=color, label=label)
            if region == "outside":
                peak = max(range(len(ys)), key=ys.__getitem__)
                point = (xs[peak], ys[peak])
                ax.scatter(*point, s=115, facecolors="none", edgecolors=color,
                           linewidths=1.6, zorder=5)
                ax.annotate(f"外側ピーク：{point[0]:.2f}, {point[1]:.3f}",
                            xy=point, xytext=(18, 10), textcoords="offset points",
                            fontsize=9, color=color,
                            arrowprops={"arrowstyle": "-", "color": color, "lw": .8})
        ax.set(title=f"C{cycle}", xlabel="目標占有率", ylabel="閉路数 (個 / 100分子)")
    save(fig, out, "04_cycle_density", "最大連結成分内外の C4・C6 密度 (L = 128)", axes[0])


def main():
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--data", type=Path, default=here / "data",
                        help="Directory containing paired_samples.csv and cycle46_samples.csv")
    source.add_argument("--archive", type=Path, help="ABSAW_figures_code.zip containing the CSVs")
    parser.add_argument("--output", type=Path, default=here / "figures")
    parser.add_argument("--font", type=Path, help="Japanese TTF, TTC or OTF file")
    parser.add_argument("--separate", action="store_true",
                        help="Also export size-specific figures under figures/by_size/")
    args = parser.parse_args()
    try:
        paired, cycles = load_inputs(args.data, args.archive)
    except (OSError, ValueError, BadZipFile) as error:
        parser.error(str(error))
    for key, rows in paired.items():
        if rows.keys() != cycles[key].keys():
            raise ValueError(f"Trial keys do not match: {key}")
        for row in rows.values():
            if row["_merge"] != "both" or row["N_allow"] != row["N_ban"]:
                raise ValueError(f"Incomplete pair or inconsistent molecule count: {key}")
            if float(row["actual_phi_allow"]) != float(row["actual_phi_ban"]):
                raise ValueError(f"Actual occupancies do not match: {key}")
    args.output.mkdir(parents=True, exist_ok=True)
    setup_font(args.font)
    structural_figures(paired, args.output, separate=args.separate)
    cycle_figure(cycles, args.output)


if __name__ == "__main__":
    main()
