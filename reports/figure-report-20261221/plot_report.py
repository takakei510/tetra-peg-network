"""AB-SAW報告書の図2・図4を集計CSVから再作図する。"""

import argparse
from collections import defaultdict
import csv
from itertools import combinations
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import MultipleLocator
import numpy as np


CONDITIONS = (
    ("allow", "多重結合を許可", "#216186", "o"),
    ("ban", "多重結合を禁止", "#b04b26", "^"),
)

CYCLES = {"H2": r"$H_2$", "C4": r"$C_4$", "C6": r"$C_6$", "C8": r"$C_8$"}
REGIONS = {
    "largest": ("最大連結成分内", "o", "#216186"),
    "outside": ("最大連結成分外", "^", "#b04b26"),
}
AXES = (
    ("phi", r"\phi", r"実占有率 $\phi=21N/L^3$"),
    ("p", r"p", r"末端結合率 $p=2E/(4N)$"),
)


CYCLE_LENGTHS = (4, 6, 8)
COEFFICIENTS = (3, 22, 207)
COLORS = ("#216186", "#b04b26", "#337b5c")
MARKERS = ("o", "^", "s")


def setup_font(path):
    if path is None:
        candidates = (Path("/mnt/c/Windows/Fonts/meiryo.ttc"), Path("C:/Windows/Fonts/meiryo.ttc"))
        path = next((candidate for candidate in candidates if candidate.is_file()), None)
    if path is not None:
        font_manager.fontManager.addfont(path)
        font = font_manager.FontProperties(fname=path).get_name()
    else:
        installed = set(font_manager.get_font_names())
        font = next((name for name in ("Noto Sans CJK JP", "Noto Sans JP", "IPAexGothic", "Yu Gothic")
                     if name in installed), None)
        if font is None:
            raise ValueError("日本語フォントのパスを --font で指定してください。")
    plt.rcParams.update({
        "font.family": font, "font.size": 10, "axes.unicode_minus": False, "svg.fonttype": "path",
        "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#51616b",
        "axes.labelcolor": "#263a47", "text.color": "#203542", "xtick.color": "#405462",
        "ytick.color": "#405462",
    })


def mean_field_curve(p):
    """r=0.5、4腕のAB平均場における巨大連結成分割合を返す。"""
    result = np.zeros_like(p, dtype=float)
    supercritical = p > 1 / 3
    # 巨大成分に届かない腕の確率 u は u=1-p+p*u**3。
    # u=1 の因子を除いた二次式から、p>1/3 の物理解を求める。
    u = (np.sqrt(4 / p[supercritical] - 3) - 1) / 2
    result[supercritical] = 1 - u**4
    return result


def draw_figure2_panel(ax, size, data, peaks, mean_field_samples, *, finite_mean_field=False, curve_legend=True):
    panel = data[size]
    x = np.linspace(.10, .59, 800)
    theory_color = "#20282d"
    curves, marks = [], []
    for index, (rule, label, color, marker) in enumerate(CONDITIONS):
        curves.append(ax.errorbar(
            *panel[rule][:2], yerr=panel[rule][2],
            color=color, marker=marker, ms=2.7, lw=1, capsize=1.3, label=label))
        text = "許可" if rule == "allow" else "禁止"
        peak = peaks[size, rule]
        marks.append(ax.axvline(peak, color=color, ls="--", lw=1.2, alpha=.85,
                                label=f"{text}のピーク  {peak:.4f}"))
    curves += ax.plot(x, mean_field_curve(x), color=theory_color, lw=1.3, label="平均場理論")
    marks.insert(0, ax.axvline(1/3, color=theory_color, ls=":", lw=1.2,
                               label=r"平均場の臨界値  $1/3$"))
    if finite_mean_field:
        for count, points in sorted(mean_field_samples.items()):
            shown = [(p, *point) for p, point in sorted(points.items())
                     if min(s[0].min() for s in panel.values()) <= p <= max(s[0].max() for s in panel.values())]
            if shown:
                p, y, se = np.asarray(shown).T
                curves.append(ax.errorbar(p, y, yerr=se, fmt="D", ms=3.6, mfc="white", color="#555555",
                                          lw=.8, capsize=1.3, label=f"平均場試料  N = {count:,}"))
    ax.set(xlabel=r"末端結合率 $p$", xlim=(.10, .59), ylim=(-.018, 1.02))
    ax.grid(axis="y", alpha=.17)
    if curve_legend:
        ax.add_artist(ax.legend(handles=curves, frameon=False, fontsize=8.0, loc="upper left"))
    ax.legend(handles=marks, frameon=True, facecolor="white", edgecolor="none",
              fontsize=7.8, loc="lower right", framealpha=.94)

def draw_figure4_regions(groups, peaks, output, axis, coordinates):
    key, symbol, xlabel = axis
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5), sharex=True, layout="constrained")
    for ax, (cycle, title) in zip(axes.flat, CYCLES.items()):
        counts = set()
        for region, (label, marker, color) in REGIONS.items():
            rho, means, se, sample_counts = zip(*groups[cycle, region])
            counts.update(sample_counts)
            ax.errorbar([coordinates[x] for x in rho], means, yerr=se, marker=marker,
                        color=color, ms=3, lw=.8, capsize=1.2, label=label)
            if region != "outside":
                continue
            peak_rho, peak_mean, _, _ = peaks[cycle, region]
            x = coordinates[peak_rho]
            ax.scatter([x], [peak_mean], s=94, facecolors="none",
                       edgecolors=color, lw=1.55, zorder=6)
            if cycle == "H2":
                offset, ha, va = (0, -14), "center", "top"
            else:
                offset, ha, va = (15, 7), "left", "bottom"
            ax.annotate("$" + f"{symbol}={x:.4f}" + "$", (x, peak_mean),
                        xytext=offset, textcoords="offset points",
                        ha=ha, va=va, color=color, fontsize=10)
        n_label = str(min(counts)) if len(counts) == 1 else f"{min(counts)}–{max(counts)}"
        ax.set(title=title + f"  $n={n_label}$", ylim=(0, ax.get_ylim()[1] * 1.065))
        ax.ticklabel_format(style="plain", axis="y", useOffset=False)
    fig.supylabel("分子あたりの閉路数", fontsize=11)
    fig.supxlabel(xlabel, fontsize=11)
    save(fig, output, f"figure4_cycle_density_{key}_outside_peaks",
         r"最大連結成分内外の閉路密度（$L=128$）", axes[0, 0])


def draw_figure4_total(phi, counts, phi_peak):
    fig = plt.figure(figsize=(10.8, 7.3), layout="constrained")
    grid = fig.add_gridspec(2, 2, height_ratios=(1.3, 1))
    left = fig.add_subplot(grid[0, 0])
    right = fig.add_subplot(grid[0, 1], sharey=left)
    bottom = fig.add_subplot(grid[1, :])
    fig.suptitle(r"$C_4$・$C_6$・$C_8$ の比較", fontsize=17)

    q = np.linspace(.12, .61, 550)
    zoom = phi >= .599
    for i, (cycle, coefficient, color, marker) in enumerate(zip(CYCLE_LENGTHS, COEFFICIENTS, COLORS, MARKERS)):
        label = fr"$C_{cycle}$"
        left.plot(phi, counts[:, i], color=color, marker=marker, ms=3, lw=1.2, label=label)
        right.plot(q, coefficient * q**cycle, color=color, lw=1.65,
                   label=label + fr"  ($ {coefficient}q^{cycle}$)")
        bottom.plot(phi[zoom], counts[zoom, i], color=color, marker=marker, ms=4, lw=1.35, label=label)

    left.axvline(phi_peak, color="#78909d", ls=":", lw=1,
                 label=r"平均クラスターサイズのピーク $\phi\simeq0.43$")
    right.axvline(.24881182, color="#78909d", ls=":", lw=1, label=r"臨界値 $q_c\simeq0.2488$")
    for number, (i, j) in enumerate(combinations(range(3), 2)):
        x = (COEFFICIENTS[i] / COEFFICIENTS[j]) ** (1 / (CYCLE_LENGTHS[j] - CYCLE_LENGTHS[i]))
        y = COEFFICIENTS[i] * x ** CYCLE_LENGTHS[i]
        right.scatter([x], [y], facecolor="white", edgecolor="#374b57", s=27, zorder=5,
                      label="閉路数の交点" if number == 0 else None)

    occupancy_label = r"実占有率 $\phi$"
    left.set(title=r"(a) AB-SAW（$L=128$）", xlabel=occupancy_label, ylabel="ノードあたりの閉路数",
             xlim=(.086, .813), xticks=np.arange(.10, .81, .10))
    right.set(title="(b) 三次元単純立方格子", xlabel=r"ボンド占有確率 $q$",
              xlim=(.12, .61), xticks=np.arange(.20, .61, .10))
    left.set_yscale("symlog", linthresh=1e-5)
    left.set_ylim(0, 4.7)
    for ax in (left, right):
        ax.legend(frameon=False, fontsize=8.5, loc="upper left")
        ax.grid(axis="y", alpha=.23)
    right.tick_params(labelleft=False)
    bottom.set(title=r"(c) AB-SAWの高占有率域（$L=128$）", xlabel=occupancy_label,
               ylabel="分子あたりの閉路数", xlim=(.595, .805), ylim=(.005, .028))
    bottom.xaxis.set_major_locator(MultipleLocator(.02))
    bottom.grid(axis="y", alpha=.23)
    bottom.legend(loc="upper left", frameon=False, ncol=3)
    return fig



def export(figure, output, name, dpi=200):
    for suffix in ("png", "svg"):
        figure.savefig(output / f"{name}.{suffix}", dpi=dpi, facecolor="white")
    plt.close(figure)


def save(figure, output, name, title, legend_axis):
    figure.suptitle(title, fontsize=17)
    legend_axis.legend(frameon=False, fontsize=9)
    for axis in figure.axes:
        axis.grid(axis="y", alpha=.16)
    export(figure, output, name)


def plot_figure2(sections, output):
    grouped = defaultdict(list)
    for row in sections["figure2"]:
        grouped[int(row["series"]), row["condition"]].append(
            (float(row["x"]), float(row["y"]), float(row["se"]))
        )
    data = defaultdict(dict)
    for (size, rule), values in grouped.items():
        data[size][rule] = np.asarray(sorted(values)).T
    peaks = {(int(r["series"]), r["condition"]): float(r["x"]) for r in sections["figure2_peak"]}
    finite = defaultdict(dict)
    for r in sections["figure2_mean_field"]:
        finite[int(r["series"])][float(r["x"])] = float(r["y"]), float(r["se"])
    ylabel = r"最大連結成分割合 $P_{\mathrm{max}}$"

    figure, axis = plt.subplots(figsize=(8, 4.45), layout="constrained")
    draw_figure2_panel(axis, 128, data, peaks, finite, finite_mean_field=True)
    axis.set(title=r"AB-SAWと平均場の比較（$r=0.50$、$L=128$）", ylabel=ylabel)
    export(figure, output, "figure2_mean_field_L128_peaks", dpi=240)

    figure, axes = plt.subplots(1, 2, figsize=(10.4, 4.35), sharex=True, sharey=True, layout="constrained")
    for index, size in enumerate((32, 64)):
        draw_figure2_panel(axes[index], size, data, peaks, finite, curve_legend=(index == 0))
        axes[index].set_title(fr"$L={size}$")
    axes[0].set_ylabel(ylabel)
    export(figure, output, "figure2_mean_field_L32_L64_supplement", dpi=240)


def plot_figure4(sections, output):
    groups = defaultdict(list)
    for row in sections["figure4_regions"]:
        groups[row["series"], row["condition"]].append(
            (float(row["x"]), float(row["y"]), float(row["se"]), int(row["n"]))
        )
    for group in groups.values():
        group.sort()
    peaks = {key: max(group, key=lambda row: row[1]) for key, group in groups.items() if key[1] == "outside"}
    p_by_density = {float(row["x"]): float(row["y"]) for row in sections["figure4_bond_axis"]}
    coords = {"p": p_by_density, "phi": {rho: 21 * rho for rho in p_by_density}}
    for axis in AXES:
        draw_figure4_regions(groups, peaks, output, axis, coords[axis[0]])

    total = defaultdict(dict)
    for row in sections["figure4_total"]:
        total[float(row["x"])][row["series"]] = float(row["y"])
    phi = np.array(sorted(total))
    counts = np.array([[total[value][f"C{k}"] for k in CYCLE_LENGTHS] for value in phi])
    phi_peak = float(sections["figure4_reference"][0]["x"])
    export(draw_figure4_total(phi, counts, phi_peak), output, "figure4_c4_c6_c8_phi")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=Path(__file__).with_name("plot_data.csv"))
    parser.add_argument("--output", type=Path, default=Path("report-figures-output"))
    parser.add_argument("--font", type=Path, help="日本語フォントのパス")
    args = parser.parse_args()
    sections = defaultdict(list)
    with args.input.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            sections[row["section"]].append(row)
    setup_font(args.font)
    args.output.mkdir(parents=True, exist_ok=True)
    plot_figure2(sections, args.output)
    plot_figure4(sections, args.output)
    print(args.output.resolve())


if __name__ == "__main__":
    main()
