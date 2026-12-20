"""L=128の閉路数を最大連結成分の内外で分子あたりに集計する。"""

import argparse
from collections import defaultdict
import csv
import json
from math import isclose, sqrt
from pathlib import Path
from statistics import mean, stdev

from plot_report_figures import plt, save, setup_font


def read_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def aggregate(cycles, h2, cycle8):
    """同一試料を照合し、内外の分母が正の試料だけを集計する。"""
    c8 = {row["case_id"]: row for row in cycle8}
    if len(c8) != len(cycle8):
        raise ValueError("C8の試料IDが重複しています")
    groups = defaultdict(list)
    found = set()
    seen = set()
    for sample in cycles:
        if int(sample["L"]) != 128:
            continue
        key = sample["case_id"]
        if key in seen:
            raise ValueError(f"{key}: 試料IDが重複しています")
        seen.add(key)
        a = h2[key]
        identity = ("L", "seed", "N", "N1")
        if any(int(sample[field]) != int(a[field]) for field in identity):
            raise ValueError(f"{key}: H2との試料対応が一致しません")
        n, n1 = int(sample["N"]), int(sample["N1"])
        if n <= 0 or not 0 < n1 <= n:
            raise ValueError(f"{key}: 分子数が不正です")
        rho, phi = n / 128**3, float(sample["target_phi"])
        if not isclose(21 * rho, float(sample["actual_phi"])):
            raise ValueError(f"{key}: 実占有率が一致しません")
        sources = {"H2": a, "C4": sample, "C6": sample}
        if key in c8:
            if any(int(sample[field]) != int(c8[key][field]) for field in identity):
                raise ValueError(f"{key}: C8との試料対応が一致しません")
            sources["C8"] = c8[key]
            found.add(key)
        for name, source in sources.items():
            for region, denominator in (("largest", n1), ("outside", n - n1)):
                count = int(source[f"{name}_{region}"])
                if count < 0 or (denominator == 0 and count != 0):
                    raise ValueError(f"{key}: 閉路数が不正です")
                if denominator:
                    groups[name, phi, region].append((rho, count / denominator))
    if found != c8.keys():
        raise ValueError("C8に対応する元試料がありません")
    result = []
    for (name, _, region), samples in sorted(groups.items()):
        rho, density = zip(*samples)
        count = len(density)
        if count < 2:
            raise ValueError("標準誤差の計算に2試料以上が必要です")
        result.append(dict(cycle=name, region=region, rho=mean(rho), n=count,
                           density=mean(density), se=stdev(density) / sqrt(count)))
    return result


def draw(rows, output):
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5), sharex=True, layout="constrained")
    names = ("H2", "C4", "C6", "C8")
    for ax, name in zip(axes.flat, names):
        panel = [row for row in rows if row["cycle"] == name]
        for region, label, marker, color in (
            ("largest", "最大連結成分内", "o", "#216186"),
            ("outside", "最大連結成分外", "^", "#b04b26"),
        ):
            points = [r for r in panel if r["region"] == region]
            ax.errorbar([r["rho"] for r in points], [r["density"] for r in points],
                        yerr=[r["se"] for r in points], marker=marker, color=color, ms=3,
                        lw=.8, linestyle="none" if name == "C8" and len(panel) != 122 else "-", capsize=1.2, label=label)
        title = {"H2": r"$H_2$", "C4": r"$C_4$", "C6": r"$C_6$", "C8": r"$C_8$"}[name]
        counts = sorted({row["n"] for row in panel})
        n_label = str(counts[0]) if len(counts) == 1 else f"{counts[0]}–{counts[-1]}"
        if name == "C8" and (len(panel) != 122 or counts != [100]):
            title += "（予備計算）"
        title += f"  $n={n_label}$"
        ax.set(title=title, ylim=(0, None))
        ax.ticklabel_format(style="plain", axis="y", useOffset=False)
    fig.supylabel("分子あたりの閉路数", fontsize=11)
    fig.supxlabel(r"分子数密度 $\rho=N/L^3$", fontsize=11)
    save(fig, output, "figure4_cycle_density", r"最大連結成分内外の閉路密度（$L=128$）", axes[0, 0])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("cycles", "h2", "cycle8", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    args = parser.parse_args()
    h2 = json.loads(args.h2.read_text(encoding="utf-8"))["rows"]
    rows = aggregate(read_rows(args.cycles), h2, read_rows(args.cycle8))
    args.output.mkdir(parents=True, exist_ok=True)
    with (args.output / "figure4_cycle_density.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    setup_font(None)
    draw(rows, args.output)


if __name__ == "__main__":
    main()
