#!/usr/bin/env python3
"""Draw the initial observables with explicit sample counts and uncertainty."""
# 日本語解説版：実行コミット0cf226696fdce8f275e4ac9cb98fcc7c3ffb6595を基にした説明用コード。
# コメントのみを追加し、式・分岐・入出力・既定値は変更していない。
# 進行中の一括実験は、ハッシュが一致する元の実行版を使って再開すること。

import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def number(row, key):
    # 役割：集計CSVの文字列をfloatへ変換し、空欄・欠損はNaNとする。
    # 入力：row辞書とkey。戻り値：数値またはNaN。欠損を0と混同せず、図の点を欠落させる。
    return float(row[key]) if row.get(key) else np.nan


def plot(root):
    # 役割：既存の条件別CSVと実験設定から、初期観測の5図を描く。
    # 入力：rootはstudy.jsonとresistance_summary.csvのある実験フォルダ。
    # 戻り値はなし。figuresへPNG・SVGと説明TXTを保存し、電位計算はここでは実行しない。
    # 図1はWilson区間、図2・4・5は平均±SE、図3は中央値・IQRであり意味が異なる。
    # 指定出力名が既存なら上書きするので、図の改訂を残す場合は出力先をコピーして使う。
    with (root / "resistance_summary.csv").open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    config = json.loads((root / "study.json").read_text(encoding="utf-8"))["config"]
    groups = defaultdict(list)
    for row in rows:
        groups[int(row["L"])].append(row)
    # 図の注記は予定数・正常数・接点あり数・導通数を区別する。
    # 主平均Gの分母は正常数で、contact-valid nは接点条件付き集計の分母を示す。
    counts = [int(r["n_valid"]) for r in rows]
    eligible = [int(r["n_conductance"]) for r in rows]
    connected = [int(r["n_connected"]) for r in rows]
    planned = len(config["seeds"])
    prefix = "" if counts and min(counts) == planned else "PARTIAL DATA. "
    note = f"{prefix}Planned n={planned}/condition; valid n={min(counts)}-{max(counts)}, contact-valid n={min(eligible)}-{max(eligible)}."
    note_conditional = f"{prefix}Connected samples only; n={min(connected)}-{max(connected)} per condition (planned {planned})."
    output = root / "figures"
    output.mkdir(exist_ok=True)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "axes.spines.top": False, "axes.spines.right": False})

    def save(fig, name):
        # 役割：作成したFigureをPNG（200dpi）とSVGの両形式で保存して閉じる。
        # 入力：figと拡張子なしのname。戻り値はなし。SVGはベクトル図として再利用できる。
        fig.savefig(output / (name + ".png"), dpi=200)
        fig.savefig(output / (name + ".svg"))
        plt.close(fig)

    # 図1：全正常試料の導通割合。95% Wilson区間は非対称になり得る。
    fig, ax = plt.subplots(figsize=(8, 5), layout="constrained")
    for size, group in sorted(groups.items()):
        x = [number(r, "target_phi") for r in group]
        y = np.array([number(r, "spanning_fraction") for r in group])
        interval = np.array([[number(r, "spanning_ci_low") for r in group], [number(r, "spanning_ci_high") for r in group]])
        ax.errorbar(x, y, yerr=np.maximum(0, np.array([y-interval[0], interval[1]-y])), fmt="o", ms=3, capsize=2, label=f"L={size}")
    ax.set(xlabel="Target occupancy", ylabel="Spanning fraction", ylim=(-0.04, 1.04), title="Electrode-to-electrode spanning; 95% Wilson intervals")
    ax.legend()
    fig.supxlabel(note, fontsize=8)
    save(fig, "01_spanning")

    fig, ax = plt.subplots(figsize=(8, 5), layout="constrained")
    # 図2：G_eff×R0は無次元の二端子コンダクタンス。試料形状・サイズ依存性を含む。
    # 材料伝導率として比較するには、電極間距離/断面積による換算規約を別途決める。
    r0 = config["analysis"]["branch_resistance"]
    for size, group in sorted(groups.items()):
        ax.errorbar([number(r, "target_phi") for r in group], [r0*number(r, "conductance_mean") for r in group],
                    yerr=[r0*number(r, "conductance_se") for r in group], fmt="o", ms=3, capsize=2, label=f"L={size}")
    ax.set(xlabel="Target occupancy", ylabel=r"Mean $G_{eff}R_0$", title="Mean conductance; disconnected and missing-contact G=0; ±1 SE")
    ax.legend()
    fig.supxlabel(note + " Geometric size dependence is included.", fontsize=8)
    save(fig, "02_conductance")

    # 図3：導通試料のみのR_eff/R0の中央値とIQR。縦軸は対数。
    # 下段のnはこの条件付き分布の試料数。IQRを中央値の信頼区間と呼ばない。
    fig, (ax, sample_ax) = plt.subplots(2, 1, figsize=(8, 6), sharex=True, height_ratios=(3, 1), layout="constrained")
    for size, group in sorted(groups.items()):
        x = [number(r, "target_phi") for r in group]
        y = np.array([number(r, "resistance_median") for r in group])
        low = np.array([number(r, "resistance_q25") for r in group])
        high = np.array([number(r, "resistance_q75") for r in group])
        ax.errorbar(x, y, yerr=np.array([y-low, high-y]), fmt="o", ms=3, capsize=2, label=f"L={size}")
        sample_ax.plot(x, [number(r, "n_connected") for r in group], "o", ms=3)
    ax.set(ylabel=r"$R_{eff}/R_0$", yscale="log", title="Connected resistance; median and interquartile range")
    sample_ax.set(xlabel="Target occupancy", ylabel="Connected n")
    ax.legend()
    fig.supxlabel(note_conditional + " IQR describes sample variation.", fontsize=8)
    save(fig, "03_resistance")

    # 図4：規格化電流の3閾値で通電枝割合を比較する。
    # 分母は全結合E、平均は導通試料のみ。閾値依存性を持つ電流支持集合の指標。
    fig, axes = plt.subplots(1, len(groups), figsize=(5*len(groups), 4.5), sharey=True, squeeze=False, layout="constrained")
    for ax, (size, group) in zip(axes[0], sorted(groups.items())):
        for exponent, marker in ((12, "o"), (10, "s"), (8, "^")):
            ax.errorbar([number(r, "target_phi") for r in group], [number(r, f"active_fraction_1e{exponent}_mean") for r in group],
                        yerr=[number(r, f"active_fraction_1e{exponent}_se") for r in group], fmt=marker, ms=3, capsize=2, label=f"threshold 1e-{exponent}")
        ax.set(xlabel="Target occupancy", title=f"L={size}", ylim=(-0.03, 1.03))
        ax.legend(fontsize=8)
    axes[0, 0].set_ylabel("Fraction of all bonds with current above threshold")
    fig.suptitle(r"Current-carrying bonds; $|I|/(\Delta V/R_0)$ thresholds, ±1 SE")
    fig.supxlabel(note_conditional, fontsize=8)
    save(fig, "04_current_carrying")

    fig, ax = plt.subplots(figsize=(8, 5), layout="constrained")
    for size, group in sorted(groups.items()):
        ax.errorbar([number(r, "target_phi") for r in group], [number(r, "power_participation_fraction_mean") for r in group],
                    yerr=[number(r, "power_participation_fraction_se") for r in group], fmt="o", ms=3, capsize=2, label=f"L={size}")
    # 図5：電力参加率Qの導通試料平均。大きいほど全E本に対して広く電力を担う。
    # 無電流成分も分母に含むため、通電枝内の均一性だけを測る量ではない。
    ax.set(xlabel="Target occupancy", ylabel=r"$(\sum P_e)^2/(E\sum P_e^2)$", ylim=(-0.03, 1.03), title="Participation of bonds in power dissipation; ±1 SE")
    ax.legend()
    fig.supxlabel(note_conditional + " Larger values indicate a more distributed load.", fontsize=8)
    save(fig, "05_power_participation")

    # Preserve the count table alongside each set of plots for interpretation.
    (output / "figure_notes.txt").write_text(
        "01: spanning fraction among completed valid samples, including missing-contact samples as not spanning. 95% Wilson interval.\n"
        "02: mean G among all valid completed samples; disconnected and absent-contact realizations contribute G=0 by the chosen electrode convention. Raw missing-contact G stays undefined. Contact-conditioned mean is also exported. ±1 SE across samples.\n"
        "03: median and 25th/75th percentiles of connected R only, with connected counts below. IQR is not uncertainty of the median.\n"
        "04: connected-sample mean fraction of all bonds above three normalized current thresholds. ±1 SE. This is current support under the chosen electrodes.\n"
        "05: connected-sample power participation (sum P)^2/(E*sum P^2). ±1 SE. E includes all bonds.\n"
        "Markers and error bars only; no connecting lines or grid. Sizes share an axis but G includes sample geometry.\n"
        "Do not estimate a threshold or exponent from a smoke run. Consult resistance_summary.csv for counts and failures.\n",
        encoding="utf-8",
    )
    print(output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", type=Path)
    plot(parser.parse_args().study.resolve())
