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
from matplotlib import font_manager
import numpy as np



def configure_japanese_font():
    # 役割：日本語の字形を含むフォントを選び、文字化けと欠字を防ぐ。
    # 入力・戻り値はなし。Colabではfonts-noto-cjk等を事前に導入する。
    # 数式はMatplotlibのmathtextを使うため、G_effやR_0等の記号は維持する。
    preferred = ("Noto Sans CJK JP", "IPAexGothic", "IPAGothic", "MS Gothic", "Yu Gothic")
    available = {font.name for font in font_manager.fontManager.ttflist}
    family = next((name for name in preferred if name in available), None)
    if family is None:
        raise RuntimeError("日本語フォントがありません。Noto Sans CJK JP等を導入して再実行してください。")
    plt.rcParams.update({"font.family": family, "axes.unicode_minus": False})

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
    prefix = "" if counts and min(counts) == planned else "未完了データ。 "
    note = f"{prefix}各条件の予定{planned}試料／正常{min(counts)}〜{max(counts)}試料／両面接点あり{min(eligible)}〜{max(eligible)}試料"
    note_conditional = f"{prefix}導通試料のみ：各条件{min(connected)}〜{max(connected)}試料（予定{planned}試料）"
    output = root / "figures"
    output.mkdir(exist_ok=True)
    configure_japanese_font()
    plt.rcParams.update({ "font.size": 11, "axes.spines.top": False, "axes.spines.right": False})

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
    ax.set(xlabel="目標占有率", ylabel="電極間の貫通率", ylim=(-0.04, 1.04), title="電極間の貫通率（95% Wilson信頼区間）")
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
    ax.set(xlabel="目標占有率", ylabel=r"平均コンダクタンス $G_{\mathrm{eff}}R_0$", title="平均コンダクタンス（非貫通・接点なしはG=0、±1 SE）")
    ax.legend()
    fig.supxlabel(note + "\n試料の幾何学的なサイズ依存性を含む。SE：平均の標準誤差。", fontsize=8)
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
    ax.set(ylabel=r"実効抵抗 $R_{\mathrm{eff}}/R_0$", yscale="log", title="導通試料の実効抵抗（中央値・四分位範囲）")
    sample_ax.set(xlabel="目標占有率", ylabel="導通試料数")
    ax.legend()
    fig.supxlabel(note_conditional + "\n四分位範囲は試料間のばらつき。中央値の信頼区間ではない。", fontsize=8)
    save(fig, "03_resistance")

    # 図4：規格化電流の3閾値で通電枝割合を比較する。
    # 分母は全結合E、平均は導通試料のみ。閾値依存性を持つ電流支持集合の指標。
    fig, axes = plt.subplots(1, len(groups), figsize=(5*len(groups), 4.5), sharey=True, squeeze=False, layout="constrained")
    for ax, (size, group) in zip(axes[0], sorted(groups.items())):
        for exponent, marker in ((12, "o"), (10, "s"), (8, "^")):
            ax.errorbar([number(r, "target_phi") for r in group], [number(r, f"active_fraction_1e{exponent}_mean") for r in group],
                        yerr=[number(r, f"active_fraction_1e{exponent}_se") for r in group], fmt=marker, ms=3, capsize=2, label=f"閾値 $10^{{-{exponent}}}$")
        ax.set(xlabel="目標占有率", title=f"L={size}", ylim=(-0.03, 1.03))
        ax.legend(fontsize=8)
    axes[0, 0].set_ylabel("電流が閾値を超える結合の割合")
    fig.suptitle(r"通電枝割合（$|I|/(\Delta V/R_0)$ の閾値を比較、±1 SE）")
    fig.supxlabel(note_conditional, fontsize=8)
    save(fig, "04_current_carrying")

    fig, ax = plt.subplots(figsize=(8, 5), layout="constrained")
    for size, group in sorted(groups.items()):
        ax.errorbar([number(r, "target_phi") for r in group], [number(r, "power_participation_fraction_mean") for r in group],
                    yerr=[number(r, "power_participation_fraction_se") for r in group], fmt="o", ms=3, capsize=2, label=f"L={size}")
    # 図5：電力参加率Qの導通試料平均。大きいほど全E本に対して広く電力を担う。
    # 無電流成分も分母に含むため、通電枝内の均一性だけを測る量ではない。
    ax.set(xlabel="目標占有率", ylabel=r"散逸電力参加率 $(\sum P_e)^2/(E\sum P_e^2)$", ylim=(-0.03, 1.03), title="散逸電力を担う結合の広がり（±1 SE）")
    ax.legend()
    fig.supxlabel(note_conditional + "\n大きいほど全結合に対して散逸が広く分布。SE：平均の標準誤差。", fontsize=8)
    save(fig, "05_power_participation")

    # Preserve the count table alongside each set of plots for interpretation.
    (output / "figure_notes.txt").write_text(
        "01：正常試料の電極間貫通率。接点なしは非貫通。95% Wilson信頼区間。\n"
        "02：全正常試料の平均G×R0。非貫通と接点なしは平均でG=0。±1標準誤差（SE）。\n"
        "03：導通試料のみの抵抗中央値と25〜75%点。下段は導通試料数。IQRは中央値の信頼区間ではない。\n"
        "04：導通試料ごとに全結合中の通電枝割合を計算して平均。規格化電流の3閾値を比較。±1 SE。\n"
        "05：導通試料の散逸電力参加率Q=(ΣP)^2/(EΣP²)。Eは無電流枝も含む全結合数。±1 SE。\n"
        "点と誤差棒のみ。Gは試料形状を含むため材料伝導率と区別する。\n"
        "表示のみ日本語化し、集計CSVの列名・測定値・対象試料・誤差計算は変更していない。\n",
        encoding="utf-8",
    )
    print(output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", type=Path)
    plot(parser.parse_args().study.resolve())
