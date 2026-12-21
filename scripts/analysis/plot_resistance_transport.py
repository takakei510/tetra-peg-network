"""実占有率に対する貫通率と、コンダクタンスに関する図を描く。"""

import argparse
import csv
import json
import math
from collections import defaultdict
from pathlib import Path
from statistics import NormalDist, mean, stdev

from plot_resistance_study import configure_japanese_font, plt


def read_samples(study_dir):
    # settings.json は実行時の電極と枝抵抗を記録している。
    # この幾何補正は x 方向の最外層1層を電極とした立方体試料用。
    settings = json.loads((study_dir / "settings.json").read_text(encoding="utf-8-sig"))
    r0 = float(settings["branch_resistance"])
    if settings["axis"] != "x" or settings["electrode_layers"] != 1:
        raise ValueError("x方向の最外層1層を電極としたデータを指定してください。")
    if not math.isfinite(r0) or r0 <= 0:
        raise ValueError("枝抵抗は有限かつ正である必要があります。")
    study = json.loads((study_dir / "study.json").read_text(encoding="utf-8-sig"))
    if study["config"]["arm_length"] != 5:
        raise ValueError("21格子点を占める腕長5の4分岐モデルを指定してください。")
    with (study_dir / "resistance_samples.csv").open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    return rows, r0


def wilson_interval(successes, count):
    # 二項割合の信頼水準0.95の区間。成功数が0または全数でも区間幅を持つ。
    z = NormalDist().inv_cdf(0.975)
    p = successes / count
    denom = 1 + z**2 / count
    center = (p + z**2 / (2 * count)) / denom
    radius = z * math.sqrt(p * (1 - p) / count + z**2 / (4 * count**2)) / denom
    return min(p, max(0.0, center - radius)), max(p, min(1.0, center + radius))


def summarize(rows, r0):
    # 整数の (L, N) でまとめてから φ=21N/L³ を求める。
    # target_phi は生成設定であり、図の横軸にもグループ分けにも使わない。
    groups = defaultdict(list)
    excluded = defaultdict(int)
    seen = set()
    for row in rows:
        case_id = row["case_id"]
        if case_id in seen:
            raise ValueError(f"重複した試料ID {case_id}")
        seen.add(case_id)
        status = row["status"]
        if status not in {"connected", "disconnected", "missing_electrode_contact"}:
            excluded[status] += 1
            continue
        size, molecules = int(row["L"]), int(row["node_count"])
        if size < 2 or not 0 < 21 * molecules <= size**3:
            raise ValueError(f"不正なサイズまたは分子数 {case_id}")
        occupancy = 21 * molecules / size**3
        if not math.isclose(float(row["actual_phi"]), occupancy, rel_tol=0, abs_tol=1e-12):
            raise ValueError(f"保存済みの実占有率と分子数からの計算が不一致 {case_id}")
        # G_eff は貫通試料で正。両面非貫通と電極接点なしは集団平均で0とする。
        # ソルバーが接点なしに記録した未定義値は入力CSVにそのまま残る。
        connected = status == "connected"
        g = float(row["effective_conductance"]) if connected else 0.0
        if connected and (not math.isfinite(g) or g <= 0):
            raise ValueError(f"貫通試料のコンダクタンスが不正 {case_id}")
        # 格子間隔 a、電極間距離 (L-1)a、公称断面積 (La)²。
        # 無次元伝導率 R0 a σ_eff = G_eff R0 (L-1)/L² を試料ごとに計算する。
        sigma = g * r0 * (size - 1) / size**2
        groups[size, molecules].append((connected, g, sigma))

    summary = []
    for (size, molecules), group in sorted(groups.items()):
        count = len(group)
        spanning = [sigma for connected, _, sigma in group if connected]
        sigma = [value for _, _, value in group]
        conductances = [g for _, g, _ in group]
        lo, hi = wilson_interval(len(spanning), count)
        # 標準誤差の観測単位は1試料。条件付き平均と全試料平均を別列に保存する。
        conductance_mean = mean(conductances)
        conductance_se = stdev(conductances) / math.sqrt(count) if count > 1 else None
        # 同じ (L, N) の試料は分母が共通なので、試料ごとに割って集計する場合と等しい。
        # 非貫通のゼロを含む平均と標準誤差の両方に同じ正の係数を掛ける。
        volume = size**3
        summary.append(dict(
            L=size, N=molecules, phi=21 * molecules / size**3, n_valid=count,
            n_spanning=len(spanning), spanning_probability=len(spanning) / count,
            spanning_ci_low=lo, spanning_ci_high=hi,
            sigma_mean=mean(sigma), sigma_se=stdev(sigma) / math.sqrt(count) if count > 1 else None,
            sigma_spanning_mean=mean(spanning) if spanning else None,
            conductance_mean=conductance_mean, conductance_se=conductance_se,
            conductance_per_site_mean=conductance_mean / volume,
            conductance_per_site_se=None if conductance_se is None else conductance_se / volume,
            conductance_per_molecule_mean=conductance_mean / molecules,
            conductance_per_molecule_se=None if conductance_se is None else conductance_se / molecules,
            # L が共通なので、平均と標準誤差はともに L で割る。
            conductance_per_L_mean=conductance_mean / size,
            conductance_per_L_se=None if conductance_se is None else conductance_se / size,
        ))
    if not summary:
        raise ValueError("集計できる正常試料がありません。")
    return summary, dict(excluded)


def draw(summary, output, quantity="conductivity"):
    # 図1は貫通率を点だけで表示する。Wilson信頼区間は集計CSVに記録する。
    # 図2の誤差棒は全正常試料で計算した平均の標準誤差。
    configure_japanese_font()
    sizes = sorted({row["L"] for row in summary})
    # 図ごとに出力名、集計列の接頭辞、縦軸ラベル、タイトルを指定する。
    spanning = ("01_spanning_probability", None, "電極間の貫通率", "電極間の貫通率")
    if quantity == "conductance":
        figures = [spanning, ("02_effective_conductance", "conductance",
                             r"コンダクタンス $\langle G_{\mathrm{eff}}\rangle$",
                             "コンダクタンスのサイズ依存性")]
    elif quantity == "conductance-per-L":
        figures = [("conductance_per_L", "conductance_per_L",
                    r"$\langle G_{\mathrm{eff}}/L\rangle$",
                    "系の一辺で割ったコンダクタンス")]
    elif quantity == "normalized-conductance":
        figures = [
            ("conductance_per_lattice_site", "conductance_per_site",
             r"格子点数で割ったコンダクタンス $\langle G_{\mathrm{eff}}/L^3\rangle$",
             "格子点数による規格化"),
            ("conductance_per_molecule", "conductance_per_molecule",
             r"分子数で割ったコンダクタンス $\langle G_{\mathrm{eff}}/N\rangle$",
             "分子数による規格化"),
        ]
    else:
        figures = [spanning, ("02_effective_conductivity", "sigma",
                             r"無次元実効電気伝導率 $\langle R_0 a\,\sigma_{\mathrm{eff}}\rangle$",
                             "実効電気伝導率のサイズ依存性")]
    for name, metric, ylabel, title in figures:
        fig, ax = plt.subplots(figsize=(7.8, 4.5), layout="constrained")
        for size in sizes:
            rows = [row for row in summary if row["L"] == size]
            x = [row["phi"] for row in rows]
            if metric is None:
                y = [row["spanning_probability"] for row in rows]
                ax.plot(x, y, "o", ms=3, label=f"L = {size}")
            else:
                mean_key, se_key = f"{metric}_mean", f"{metric}_se"
                y = [row[mean_key] for row in rows]
                err = [row[se_key] if row[se_key] is not None else math.nan for row in rows]
                ax.errorbar(x, y, yerr=err, fmt="o", ms=3, capsize=2, label=f"L = {size}")
        ax.set_xlabel(r"占有率 $\phi = 21N/L^3$")
        ax.set_ylabel(ylabel)
        ax.set_title(title)
        if metric is None:
            ax.set_ylim(-0.04, 1.04)
        else:
            ax.set_ylim(bottom=0)
        ax.spines[["top", "right"]].set_visible(False)
        ax.legend()
        for extension in ("png", "svg"):
            fig.savefig(output / f"{name}.{extension}", dpi=200)
        plt.close(fig)


def main():
    # 元データのフォルダと新しい出力先を明示し、集計CSVと図を一緒に出力する。
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study_dir", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--quantity",
                        choices=("conductance", "conductivity", "normalized-conductance", "conductance-per-L"),
                        default="conductivity",
                        help="G_eff/L は conductance-per-L、G_eff/L³ と G_eff/N は normalized-conductance。")
    args = parser.parse_args()
    rows, r0 = read_samples(args.study_dir)
    summary, excluded = summarize(rows, r0)
    args.output.mkdir(parents=True, exist_ok=True)
    with (args.output / "transport_summary.csv").open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=summary[0])
        writer.writeheader()
        writer.writerows(summary)
    (args.output / "transport_counts.json").write_text(
        json.dumps({"valid": sum(row["n_valid"] for row in summary), "excluded": excluded}, indent=2),
        encoding="utf-8",
    )
    draw(summary, args.output, args.quantity)


if __name__ == "__main__":
    main()
