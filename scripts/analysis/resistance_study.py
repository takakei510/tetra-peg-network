#!/usr/bin/env python3
"""Generate repeated AB-SAW samples and summarize their resistor response."""
# 日本語解説版：実行コミット0cf226696fdce8f275e4ac9cb98fcc7c3ffb6595を基にした説明用コード。
# コメントのみを追加し、式・分岐・入出力・既定値は変更していない。
# 進行中の一括実験は、ハッシュが一致する元の実行版を使って再開すること。

import argparse
from collections import Counter, defaultdict
from contextlib import contextmanager
import csv
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import shutil
import statistics
import subprocess
import sys
from tempfile import TemporaryDirectory
import time
from uuid import uuid4

import numpy as np
import scipy
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

import analyze_resistance as engine


def atomic_json(path, value):
    # 役割：JSONを隣接する一時ファイルへ書いた後、指定パスへ置き換える。
    # 入力：pathとJSON化可能なvalue。戻り値はなし。NaNや無限大のJSON出力は許さない。
    # 中断時に書きかけの最終JSONを残しにくくする。ファイルシステムの永続化保証とは別。
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    temporary.replace(path)


@contextmanager
def output_lock(root):
    # 役割：同じ実験出力先に複数プロセスが同時書き込みしないよう、OSのロックを取る。
    # 入力：rootは実験ルート。withブロック終了・プロセス終了でロックは解放される。
    # WindowsとUnixで別のAPIを使用。単一出力先を並列化する機能ではない。
    """Use an OS lock that is released even when a notebook process stops."""
    with (root / ".study.lock").open("a+b") as stream:
        stream.write(b"0")
        stream.flush()
        stream.seek(0)
        if os.name == "nt":
            import msvcrt
            msvcrt.locking(stream.fileno(), msvcrt.LK_NBLCK, 1)
        else:
            import fcntl
            fcntl.flock(stream.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        try:
            yield
        finally:
            stream.seek(0)
            if os.name == "nt":
                msvcrt.locking(stream.fileno(), msvcrt.LK_UNLCK, 1)
            else:
                fcntl.flock(stream.fileno(), fcntl.LOCK_UN)


def load_config(path):
    # 役割：一括実験のJSONを読み、キー・版・サイズ・占有率・seed等を検証する。
    # 入力：path。戻り値：config辞書。phi_percentは整数百分率であり、例42は0.42。
    # 重複する条件は拒否する。解析設定そのものの詳細検証はengine.read_settingsが担当する。
    config = json.loads(path.read_text(encoding="utf-8-sig"))
    expected = {"schema_version", "sizes", "phi_percent", "seeds", "arm_length", "a_probability",
                "attempts_per_molecule", "minimum_attempts", "analysis"}
    if set(config) != expected or config["schema_version"] != 1:
        raise ValueError("Unexpected study configuration keys/version")
    for field, low, high in (("sizes", 2, 1290), ("phi_percent", 1, 99), ("seeds", 0, 2**64 - 1)):
        values = config[field]
        if not values or any(type(v) is not int or not low <= v <= high for v in values):
            raise ValueError(f"Invalid {field}")
        if len(set(values)) != len(values):
            raise ValueError(f"Duplicate {field}")
    for field in ("arm_length", "attempts_per_molecule", "minimum_attempts"):
        if type(config[field]) is not int or config[field] <= 0:
            raise ValueError(f"Invalid {field}")
    if not 0 <= config["a_probability"] <= 1:
        raise ValueError("Invalid A probability")
    return config


def cases(config):
    # 役割：サイズ×目標占有率×seedの組合せを、再現可能な順序で列挙する。
    # 入力：config。戻り値：case_id、L、target_phi、seedを持つ辞書のイテレータ。
    # 同じseedを条件間で使うため、条件間の差を統計解析するときは相関の可能性を検討する。
    for size in sorted(config["sizes"]):
        for percent in sorted(config["phi_percent"]):
            for seed in config["seeds"]:
                yield {"case_id": f"L{size}_phi{percent / 100:.2f}_seed{seed}",
                       "L": size, "target_phi": percent / 100, "seed": seed}


def extras(cores, bonds, branches, settings, summary):
    # 役割：1試料の枝電流から通電枝割合・散逸参加率等を計算する。
    # 入力：コア・結合・枝出力行・設定・summary。枝出力行のindex 3が符号付き電流。
    # 戻り値：追加指標の辞書。非導通試料の通電割合・Qは欠測Noneを保持する。
    # largest_fraction=N1/Nは全試料で求める。通電割合とQの分母Eは全成立結合数。
    result = {"active_fraction_1e12": None, "active_fraction_1e10": None,
              "active_fraction_1e8": None, "power_participation_fraction": None,
              "largest_fraction": None, "terminal_relative_error": None}
    indices = {molecule: i for i, molecule in enumerate(cores)}
    left = np.array([indices[a] for _, a, _ in bonds], dtype=int)
    right = np.array([indices[b] for _, _, b in bonds], dtype=int)
    adjacency = coo_matrix((np.ones(2 * len(bonds)), (np.r_[left, right], np.r_[right, left])),
                           shape=(len(cores), len(cores))).tocsr()
    _, labels = connected_components(adjacency, directed=False)
    result["largest_fraction"] = float(np.bincount(labels).max() / len(cores))
    # largest_fraction は分子を分母とする構造量 N1/N。以下の通電指標は全成立結合を分母とする。
    # 非導通の通電指標は欠測で返すため、図4・5の平均にゼロとして混ざらない。
    if summary["status"] != "connected":
        return result
    current_scale = (settings["voltage_high"] - settings["voltage_low"]) / settings["branch_resistance"]
    # 電圧やR0の単位に依存しないよう、基準電流ΔV/R0で絶対電流を割る。
    # 閾値は総電極電流に対する比ではない。各試料の全成立結合E本が配列の分母となる。
    normalized = np.array([abs(branch[3]) / current_scale for branch in branches])
    # 各閾値で真偽値の平均を取ると「閾値を超えた枝数 / 全枝数」になる。判定は厳密に >。
    # 例えば100枝中20枝が閾値超えなら 0.20。負電流も絶対値で判定し、無電流枝も分母に入る。
    for exponent in (12, 10, 8):
        result[f"active_fraction_1e{exponent}"] = float(np.mean(normalized > 10.0**-exponent))
    # Scaling the powers first avoids overflow and leaves the participation ratio unchanged.
    # 全枝が等抵抗なのでP_e∝I_e²。共通倍率は参加率で消える。
    # w_e=P_e/ΣP_eとするとQ=1/(EΣw_e²)=(ΣP_e)²/(EΣP_e²)。
    # E本が等しく散逸すればQ=1、1本のみならQ=1/E。独立な電気経路の本数ではない。
    powers = np.square(normalized)
    # w_e は試料の総散逸電力のうち枝 e が担う割合。Σw_e=1。
    # 例えば100枝中20枝が均等に散逸し、残りがゼロなら、Σw_e²=1/20 なので Q=0.20。
    # 同じ20枝でも数本に散逸が集中すると Σw_e² が増え、Q は0.20より小さくなる。
    weights = powers / powers.sum()
    result["power_participation_fraction"] = float(1 / (len(bonds) * np.dot(weights, weights)))
    # 流入・流出の差を流入量で割った無次元の診断値。導通時だけ計算する。
    # これは電極間の総電流収支を測る。内部ノードごとのKCL残差や電力収支はソルバー側で別に検査する。
    result["terminal_relative_error"] = abs(summary["current_in"] - summary["current_out"]) / summary["current_in"]
    return result


def compress_input(source, destination, cores_only=False):
    # 役割：入力CSVをgzipへ保存し、必要に応じてコア行だけを残す。
    # 入力：source、destination、cores_only。戻り値はなし。
    # コアのみでも今回の抵抗網は再解析できるが、腕全体のSAW経路は復元できない。
    with source.open(encoding="utf-8", newline="") as incoming, gzip.open(destination, "wt", encoding="utf-8", newline="") as outgoing:
        if not cores_only:
            shutil.copyfileobj(incoming, outgoing)
            return
        reader = csv.DictReader(incoming)
        writer = csv.DictWriter(outgoing, fieldnames=reader.fieldnames)
        writer.writeheader()
        writer.writerows(row for row in reader if row["arm"] == "-1")


def process_case(case, config, generator, root, identity):
    # 役割：1条件・1seedについてC生成器を呼び、抵抗解析と追加指標を保存する。
    # 入力：case、config、生成バイナリgenerator、出力root、実行版情報identity。
    # 戻り値：status・生成状況・抵抗応答・追加指標・所要時間を持つ辞書。
    # 生成未達と解析失敗を非貫通とは区別する。試料入力、枝電流、電位も圧縮保存する。
    attempt = root / "cases" / case["case_id"] / ("attempt_" + uuid4().hex[:8])
    attempt.mkdir(parents=True)
    sample = attempt / "sample"
    sample.mkdir()
    result = dict(case, attempt_dir=attempt.relative_to(root).as_posix(), status="generation_error")
    started = time.perf_counter()
    with TemporaryDirectory(prefix="absaw_resistance_") as temporary:
        raw = Path(temporary)
        config_text = (f"dim=3\nL={case['L']}\nseed={case['seed']}\ntarget_phi={case['target_phi']:.2f}\n"
                       f"arm_length={config['arm_length']}\na_probability={config['a_probability']}\n")
        (raw / "config.cfg").write_text(config_text, encoding="utf-8")
        (sample / "config.cfg").write_text(config_text, encoding="utf-8")
        # 1分子の占有格子点数は1+4×腕長。床関数で整数分子数へ変換するため、
        # 目標占有率と実占有率はわずかに異なり得る。actual_phiは生成結果から別に記録する。
        target_n = (int(case["L"]**3 * case["target_phi"]) // (1 + 4 * config["arm_length"]))
        attempts = max(config["minimum_attempts"], target_n * config["attempts_per_molecule"])
        filenames = ("candidates", "bonds", "cluster-members", "cluster-summary", "network-summary", "placement-summary")
        command = [str(generator), str(raw / "config.cfg"),
                   *(str(raw / (name + ".csv")) for name in filenames), str(attempts)]
        with (raw / "trajectories.csv").open("wb") as coordinates, (attempt / "generation.log").open("wb") as log:
            completed = subprocess.run(command, stdout=coordinates, stderr=log)
        placement_path = raw / "placement-summary.csv"
        placement = {}
        if placement_path.is_file():
            shutil.copyfile(placement_path, sample / placement_path.name)
            with placement_path.open(encoding="utf-8", newline="") as stream:
                placement, = csv.DictReader(stream)
        result.update(actual_phi=float(placement["actual_phi"]) if placement else None,
                      placement_attempts=int(placement["attempts"]) if placement else None,
                      generation_exit=completed.returncode)
        if completed.returncode == 3 and placement.get("completed") == "0":
            # 配置試行上限で目標数まで生成できなかった状態。物理的な非貫通へ置き換えない。
            result["status"] = "generation_incomplete"
        elif completed.returncode == 0 and placement.get("completed") == "1":
            result["status"] = "analysis_error"
            atomic_json(raw / "run.json", {"status": "completed", "run_id": case["case_id"], "git_commit": identity["code_commit"]})
            size, cores, bonds, paths, _, _ = engine.read_sample(raw)
            settings_path = root / "settings.json"
            settings = engine.read_settings(settings_path, size)
            summary, nodes, branches = engine.solve_resistance(size, cores, bonds, settings)
            nodes, branches = list(nodes), list(branches)
            result.update(summary)
            result.update(extras(cores, bonds, branches, settings, summary))
            # A core-only trajectory is sufficient to reproduce this molecular resistor graph.
            compress_input(raw / "trajectories.csv", sample / "trajectories.csv.gz", cores_only=True)
            compress_input(raw / "bonds.csv", sample / "bonds.csv.gz")
            atomic_json(sample / "run.json", {"status": "completed", "run_id": case["case_id"],
                        "git_commit": identity["code_commit"], "trajectory_representation": "cores_only"})
            for filename, header, values in (
                ("node-potentials.csv.gz", ("molecule", "electrode", "potential"), nodes),
                ("bond-currents.csv.gz", ("bond_id", "molecule_a", "molecule_b", "current_a_to_b", "dissipated_power"), branches),
            ):
                with gzip.open(attempt / filename, "wt", encoding="utf-8", newline="") as stream:
                    writer = csv.writer(stream)
                    writer.writerow(header)
                    writer.writerows(values)
            result["input_sha256"] = {name: engine.filehash(sample / name) for name in ("config.cfg", "trajectories.csv.gz", "bonds.csv.gz")}
    result["seconds"] = time.perf_counter() - started
    return result


def mean_se(values):
    # 役割：試料ごとの値の算術平均と、平均値の標準誤差SEを返す。
    # 入力：values。戻り値：(平均, 標本SD/√n)。n=0は(None,None)、n=1はSE=None。
    # SEは試料間SDそのものではない。枝を独立試料にせず、1試料を1観測とする。
    if not values:
        return None, None
    # 標本標準偏差はn−1で規格化される。SE=s/√nは平均の推定誤差。
    # n=1でSE=0とすると誤解を生むため、Noneとして未定義を残す。
    return statistics.mean(values), statistics.stdev(values) / math.sqrt(len(values)) if len(values) > 1 else None


def wilson(successes, total):
    # 役割：二項割合の95% Wilson信頼区間を計算する。
    # 入力：成功数successesと試行数total。戻り値：(下限,上限)、total=0なら欠測。
    # 成功0や全成功でも幅を持つ。100/100を母集団確率1と断定しないための区間。
    if not total:
        return None, None
    # 95%区間の正規分位点z≈1.96を使うWilsonスコア区間。
    # 二項割合の単純な±1.96√(p(1−p)/n)とは異なり、0件・全件でも幅を保つ。
    z = statistics.NormalDist().inv_cdf(0.975)
    fraction = successes / total
    denominator = 1 + z*z / total
    center = (fraction + z*z / (2 * total)) / denominator
    half = z * math.sqrt(fraction*(1-fraction)/total + z*z/(4*total*total)) / denominator
    return max(0, center-half), min(1, center+half)


def summarize(rows, config):
    # 役割：試料辞書を(L,目標占有率)でまとめ、条件ごとの集計行を返す。
    # 入力：rowsとconfig。戻り値：条件別辞書のリスト。失敗・未実施も件数で記録する。
    # 主平均Gは全正常試料、抵抗四分位・通電割合・Qは導通試料のみが対象。
    # どの量も同じ分母・同じ母集団とは限らない。各図とn列を対応付けて読む。
    # 集計キーは (L, target_phi)。CSVの actual_phi は実際に配置した格子点割合を記録する別の列。
    # 同じ条件内の1 seed を1観測とし、結合1本を1試料には数えない。
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["L"], row["target_phi"]].append(row)
    output = []
    for size in sorted(config["sizes"]):
        for percent in sorted(config["phi_percent"]):
            group = grouped[size, percent/100]
            # valid は正常に状態を判定できた全試料。電極に接点がない試料もここに入る。
            # connected は両電極間に経路がある試料、measured は両面に接点がある試料（非貫通も含む）。
            # 未実行の試料は group に入らず、生成・解析失敗は group には入るが valid に入らない。
            valid = [r for r in group if r["status"] in {"connected", "disconnected", "missing_electrode_contact"}]
            connected = [r for r in valid if r["status"] == "connected"]
            measured = [r for r in valid if r["status"] != "missing_electrode_contact"]
            row = {"L": size, "target_phi": percent/100, "n_planned": len(config["seeds"]),
                   "n_attempted": len(group), "n_valid": len(valid), "n_connected": len(connected),
                   "n_contact_missing": len(valid)-len(measured), "n_failed": len(group)-len(valid),
                   "n_pending": len(config["seeds"])-len(group),
                   "spanning_fraction": len(connected)/len(valid) if valid else None}
            # 図1は n_connected/n_valid。接点なしは分母に入り、成功数には入らない。
            # 例えば正常100、導通37なら貫通率0.37で、Wilson区間にも試行数100を渡す。
            row["spanning_ci_low"], row["spanning_ci_high"] = wilson(len(connected), len(valid))
            # With the specified electrode rule, absent contact carries no terminal current.
            # Keep the engine's undefined raw value, but count that realization as G=0 here.
            # 注意：n_conductanceは接点が両面にある試料数。
            # 直後のconductance_meanは全validを対象とするため、主平均Gの分母はn_valid。
            row["n_conductance"] = len(measured)
            # 全正常試料を等重みで平均する。非貫通G=0を含め、接点なしもこの電極規約で0を与える。
            # rawの接点なしGは改変しない。失敗試料はvalidに含まず、除外件数を別に残す。
            row["conductance_mean"], row["conductance_se"] = mean_se([
                0.0 if r["status"] == "missing_electrode_contact" else r["effective_conductance"] for r in valid
            ])
            # 接点条件付き平均の分母は n_conductance。両面に接点がある非貫通試料の G=0 も含む。
            # 電極に接点がないことの影響を確認する補助指標で、図2の主平均とは別の列に保存する。
            row["conductance_contact_mean"], row["conductance_contact_se"] = mean_se([r["effective_conductance"] for r in measured])
            # 抵抗は導通試料に限定。非貫通の∞を有限抵抗分布に混ぜない。
            # 中央値・IQRは条件付き分布であり、全試料平均Gの逆数とは一般に一致しない。
            ratios = [r["resistance_ratio"] for r in connected]
            # 図3の縦の範囲は試料分布の25〜75パーセンタイル。50パーセンタイルが中央値。
            # 導通数が0なら欠測、1なら3つの分位点は同じ値になる。下段の導通試料数を併せて読む。
            for name, quantile in (("resistance_q25", 0.25), ("resistance_median", 0.5), ("resistance_q75", 0.75)):
                row[name] = float(np.quantile(ratios, quantile)) if ratios else None
            # 通電割合とQも導通試料内の平均。枝数で重み付けせず1試料1観測で集計する。
            # 低占有率では少数の偶然貫通した試料だけが対象となるため、n_connectedと併せて読む。
            for metric in ("active_fraction_1e12", "active_fraction_1e10", "active_fraction_1e8", "power_participation_fraction"):
                # 図4・5は先に1試料ずつ割合を求め、次に導通試料を等重みで平均する。
                # 例えば E=10で割合0.2、E=100で割合0.6 の2試料なら、図に出る平均は0.4。
                # 結合をまとめて数える (2+60)/(10+100) とは別の測定量。
                row[metric+"_mean"], row[metric+"_se"] = mean_se([r[metric] for r in connected])
            # 電極接点数は正常試料すべてで平均する。接点なしの試料では該当する面の個数0も含む。
            # 残差の最大値は導通試料のみを対象とし、導通試料がなければ欠測のままにする。
            row["contacts_high_mean"], _ = mean_se([r["high_count"] for r in valid])
            row["contacts_low_mean"], _ = mean_se([r["low_count"] for r in valid])
            row["terminal_relative_error_max"] = max((r["terminal_relative_error"] for r in connected), default=None)
            output.append(row)
    return output


def export(root, rows, config):
    # 役割：試料別CSVと条件別集計CSVを一時ファイル経由で更新する。
    # 入力：root、rows、config。戻り値はなし。入力ハッシュ辞書はCSV列から除く。
    # 2つのCSVを一括の原子的操作で更新するわけではない。試料JSONが個別の保存記録。
    for filename, values in (("resistance_samples.csv", rows), ("resistance_summary.csv", summarize(rows, config))):
        if not values:
            continue
        temporary = root / (filename + ".tmp")
        fields = list(dict.fromkeys(key for row in values for key in row if key != "input_sha256"))
        with temporary.open("w", encoding="utf-8-sig", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore")
            writer.writeheader()
            writer.writerows(values)
        temporary.replace(root / filename)


def run(config, root, generator, retry_failed=False, analyze_only=False):
    # 役割：一括実験を順次実行し、既存の試料JSONを使って中断後に再開する。
    # 入力：設定、出力先、生成器、失敗再試行フラグ、集計のみフラグ。戻り値：状態別件数。
    # コード・生成器・設定のハッシュが変われば同じ出力先での継続を拒否する。
    # コメント追加でもファイルハッシュは変わるので、進行中の実験は元の実行版で再開する。
    root.mkdir(parents=True, exist_ok=True)
    source = Path(__file__)
    try:
        revision = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=source.parent, stderr=subprocess.DEVNULL, text=True).strip()
    except (OSError, subprocess.CalledProcessError):
        revision = None
    identity = {"schema_version": 1, "config": config, "code_commit": revision,
                "driver_sha256": engine.filehash(source), "solver_sha256": engine.filehash(Path(engine.__file__)),
                "generator_sha256": engine.filehash(generator), "python": platform.python_version(),
                "numpy": np.__version__, "scipy": scipy.__version__}
    marker = root / "study.json"
    with output_lock(root):
        if marker.exists():
            recorded = json.loads(marker.read_text(encoding="utf-8"))
            # 計算処理が同じでも、コメント追加でdriver/solverのファイルハッシュは変化する。
            # 既存出力の継続は元版を使い、新しい版の計算は別出力先へ保存して来歴を守る。
            for key in ("config", "driver_sha256", "solver_sha256", "generator_sha256"):
                if recorded[key] != identity[key]:
                    raise ValueError(f"Study {key} changed; use the original environment or a new output")
        else:
            if analyze_only:
                raise FileNotFoundError(marker)
            atomic_json(marker, identity)
        atomic_json(root / "settings.json", config["analysis"])
        rows = []
        for case in cases(config):
            destination = root / "cases" / case["case_id"] / "result.json"
            previous = json.loads(destination.read_text(encoding="utf-8")) if destination.is_file() else None
            failure = previous and previous["status"] in {"generation_incomplete", "generation_error", "analysis_error"}
            # 保存済みの成功・非貫通結果は再計算せず利用する。失敗だけ明示指定で再試行する。
            # ランダムなattempt名は保存先の衝突回避用であり、シミュレーションのseedとは別。
            if previous and not (failure and retry_failed and not analyze_only):
                rows.append(previous)
                continue
            if analyze_only:
                continue
            try:
                result = process_case(case, config, generator, root, identity)
            except Exception as exc:
                # Preserve the failed attempt and make its exclusion explicit in sample counts.
                result = dict(case, status="analysis_error", error=f"{type(exc).__name__}: {exc}")
            destination.parent.mkdir(parents=True, exist_ok=True)
            atomic_json(destination, {k: ("inf" if isinstance(v, float) and v == math.inf else v) for k, v in result.items()})
            # Use the serialized form consistently across initial runs and resumes.
            rows.append(json.loads(destination.read_text(encoding="utf-8")))
            if len(rows) % len(config["seeds"]) == 0:
                export(root, rows, config)
            print(f"{len(rows)} {case['case_id']} {result['status']}", flush=True)
        export(root, rows, config)
        counts = dict(Counter(r["status"] for r in rows))
        print(json.dumps(counts), flush=True)
        return counts


def main():
    # 役割：一括実験のCLIを解釈し、予定件数・完了状態を出力する。
    # 入力：--config、--output、--generator、任意の再試行・集計のみ指定。
    # 生成または解析の失敗があれば終了コード1。非貫通は正常な物理結果なので失敗に含めない。
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--generator", required=True, type=Path)
    parser.add_argument("--retry-failed", action="store_true")
    parser.add_argument("--analyze-only", action="store_true")
    args = parser.parse_args()
    config = load_config(args.config)
    print(f"Planned samples: {sum(1 for _ in cases(config))}", flush=True)
    counts = run(config, args.output.resolve(), args.generator.resolve(), args.retry_failed, args.analyze_only)
    if any(counts.get(key, 0) for key in ("generation_incomplete", "generation_error", "analysis_error")):
        parser.exit(1, "Some samples failed. Inspect counts/logs before using the figures.\n")


if __name__ == "__main__":
    main()
