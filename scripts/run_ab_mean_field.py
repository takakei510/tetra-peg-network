#!/usr/bin/env python3
"""設定した結合率で4腕AB平均場の有限サイズ試料を生成する。"""

import argparse
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
import csv
from datetime import datetime, timezone
from decimal import Decimal, ROUND_HALF_UP
import gzip
import hashlib
import json
from functools import partial
from itertools import product
from pathlib import Path
import random
from statistics import mean, stdev
import sys

ROOT = Path(__file__).resolve().parents[1]
ARMS = 4
MODEL = "ab_mean_field"
METRICS = ("Pmax", "N1", "N2", "clusters", "cluster_weighted_excl_one")


def load_config(path):
    """設定値の型、範囲、有限試料で実現できる結合率を検証する。"""
    source = path.read_bytes()
    config = json.loads(source, parse_float=Decimal)
    fixed = {"schema_version", "model", "molecule_counts", "mixing_ratios", "target_ps",
             "samples_per_condition", "seed", "save_bonds"}
    if not isinstance(config, dict) or config.keys() != fixed:
        raise ValueError("設定キーは configs/experiments/ab-mean-field.json とそろえてください")
    if type(config["schema_version"]) is not int or config["schema_version"] != 1 or config["model"] != MODEL:
        raise ValueError(f"schema_version=1 と model={MODEL} が必要です")
    if type(config["seed"]) is not int or config["seed"] < 0:
        raise ValueError("seed は0以上の整数で指定してください")
    if type(config["samples_per_condition"]) is not int or config["samples_per_condition"] < 1:
        raise ValueError("samples_per_condition は正の整数で指定してください")
    if type(config["save_bonds"]) is not bool:
        raise ValueError("save_bonds は true または false で指定してください")
    for key in ("molecule_counts", "mixing_ratios", "target_ps"):
        if not isinstance(config[key], list) or not config[key]:
            raise ValueError(f"{key} は空でない配列で指定してください")
    for n in config["molecule_counts"]:
        if type(n) is not int or n < 2:
            raise ValueError("molecule_counts は2以上の整数の配列です")
    for key in ("mixing_ratios", "target_ps"):
        for v in config[key]:
            if type(v) not in (int, Decimal) or not Decimal(v).is_finite():
                raise ValueError(f"{key} には有限の数値を指定してください")
        config[key] = [Decimal(v).normalize() for v in config[key]]
    for key in ("molecule_counts", "mixing_ratios", "target_ps"):
        if len(set(config[key])) != len(config[key]):
            raise ValueError(f"{key} に重複値があります")
    for n, r, p in product(config["molecule_counts"], config["mixing_ratios"], config["target_ps"]):
        if not 0 < r < 1 or not 0 <= p <= 1:
            raise ValueError("混合比は0と1の間、結合率は0〜1で指定してください")
        n_a, bonds = resolve_condition(n, r, p)
        if not 0 < n_a < n or bonds > ARMS * min(n_a, n-n_a):
            raise ValueError(f"N={n}, r={r}, p={p} ではA/B末端が不足します。Nまたはpを調整してください")
    return config, source


def resolve_condition(n, r, p):
    """A分子数は最も近い整数へ、結合本数は切り捨てで決める。"""
    n_a = int((n*r).to_integral_value(rounding=ROUND_HALF_UP))
    bonds = int(p * ARMS * n / 2)
    return n_a, bonds


def trial_seed(seed, n, r, p, trial):
    """条件と試料番号からseedを作り、設定配列の順序による影響を避ける。"""
    key = f"{MODEL}:v1:{seed}:{n}:{r}:{p}:{trial}"
    return int.from_bytes(hashlib.sha256(key.encode()).digest()[:8], "big")


def simulate(n, n_a, bonds, seed, edge_writer=None, case_id=None):
    """A/Bから未使用末端を均等に選び、無作為に対応させて分子の成分を求める。"""
    n_b = n - n_a
    rng = random.Random(seed)
    # AとBで同数の末端を非復元抽出する。抽出順の対応で接続相手も無作為になる。
    a_ends = rng.sample(range(ARMS*n_a), bonds)
    b_ends = rng.sample(range(ARMS*n_a, ARMS*n), bonds)
    # 親配列の負の値は、根に属する成分の分子数の符号を反転した値。
    parent = [-1] * n

    def root(m):
        # 親をたどりながら、一段飛ばしで経路を短縮する。
        while parent[m] >= 0:
            if parent[parent[m]] >= 0:
                parent[m] = parent[parent[m]]
            m = parent[m]
        return m

    for bond_id, (a_end, b_end) in enumerate(zip(a_ends, b_ends)):
        a, b = a_end//ARMS, b_end//ARMS
        ra, rb = root(a), root(b)
        if ra != rb:
            if parent[ra] > parent[rb]:
                ra, rb = rb, ra
            parent[ra] += parent[rb]
            parent[rb] = ra
        # 同じ分子対の複数結合も、別の末端を使う限り許可する。
        if edge_writer is not None:
            edge_writer.writerow((case_id, bond_id, a_end, b_end, a, b))
    sizes = [-v for v in parent if v < 0]
    n1 = max(sizes)
    # 同率でも最大成分を1個だけ除外する。
    sizes.remove(n1)
    remaining = n - n1
    return {
        "r_actual": n_a/n, "N_A": n_a, "N_B": n_b, "bonds": bonds,
        "p": 2*bonds/(ARMS*n), "p_A": bonds/(ARMS*n_a), "p_B": bonds/(ARMS*n_b),
        "N1": n1, "N2": max(sizes, default=0), "Pmax": n1/n, "clusters": len(sizes)+1,
        "cluster_weighted_excl_one": sum(s*s for s in sizes)/remaining if remaining else None,
    }


def summarize(condition, samples):
    """1条件の測定量を、試料ごとの値を使って平均する。"""
    result = {**condition, "n_samples": len(samples), "r_actual": samples[0]["r_actual"],
              "p": samples[0]["p"], "p_A": samples[0]["p_A"], "p_B": samples[0]["p_B"]}
    for key in METRICS:
        values = [row[key] for row in samples if row[key] is not None]
        result[f"{key}_n"] = len(values)
        result[f"{key}_mean"] = mean(values) if values else None
        result[f"{key}_se"] = stdev(values)/len(values)**.5 if len(values) > 1 else None
    return result


def write_record(stream, writer, row):
    """最初の行で見出しを確定し、辞書1件をCSVへ追加する。"""
    if writer is None:
        writer = csv.DictWriter(stream, fieldnames=list(row))
        writer.writeheader()
    writer.writerow(row)
    return writer


def generate_condition(parameters, seed, sample_count, edge_writer=None):
    """1条件の全試料を生成する。条件間は独立して別プロセスで実行できる。"""
    n, r, p = parameters
    n_a, bonds = resolve_condition(n, r, p)
    condition = {"model": MODEL, "N": n, "r_target": str(r), "p_target": str(p)}
    samples = []
    for i in range(sample_count):
        seed_i = trial_seed(seed, n, r, p, i)
        case_id = f"N{n}_r{r}_p{p}_i{i:06d}"
        result = simulate(n, n_a, bonds, seed_i, edge_writer, case_id)
        samples.append({**condition, "case_id": case_id, "sample_index": i, "seed": seed_i, **result})
    return condition, samples


def run(config, source, output, workers=1):
    """試料CSV・条件別集計・設定を保存する。完了の記録は最後に書く。"""
    if workers < 1:
        raise ValueError("workers は1以上で指定してください")
    if workers > 1 and config["save_bonds"]:
        raise ValueError("結合一覧を保存する場合は --workers 1 で実行してください")
    output.mkdir(parents=True, exist_ok=False)
    (output/"config.json").write_bytes(source)
    conditions = list(product(config["molecule_counts"], config["mixing_ratios"], config["target_ps"]))
    effective_workers = min(workers, len(conditions))
    count = 0
    with ExitStack() as stack:
        sample_file = stack.enter_context((output/"samples.csv").open("w", encoding="utf-8", newline=""))
        summary_file = stack.enter_context((output/"summary.csv").open("w", encoding="utf-8", newline=""))
        edge_writer = None
        if config["save_bonds"]:
            edges = stack.enter_context(gzip.open(output/"bonds.csv.gz", "wt", encoding="utf-8", newline=""))
            edge_writer = csv.writer(edges)
            edge_writer.writerow(("case_id", "bond_id", "endpoint_a", "endpoint_b", "molecule_a", "molecule_b"))
        sample_writer = summary_writer = None
        generate = partial(generate_condition, seed=config["seed"],
                           sample_count=config["samples_per_condition"])
        if effective_workers > 1:
            pool = stack.enter_context(ProcessPoolExecutor(max_workers=effective_workers))
            # 計算は並行に行い、CSVは親プロセスが設定順に書き出す。
            results = pool.map(generate, conditions)
        else:
            results = (generate(condition, edge_writer=edge_writer) for condition in conditions)
        for j, (condition, samples) in enumerate(results, 1):
            for row in samples:
                sample_writer = write_record(sample_file, sample_writer, row)
            count += len(samples)
            summary_writer = write_record(summary_file, summary_writer, summarize(condition, samples))
            print(f"[{j}/{len(conditions)}] N={condition['N']} r={condition['r_target']} "
                  f"p={condition['p_target']}: {len(samples)} samples", flush=True)
    metadata = {"status": "completed", "model": MODEL, "samples": count,
                "workers": effective_workers, "conditions": len(conditions),
                "python": sys.version.split()[0], "code_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                "config_sha256": hashlib.sha256(source).hexdigest()}
    (output/"run_metadata.json").write_text(json.dumps(metadata, indent=2)+"\n", encoding="utf-8")
    return count


def main():
    """VS Codeのターミナルで設定ファイルを指定して実行する。"""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=ROOT/"configs/experiments/ab-mean-field.json")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--workers", type=int, default=1, help="条件を同時に計算するプロセス数")
    args = parser.parse_args()
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    output = args.output or ROOT/"data"/"ab-mean-field"/stamp
    try:
        config, source = load_config(args.config)
        count = run(config, source, output, workers=args.workers)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    print(f"{count} samples: {output.resolve()}")


if __name__ == "__main__":
    main()
