#!/usr/bin/env python3
"""AB-SAWの混合比・占有率走査を実行し、作図用の試料CSVを出力する。"""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import hashlib
from io import StringIO
import itertools
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory, NamedTemporaryFile

ROOT = Path(__file__).resolve().parents[1]


def run_sample(task):
    """従来のC実行ファイルを呼び、配置・結合・クラスタ統計を取得する。"""
    binary, case, cache, timeout = task
    if cache.exists():
        row = json.loads(cache.read_text(encoding="utf-8"))
        if all(row.get(key) == value for key, value in case.items()):
            return row
        raise ValueError(f"保存済み試料の条件が不一致: {cache}")

    ratio, size, phi, seed = (case[key] for key in ("target_r", "L", "target_phi", "seed"))
    with TemporaryDirectory() as temp:
        work = Path(temp)
        config = work / "network.cfg"
        config.write_text(f"dim=3\nL={size}\nseed={seed}\ntarget_phi={phi}\n"
                          f"arm_length=5\na_probability={ratio}\n", encoding="ascii")
        # 既存の濃度走査と同じ試行上限。座標・候補・結合の大きなCSVは保存しない。
        attempts = max(10000, 100 * int(float(phi) * size**3 / 21))
        clusters = work / "cluster.csv"
        network = work / "network.csv"
        placement = work / "placement.csv"
        result = subprocess.run(
            [str(binary), str(config), os.devnull, os.devnull, os.devnull,
             str(clusters), str(network), str(placement), str(attempts)],
            stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True, timeout=timeout,
        )
        if result.returncode:
            raise ValueError(f"配置・解析失敗 {case}: {result.stderr.strip()}")
        with placement.open(newline="") as stream:
            placed = next(csv.DictReader(stream))
        with network.open(newline="") as stream:
            summary = next(csv.DictReader(stream))
        with clusters.open(newline="") as stream:
            sizes = sorted((int(r["molecule_count"]) for r in csv.DictReader(stream)), reverse=True)

    n, bonds, a, b = (int(x) for x in (summary["molecules"], summary["bonds"],
                                      placed["type_A"], placed["type_B"]))
    if (placed["completed"] != "1" or n <= 0 or n != a + b or n != sum(sizes)
            or sizes[0] != int(summary["largest"]) or not 0 <= bonds <= 4 * min(a, b)):
        raise ValueError(f"配置・クラスタ集計の整合性エラー: {case}")
    # 同率最大でも1成分だけ除外する。残りが空の試料では S_fin を0とする。
    rest = sizes[1:]
    row = dict(case, actual_r=a / n, N_A=a, N_B=b, N_allow=n, E=bonds,
               actual_phi_allow=float(placed["actual_phi"]), p_allow=bonds / (2 * n),
               p_A=bonds / (4 * a) if a else None, p_B=bonds / (4 * b) if b else None,
               N1=sizes[0], N2=int(summary["second_largest"]), Pmax_allow=sizes[0] / n,
               cluster_weighted_excl_one_allow=sum(s*s for s in rest) / sum(rest) if rest else 0)
    write_atomic(cache, json.dumps(row))
    return row


def write_atomic(path, content):
    """中断時に未完成のJSON・CSVを結果として残さない。"""
    stream = NamedTemporaryFile(mode="wb", dir=path.parent, delete=False)
    temp = Path(stream.name)
    try:
        with stream:
            stream.write(content.encode("utf-8"))
        temp.replace(path)
    finally:
        temp.unlink(missing_ok=True)


def make_cases(config):
    """混合比・サイズ・占有率・試料番号から固定seedを作る。"""
    if "sweeps" in config:
        if any(key in config for key in ("ratios", "sizes", "target_phis")):
            raise ValueError("sweeps と全条件共通の走査設定は同時に指定できません")
        conditions = [(sweep["target_r"], sweep["L"], phi)
                      for sweep in config["sweeps"] for phi in sweep["target_phis"]]
    else:
        conditions = itertools.product(config["ratios"], config["sizes"], config["target_phis"])

    cases = []
    seen = set()
    for r, size, phi in conditions:
        physical_condition = (float(r), size, float(phi))
        if physical_condition in seen:
            raise ValueError(f"実行条件が重複しています: r={r}, L={size}, 目標占有率={phi}")
        seen.add(physical_condition)
        for index in range(config["samples"]):
            key = f'{config["seed_namespace"]}:{r}:{size}:{phi}:{index}'
            seed = int.from_bytes(hashlib.sha256(key.encode()).digest()[:8], "big")
            cases.append(dict(target_r=r, L=size, target_phi=phi, trial=index, seed=seed))
    if not cases or len({c["seed"] for c in cases}) != len(cases):
        raise ValueError("実行条件が空、または重複しています")
    return cases


def main():
    """6並列で実行し、各混合比の完了済みデータをCSVへまとめる。"""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path,
                        default=ROOT / "configs/experiments/ab-saw-mixing-pilot.json")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--binary", type=Path, default=ROOT / "build/demo_network")
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--plan", action="store_true")
    args = parser.parse_args()
    try:
        config = json.loads(args.config.read_text(encoding="utf-8"))
        cases = make_cases(config)
    except (OSError, KeyError, TypeError, ValueError) as exc:
        parser.error(str(exc))
    if args.workers < 1 or config["timeout_seconds"] <= 0:
        parser.error("並列数と時間上限は正の値を指定してください")
    print(f"{len(cases)} samples; {args.workers} workers", flush=True)
    if args.plan:
        return

    binary = args.binary.resolve()
    out = args.output.resolve()
    cases_dir = out / "cases"
    cases_dir.mkdir(parents=True, exist_ok=True)
    state = dict(config=config, binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),
                 runner_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    state_path = out / "run_metadata.json"
    if state_path.exists() and json.loads(state_path.read_text(encoding="utf-8")) != state:
        parser.error("保存先の設定・実行ファイル・集計コードが異なります。別の --output を指定してください")
    write_atomic(state_path, json.dumps(state, indent=2))
    tasks = [(binary, case, cases_dir / f'{case["seed"]}.json', config["timeout_seconds"])
             for case in cases]

    # C計算は別プロセスで動く。重いLから投入して終盤に待ちが集中しにくくする。
    rows = []
    failures = []
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        tasks.sort(key=lambda task: task[1]["L"], reverse=True)
        futures = {pool.submit(run_sample, task): task[1] for task in tasks}
        try:
            for i, future in enumerate(as_completed(futures), start=1):
                try:
                    rows.append(future.result())
                except (OSError, ValueError, subprocess.TimeoutExpired) as exc:
                    failures.append(futures[future])
                    print(f"Failed: {futures[future]}: {exc}", flush=True)
                if i % 20 == 0 or i == len(tasks):
                    print(f"{i}/{len(tasks)} checked; {len(failures)} failed", flush=True)
        except KeyboardInterrupt:
            for future in futures:
                future.cancel()
            raise
    if failures:
        parser.error(f"{len(failures)} samples failed; completed samples are preserved in {cases_dir}")
    rows.sort(key=lambda row: (row["target_r"], row["L"], row["target_phi"], row["trial"]))
    for r, group in itertools.groupby(rows, key=lambda row: row["target_r"]):
        stream = StringIO(newline="")
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(group)
        path = out / f"samples_r{r}.csv"
        write_atomic(path, stream.getvalue())
        print(path)


if __name__ == "__main__":
    main()
