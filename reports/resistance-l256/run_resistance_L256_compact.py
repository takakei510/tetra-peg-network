"""既存の電気抵抗計算を占有率ごとに並列実行し、グラフを NPZ で保存する。"""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import importlib
import json
import os
import shutil
from tempfile import TemporaryDirectory
from pathlib import Path
import subprocess
import sys

REVISION = "0cf226696fdce8f275e4ac9cb98fcc7c3ffb6595"
VALID = {"connected", "disconnected", "missing_electrode_contact"}


def prepare_source(repo):
    source = repo.parent / "tetra-peg-network-resistance-0cf2266"
    if not source.exists():
        found = subprocess.run(
            ["git", "-C", str(repo), "cat-file", "-e", f"{REVISION}^{{commit}}"],
            stderr=subprocess.DEVNULL,
        )
        if found.returncode:
            subprocess.run(["git", "-C", str(repo), "fetch", "origin", REVISION], check=True)
        subprocess.run(
            ["git", "-C", str(repo), "worktree", "add", "--detach", str(source), REVISION],
            check=True,
        )
    head = subprocess.check_output(["git", "-C", str(source), "rev-parse", "HEAD"], text=True).strip()
    changes = subprocess.check_output(
        ["git", "-C", str(source), "status", "--porcelain", "--untracked-files=no"], text=True
    ).strip()
    if head != REVISION or changes:
        raise RuntimeError(f"電気抵抗計算用 worktree のコミットまたは変更を確認してください: {source}")
    subprocess.run(["make", "-C", str(source), "build/demo_network"], check=True)
    return source



def write_graph(engine, sample, destination):
    """分子ID、中心座標、結合IDと両端の分子IDを保存する。"""
    import numpy as np

    size, cores, bonds, *_ = engine.read_sample(sample)
    coordinates = np.asarray(tuple(cores.values()))
    molecule_ids = np.asarray(tuple(cores))
    edges = np.asarray(bonds, dtype=np.int64).reshape(-1, 3)
    limit = np.iinfo(np.uint32).max
    if molecule_ids.min() < 0 or molecule_ids.max() > limit:
        raise ValueError("分子IDが uint32 の範囲外です。")
    if edges.size and (edges.min() < 0 or edges.max() > limit):
        raise ValueError("結合IDまたは分子IDが uint32 の範囲外です。")
    temporary = destination.with_suffix(".tmp")
    with temporary.open("wb") as stream:
        np.savez_compressed(
            stream,
            L=np.asarray(size, dtype=np.uint16),
            molecule_ids=molecule_ids.astype(np.uint32),
            coordinates=coordinates.astype(np.uint8 if size <= 256 else np.uint16),
            bonds=edges.astype(np.uint32),
        )
    temporary.replace(destination)


def read_graph(path):
    """圧縮グラフを既存の抵抗ソルバーが受け取る形式に戻す。"""
    import numpy as np

    with np.load(path, allow_pickle=False) as archive:
        size = int(archive["L"].item())
        cores = dict(zip(archive["molecule_ids"].tolist(), map(tuple, archive["coordinates"].tolist())))
        bonds = list(map(tuple, archive["bonds"].tolist()))
    return size, cores, bonds


def compact_worker(driver_path, args):
    sys.path.insert(0, str(driver_path.parent))
    study = importlib.import_module("resistance_study")
    process_case = study.process_case

    def process_compact(case, config, generator, root, identity):
        # 既存の計算を使い、詳細出力は試料ごとの一時領域に置く。
        with TemporaryDirectory(prefix="absaw_compact_case_") as temporary:
            staging = Path(temporary)
            shutil.copyfile(root / "settings.json", staging / "settings.json")
            case_root = staging / "cases" / case["case_id"]
            try:
                result = process_case(case, config, generator, staging, identity)
            finally:
                if case_root.is_dir():
                    for attempt in case_root.iterdir():
                        target = root / attempt.relative_to(staging)
                        (target / "sample").mkdir(parents=True, exist_ok=True)
                        for name in ("generation.log", "sample/config.cfg", "sample/placement-summary.csv"):
                            path = attempt / name
                            if path.is_file():
                                shutil.copyfile(path, target / name)
            if result["status"] in VALID:
                source = staging / result["attempt_dir"] / "sample"
                target = root / result["attempt_dir"] / "sample"
                archive = target / "graph.npz"
                write_graph(study.engine, source, archive)
                result["input_sha256"] = {
                    name: study.engine.filehash(target / name) for name in ("config.cfg", "graph.npz")
                }
                result["graph_format"] = "molecular-resistance-graph-npz-v1"
            return result

    study.process_case = process_compact
    sys.argv = [str(driver_path), *args]
    study.main()


def run_shard(driver, generator, root, config, percent, retry, env):
    shard = root / "shards" / f"phi{percent:02d}"
    shard.mkdir(parents=True, exist_ok=True)
    config_path = shard / "config-L256.json"
    shard_config = dict(config, phi_percent=[percent])
    if config_path.exists():
        if json.loads(config_path.read_text(encoding="utf-8")) != shard_config:
            raise ValueError(f"既存の設定が一致しません: {config_path}")
    else:
        with config_path.open("x", encoding="utf-8") as stream:
            json.dump(shard_config, stream, indent=2)
            stream.write("\n")

    command = [sys.executable, "-u", str(Path(__file__).resolve()), "--compact-worker", str(driver), "--config", str(config_path),
               "--output", str(shard), "--generator", str(generator)]
    if retry:
        command.append("--retry-failed")

    log_path = shard / "run.log"
    print(f"開始 φ={percent / 100:.2f}  {log_path}", flush=True)
    with log_path.open("ab") as log:
        process = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, env=env)
    return process.returncode


def merge_results(study, root, config):
    results = []
    for case in study.cases(config):
        percent = round(case["target_phi"] * 100)
        path = root / "shards" / f"phi{percent:02d}" / "cases" / case["case_id"] / "result.json"
        if path.is_file():
            row = json.loads(path.read_text(encoding="utf-8"))
            if any(row[key] != value for key, value in case.items()):
                raise ValueError(f"試料の条件が一致しません: {path}")
            results.append(row)
    study.export(root, results, config)
    return sum(row["status"] in VALID for row in results), len(results)


def execute(study, root, config, generator, selected, jobs, retry, env):
    root.mkdir(parents=True, exist_ok=True)
    driver = Path(study.__file__).resolve()
    failures = []
    with study.output_lock(root):
        settings = {
            "config": config, "archive_format": "molecular-resistance-graph-npz-v1",
            "driver_sha256": study.engine.filehash(driver),
            "launcher_sha256": study.engine.filehash(Path(__file__)),
            "solver_sha256": study.engine.filehash(Path(study.engine.__file__)),
            "generator_sha256": study.engine.filehash(generator),
            "python": sys.version,
            "numpy": study.np.__version__,
            "scipy": study.scipy.__version__,
        }
        manifest = root / "parallel-study.json"
        if manifest.exists():
            recorded = json.loads(manifest.read_text(encoding="utf-8"))
            if recorded != settings:
                raise ValueError("設定または実行環境が前回と異なります。")
        else:
            study.atomic_json(manifest, settings)
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            active = {
                pool.submit(run_shard, driver, generator, root, config, phi, retry, env): phi
                for phi in selected
            }
            try:
                for task in as_completed(active):
                    phi = active[task]
                    status = task.result()
                    if status:
                        failures.append(phi)
                    valid, recorded = merge_results(study, root, config)
                    print(f"終了 φ={phi / 100:.2f} (exit={status})  "
                          f"記録済み {recorded} 件 / 有効 {valid} 件", flush=True)
            except KeyboardInterrupt:
                for task in active:
                    task.cancel()
                raise
        return failures


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True, help="結果の保存先")
    parser.add_argument("--jobs", type=int, default=2, help="同時に走らせる占有率の数")
    parser.add_argument("--phi-start", type=int, default=10, help="例: 40 は目標占有率0.40")
    parser.add_argument("--phi-stop", type=int, default=70, help="終了値を含む")
    parser.add_argument("--retry-failed", action="store_true")
    args = parser.parse_args()
    if args.jobs < 1 or not 10 <= args.phi_start <= args.phi_stop <= 70:
        parser.error("--jobs は1以上、占有率の範囲は10〜70で指定してください。")

    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    import numpy
    import scipy
    print(f"NumPy {numpy.__version__}, SciPy {scipy.__version__}", flush=True)

    repo = Path(subprocess.check_output(["git", "rev-parse", "--show-toplevel"], text=True).strip())
    source = prepare_source(repo)
    sys.path.insert(0, str(source / "scripts" / "analysis"))
    study = importlib.import_module("resistance_study")
    config = study.load_config(source / "configs" / "analysis" / "resistance-study-100.json")
    config["sizes"] = [256]
    if sorted(config["phi_percent"]) != list(range(10, 71)) or sorted(config["seeds"]) != list(range(3, 103)):
        raise ValueError("既存設定の占有率または seed が想定と異なります。")

    selected = list(range(args.phi_start, args.phi_stop + 1))
    jobs = min(args.jobs, len(selected))
    root = args.output.resolve()
    if (root / "cases").exists() or (root / "study.json").exists():
        parser.error("逐次版と混ざらないよう、分割版専用の出力先を指定してください。")
    print(f"{len(selected)} 条件 × 100試料、同時実行 {jobs} 件、保存先 {root}", flush=True)
    failures = execute(study, root, config, source / "build" / "demo_network",
                       selected, jobs, args.retry_failed, env)
    if failures:
        failed = ", ".join(f"{phi / 100:.2f}" for phi in sorted(failures))
        parser.exit(1, f"失敗を含む条件: {failed}。該当の run.log と resistance_summary.csv を確認してください。\n")


if __name__ == "__main__":
    if len(sys.argv) >= 3 and sys.argv[1] == "--compact-worker":
        compact_worker(Path(sys.argv[2]), sys.argv[3:])
    else:
        main()
