"""多重結合の許可・禁止を同じ分子配置で比較するピーク高の予備走査。"""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
from hashlib import sha256
from itertools import groupby
import json
import math
from pathlib import Path
from statistics import mean, stdev
import subprocess
from tempfile import TemporaryDirectory


ROOT = Path(__file__).resolve().parents[1]


def fingerprint(path):
    """大きな軌跡CSVを分割して読み、配置が同一かを確認する。"""
    digest = sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def save_csv(path, rows):
    """完了した表だけを公開し、中断前の正常な表を残す。"""
    temporary = path.with_suffix(".tmp")
    with temporary.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


def read_one(path):
    with path.open(encoding="ascii", newline="") as stream:
        return next(csv.DictReader(stream))


def measure(binary, config, size, phi, seed, allow, work):
    """Cの分子配置・結合・成分集計を実行し、試料ごとの指標を返す。"""
    settings = work / "network.cfg"
    trajectories = work / "trajectories.csv"
    placement = work / "placement.csv"
    network = work / "network.csv"
    clusters = work / "clusters.csv"
    arm = config["arm_length"]
    settings.write_text(
        f"dim=3\nL={size}\nseed={seed}\ntarget_phi={phi}\narm_length={arm}\n"
        f"a_probability={config['target_r']}\nallow_multiple_bonds={int(allow)}\n",
        encoding="ascii",
    )
    per_molecule = 1 + 4 * arm
    attempts = max(10000, 100 * int(float(phi) * size**3 / per_molecule))
    from os import devnull
    with trajectories.open("wb") as stream:
        result = subprocess.run(
            [str(binary), str(settings), devnull, devnull, devnull, str(clusters),
             str(network), str(placement), str(attempts)],
            stdout=stream, stderr=subprocess.PIPE, text=True,
            timeout=config["timeout_seconds"],
        )
    name = "allow" if allow else "ban"
    if result.returncode or f"allow_multiple_bonds={int(allow)} " not in result.stderr:
        raise ValueError(f"L={size}, phi={phi}, seed={seed}, {name}: {result.stderr.strip()}")

    placed, summary = read_one(placement), read_one(network)
    n, edges, largest = (int(summary[key]) for key in ("molecules", "bonds", "largest"))
    with clusters.open(encoding="ascii", newline="") as stream:
        sizes = [int(row["molecule_count"]) for row in csv.DictReader(stream)]
    if (placed["completed"] != "1" or not sizes or n != sum(sizes)
            or int(placed["placed_molecules"]) != n or largest != max(sizes)):
        raise ValueError(f"配置・成分集計の不一致: L={size}, phi={phi}, seed={seed}, {name}")
    # 最大成分を1個だけ除く。同率最大の他成分は残す。
    s_fin = (sum(s * s for s in sizes) - largest**2) / (n - largest) if n != largest else 0.0
    return fingerprint(trajectories), dict(
        N=n, actual_phi=float(placed["actual_phi"]), N1=largest,
        p=edges / (2 * n), cluster_weighted_excl_one=s_fin,
    )


def run_pair(binary, config, size, phi, index, cache_dir):
    """許可と禁止の両条件が揃い、分子配置が一致した試料対だけを保存する。"""
    key = f"{config['seed_namespace']}:{size}:{phi}:{index}"
    seed = int.from_bytes(sha256(key.encode("ascii")).digest()[:8], "big")
    case = dict(L=size, target_phi=phi, seed=seed)
    checkpoint = cache_dir / f"phi{phi}_trial{index:03d}.json"
    if checkpoint.exists():
        row = json.loads(checkpoint.read_text(encoding="ascii"))
        if any(row.get(k) != v for k, v in case.items()):
            raise ValueError(f"保存済み試料の条件が不一致: {checkpoint}")
        return row
    with TemporaryDirectory() as temp:
        work = Path(temp)
        left_hash, allow = measure(binary, config, size, phi, seed, True, work)
        right_hash, ban = measure(binary, config, size, phi, seed, False, work)
    if left_hash != right_hash or allow["N"] != ban["N"]:
        raise ValueError(f"許可と禁止の分子配置が不一致: {case}")
    row = dict(case, placement_sha256=left_hash)
    for condition, values in (("allow", allow), ("ban", ban)):
        row.update({f"{key}_{condition}": value for key, value in values.items()})
    tmp = checkpoint.with_suffix(".tmp")
    tmp.write_text(json.dumps(row), encoding="ascii")
    tmp.replace(checkpoint)
    return row


def summarize(rows, output):
    """各占有率の平均曲線と、各条件の離散ピークを出力する。"""
    summary = []
    for phi, group in groupby(rows, key=lambda row: row["target_phi"]):
        pairs = list(group)
        item = dict(L=pairs[0]["L"], target_phi=phi, pairs=len(pairs))
        for condition in ("allow", "ban"):
            vals = [row[f"cluster_weighted_excl_one_{condition}"] for row in pairs]
            item[f"S_fin_mean_{condition}"] = mean(vals)
            item[f"S_fin_SE_{condition}"] = stdev(vals) / math.sqrt(len(vals)) if len(vals) > 1 else ""
            item[f"p_mean_{condition}"] = mean(row[f"p_{condition}"] for row in pairs)
        summary.append(item)
    save_csv(output / "paired_samples.csv", rows)
    save_csv(output / "condition_summary.csv", summary)

    peaks = []
    for condition in ("allow", "ban"):
        field = f"S_fin_mean_{condition}"
        highest = max(row[field] for row in summary)
        maxima = [i for i, row in enumerate(summary) if row[field] == highest]
        point = summary[maxima[0]]
        status = ("tied" if len(maxima) > 1 else
                  "edge" if maxima[0] in (0, len(summary) - 1) else "interior")
        peaks.append(dict(L=point["L"], condition=condition, target_phi=point["target_phi"],
                          S_fin=highest, SE_at_selected_phi=point[f"S_fin_SE_{condition}"],
                          p=point[f"p_mean_{condition}"], peak_status=status,
                          tied_target_phis=";".join(summary[i]["target_phi"] for i in maxima)))
    save_csv(output / "peaks.csv", peaks)
    return peaks


def run_size(binary, config, size, root, binary_hash):
    output = root / f"L{size}"
    cache = output / "pairs"
    cache.mkdir(parents=True, exist_ok=True)
    manifest = output / "run_config.json"
    identity = dict(config=config, L=size, binary_sha256=binary_hash)
    if manifest.exists():
        if json.loads(manifest.read_text(encoding="ascii")) != identity:
            raise ValueError(f"{output} の設定・実行ファイルが異なります。別の --output を指定してください")
    else:
        tmp = manifest.with_suffix(".tmp")
        tmp.write_text(json.dumps(identity, indent=2), encoding="ascii")
        tmp.replace(manifest)
    rows = []
    for phi in config["target_phis"]:
        for index in range(config["samples"]):
            rows.append(run_pair(binary, config, size, phi, index, cache))
        print(f"L={size} phi={phi}: {len(rows)}/{len(config['target_phis']) * config['samples']} pairs ready", flush=True)
    peaks = summarize(rows, output)
    details = " / ".join(f"{p['condition']} phi={p['target_phi']} S_fin={p['S_fin']:.3f} "
                         f"({p['peak_status']})" for p in peaks)
    print(f"L={size} finished: {details}", flush=True)
    return peaks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=ROOT / "configs/experiments/ab-saw-peak-height-pilot.json")
    parser.add_argument("--binary", type=Path, default=ROOT / "build/demo_network")
    parser.add_argument("--output", type=Path, default=ROOT / "data/ab-saw-peak-height/pilot")
    parser.add_argument("--sizes", type=int, nargs="+", help="設定から実行するサイズを選ぶ")
    parser.add_argument("--workers", type=int, default=3, help="同時に実行するサイズ数")
    args = parser.parse_args()
    try:
        config = json.loads(args.config.read_text(encoding="utf-8"))
        sizes = args.sizes or config["sizes"]
        phis = [float(phi) for phi in config["target_phis"]]
        if (args.workers < 1 or len(set(sizes)) != len(sizes) or not set(sizes) <= set(config["sizes"])
                or len(phis) < 3 or phis != sorted(set(phis)) or not all(0 < p <= 1 for p in phis)
                or config["samples"] < 1):
            raise ValueError("サイズ・占有率・試料数・並列数を確認してください")
        args.output.mkdir(parents=True, exist_ok=True)
        binary = args.binary.resolve()
        digest = fingerprint(binary)
    except (OSError, ValueError, KeyError) as exc:
        parser.error(str(exc))

    failures = []
    with ThreadPoolExecutor(max_workers=min(args.workers, len(sizes))) as pool:
        jobs = {pool.submit(run_size, binary, config, L, args.output, digest): L for L in sizes}
        for job in as_completed(jobs):
            try:
                job.result()
            except (ValueError, OSError, StopIteration, subprocess.TimeoutExpired) as exc:
                failures.append(jobs[job])
                print(f"L={jobs[job]} failed: {exc}", flush=True)
    if failures:
        raise SystemExit(f"Failed sizes: {sorted(failures)}")
    print(f"Results: {args.output.resolve()}")


if __name__ == "__main__":
    main()
