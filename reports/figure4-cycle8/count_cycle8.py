"""既存試料を同じseedで再生成し、照合した分子グラフのC8を計数する。"""

import argparse
from collections import defaultdict, deque
from concurrent.futures import ThreadPoolExecutor
import csv
from os import devnull
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from analyze_cycles_46 import graph, write_csv


def simple_cycle_counts(adj, owner):
    """単純グラフの2-coreで、回転・向きの重複を除き4・6・8閉路を数える。"""
    degree = [len(neighbors) for neighbors in adj]
    active = [True] * len(adj)
    leaves = deque(i for i, value in enumerate(degree) if value < 2)
    while leaves:
        node = leaves.popleft()
        active[node] = False
        for other in adj[node]:
            if active[other]:
                degree[other] -= 1
                if degree[other] == 1:
                    leaves.append(other)
    core = {i: tuple(j for j in adj[i] if active[j]) for i, keep in enumerate(active) if keep}
    counts = defaultdict(lambda: dict.fromkeys((4, 6, 8), 0))
    for start in core:
        path = [start]
        seen = {start}
        component = counts[owner[start]]

        def visit(node):
            depth = len(path)
            for neighbor in core[node]:
                if neighbor == start and depth in component and path[1] < node:
                    component[depth] += 1
                elif depth < 8 and neighbor > start and neighbor not in seen:
                    path.append(neighbor)
                    seen.add(neighbor)
                    visit(neighbor)
                    seen.remove(neighbor)
                    path.pop()

        visit(start)
    return counts


def measure(binary, sample, h2):
    n, n1, seed = (int(sample[key]) for key in ("N", "N1", "seed"))
    phi = sample["target_phi"]
    with TemporaryDirectory() as temporary:
        scratch = Path(temporary)
        config, bonds, placement = (scratch / name for name in ("run.cfg", "bonds.csv", "placement.csv"))
        config.write_text(f"dim=3\nL=128\nseed={seed}\ntarget_phi={phi}\narm_length=5\n"
                          "a_probability=0.5\nallow_multiple_bonds=1\n", encoding="ascii")
        subprocess.run([str(binary), str(config), devnull, str(bonds), devnull, devnull,
                        devnull, str(placement), str(max(10000, 100*n))],
                       stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True,
                       timeout=600, check=True)
        with placement.open(newline="") as stream:
            placed = next(csv.DictReader(stream))
        if placed["completed"] != "1" or int(placed["placed_molecules"]) != n:
            raise ValueError(f"{sample['case_id']}: 配置分子数が一致しません")
        with bonds.open(newline="") as stream:
            adj, _, owner, clusters, _ = graph(n, csv.DictReader(stream))
    largest = min(clusters, key=lambda row: (-row["size"], row["cluster_id"]))
    cid = largest["cluster_id"]
    if (largest["size"] != n1 or cid != h2["largest_id"]
            or largest["H2"] != h2["H2_largest"]
            or sum(row["H2"] for row in clusters) != h2["H2"]):
        raise ValueError(f"{sample['case_id']}: 最大連結成分またはH2が一致しません")
    counted = simple_cycle_counts(adj, owner)
    result = {key: sample[key] for key in ("case_id", "L", "target_phi", "seed", "N", "N1")}
    for k in (4, 6, 8):
        inside = counted[cid][k]
        outside = sum(row[k] for key, row in counted.items() if key != cid)
        if k < 8 and (inside != int(sample[f"C{k}_largest"])
                      or outside != int(sample[f"C{k}_outside"])):
            raise ValueError(f"{sample['case_id']}: C{k}の再現値が一致しません")
        result[f"C{k}_largest"], result[f"C{k}_outside"] = inside, outside
    return result


def main():
    import json
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--cycles", type=Path, required=True)
    parser.add_argument("--h2", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--count", type=int, default=12)
    parser.add_argument("--phis", type=float, nargs="+", default=[.38, .42, .48, .60])
    args = parser.parse_args()
    lookup = json.loads(args.h2.read_text(encoding="utf-8"))["rows"]
    with args.cycles.open(encoding="utf-8-sig", newline="") as stream:
        groups = defaultdict(list)
        for row in csv.DictReader(stream):
            if int(row["L"]) == 128:
                groups[float(row["target_phi"])].append(row)
    selected = []
    for phi in args.phis:
        rows = sorted(groups[phi], key=lambda row: row["case_id"])
        if not 1 <= args.count <= len(rows):
            parser.error(f"phi={phi}: 指定した試料数を選べません")
        selected.extend(rows[:args.count])
    results = []
    binary = args.binary.resolve()
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        jobs = [pool.submit(measure, binary, row, lookup[row["case_id"]]) for row in selected]
        for job in jobs:
            results.append(job.result())
            if len(results) == 1 or len(results) % args.count == 0:
                print(f"{len(results)}/{len(jobs)} samples verified", flush=True)
    write_csv(args.output, results)


if __name__ == "__main__":
    main()
