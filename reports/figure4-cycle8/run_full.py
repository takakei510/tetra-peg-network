"""L=128の図4を既存seedから再計算し、試料単位で再開できるようにする。"""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
from hashlib import sha256
import io
import json
from pathlib import Path
import sys
from zipfile import ZipFile

REPORT = Path(__file__).resolve().parent
ENGINE = REPORT.parents[1] / "scripts" / "analysis"
sys.path.insert(0, str(ENGINE))

from count_cycle8 import measure
from plot_cycle_density import aggregate, draw, setup_font


def atomic_json(path, obj):
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(obj), encoding="utf-8")
    temporary.replace(path)


def write_csv(path, rows):
    temporary = path.with_suffix(".tmp")
    with temporary.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


def measure_one(job):
    binary, row, h2, checkpoint = job
    result = measure(binary, row, h2)
    atomic_json(checkpoint, result)
    return result


def read_inputs(bundle_path):
    with ZipFile(bundle_path) as bundle:
        original = bundle.read("data/cycle46_L128.csv")
        h2_raw = bundle.read("data/h2_L128.json")
    cycles = list(csv.DictReader(io.StringIO(original.decode("utf-8-sig"))))
    h2 = json.loads(h2_raw)["rows"]
    groups = defaultdict(list)
    for row in cycles:
        key, phi = row["case_id"], round(float(row["target_phi"]) * 100)
        if int(row["L"]) != 128 or any(
                int(h2[key][field]) != int(row[field]) for field in ("L", "seed", "N", "N1")):
            raise ValueError(f"{key}: L=128のC4/C6とH2の試料が一致しません")
        groups[phi].append(row)
    keys = {row["case_id"] for row in cycles}
    if (groups.keys() != set(range(10, 71)) or keys != h2.keys() or len(keys) != 6100
            or any(len(v) != 100 or len({r["seed"] for r in v}) != 100 for v in groups.values())):
        raise ValueError("各走査条件で異なる100試料を含む計6100試料が必要です")
    identity = {name: sha256(raw).hexdigest() for name, raw in
                (("cycles", original), ("H2", h2_raw))}
    return groups, h2, identity


def run(args):
    groups, h2, identity = read_inputs(args.bundle)
    binary = args.binary.resolve()
    identity["binary"] = sha256(binary.read_bytes()).hexdigest()
    for code in (REPORT / "count_cycle8.py", ENGINE / "analyze_cycles_46.py"):
        identity[code.name] = sha256(code.read_bytes()).hexdigest()
    args.output.mkdir(parents=True, exist_ok=True)
    metadata = args.output / "inputs.json"
    checkpoints = args.output / "samples"
    if metadata.exists():
        if json.loads(metadata.read_text(encoding="utf-8")) != identity:
            raise ValueError("入力または計数コードが異なります。新しい出力先を指定してください")
    else:
        atomic_json(metadata, identity)
    checkpoints.mkdir(exist_ok=True)
    selected = [row for phi in (args.phi_index or sorted(groups))
                for row in sorted(groups[phi], key=lambda row: row["case_id"])[:args.samples]]
    results, tasks = {}, []
    for row in selected:
        key = row["case_id"]
        checkpoint = checkpoints / f"{key}.json"
        if checkpoint.exists():
            saved = json.loads(checkpoint.read_text(encoding="utf-8"))
            if any(str(saved[field]) != str(row[field]) for field in ("case_id", "seed", "N", "N1")):
                raise ValueError(f"{key}: 再開データの試料が一致しません")
            results[key] = saved
        else:
            tasks.append((binary, row, h2[key], checkpoint))
    print(f"Verified samples: {len(results)}/{len(selected)}. Workers: {args.workers}", flush=True)
    if tasks:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            batch_size = args.workers * 4
            for start in range(0, len(tasks), batch_size):
                for row in pool.map(measure_one, tasks[start:start + batch_size]):
                    results[row["case_id"]] = row
                print(f"Verified samples: {len(results)}/{len(selected)}", flush=True)
    label = "full" if len(selected) == 6100 else "preview"
    measured = [results[sample["case_id"]] for sample in selected]
    write_csv(args.output / f"c8_samples_{label}.csv", measured)
    summary = aggregate([row for rows in groups.values() for row in rows], h2, measured)
    write_csv(args.output / f"figure4_cycle_density_{label}.csv", summary)
    setup_font(None)
    destination = args.output / label
    destination.mkdir(exist_ok=True)
    draw(summary, destination)
    print(f"Completed {label}. Results: {args.output.resolve()}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bundle", type=Path, required=True)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--samples", type=int, default=100, choices=range(2, 101), metavar="2-100")
    parser.add_argument("--phi-index", type=int, nargs="+", help="走査条件を0.01単位の整数で選択")
    args = parser.parse_args()
    if args.workers < 1 or (args.phi_index and
            (len(set(args.phi_index)) != len(args.phi_index) or
             any(value not in range(10, 71) for value in args.phi_index))):
        parser.error("workersは正の整数、phi-indexは重複なしの10〜70を指定してください")
    run(args)


if __name__ == "__main__":
    main()
