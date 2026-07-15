#!/usr/bin/env python3
"""Run cpm_distance by QC root shards and aggregate the certificate."""
from __future__ import annotations

import argparse
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
DISTANCE_BIN = ROOT / "software" / "cpm_distance" / "cpm_distance"


def read_cpm_header(path: Path):
    lines = path.read_text(encoding="utf-8").splitlines()
    if lines[0].strip() != "CPM_CSS_V1":
        raise ValueError("expected CPM_CSS_V1 input")
    _name, p, l, jx, jz = lines[1].split()
    return {"P": int(p), "L": int(l), "Jx": int(jx), "Jz": int(jz)}


def load_json(path: Path):
    with path.open("r", encoding="utf-8") as f:
        return json.load(f)


def run_root(args, root: int):
    out = args.out_dir / "roots" / f"{args.side}_w{args.max_weight}_r{root:03d}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    cmd = [
        str(DISTANCE_BIN),
        "--input",
        str(args.input),
        "--mode",
        args.mode,
        "--side",
        args.side,
        "--max-weight",
        str(args.max_weight),
        "--root-start",
        str(root),
        "--root-end",
        str(root + 1),
        "--threads",
        str(args.threads_per_root),
        "--output",
        str(out),
    ]
    if args.no_qc_reduce:
        cmd.append("--no-qc-reduce")
    try:
        subprocess.run(cmd, check=True, timeout=args.timeout_per_root, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        data = load_json(out)
        return {"root": root, "path": str(out), "timeout": False, **data}
    except subprocess.TimeoutExpired:
        return {"root": root, "path": str(out), "timeout": True, "complete": False, "found": False}


def aggregate(args, results, root_count: int):
    results = sorted(results, key=lambda item: item["root"])
    found_items = [item for item in results if item.get("found")]
    timeouts = [item["root"] for item in results if item.get("timeout")]
    complete_roots = [
        item["root"]
        for item in results
        if item.get("complete") and not item.get("found") and not item.get("timeout")
    ]
    witness = None
    if found_items:
        first = min(found_items, key=lambda item: (item.get("witness") or {}).get("weight", 10**9))
        witness = first.get("witness")
    complete = (
        not found_items
        and not timeouts
        and sorted(complete_roots) == list(range(args.root_start, args.root_end or root_count))
    )
    return {
        "input": str(args.input),
        "mode": args.mode,
        "side": args.side,
        "max_weight": args.max_weight,
        "root_start": args.root_start,
        "root_end": args.root_end or root_count,
        "jobs": args.jobs,
        "threads_per_root": args.threads_per_root,
        "complete": complete,
        "found": bool(found_items),
        "completed_roots": complete_roots,
        "timeout_roots": timeouts,
        "witness": witness,
        "root_reports": [
            {
                "root": item["root"],
                "path": item["path"],
                "complete": item.get("complete"),
                "found": item.get("found"),
                "timeout": item.get("timeout", False),
                "witness_weight": (item.get("witness") or {}).get("weight"),
            }
            for item in results
        ],
    }


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--mode", choices=("css", "classical"), default="css")
    parser.add_argument("--side", choices=("X", "Z"), required=True)
    parser.add_argument("--max-weight", type=int, required=True)
    parser.add_argument("--root-start", type=int, default=0)
    parser.add_argument("--root-end", type=int)
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--threads-per-root", type=int, default=1)
    parser.add_argument("--timeout-per-root", type=int, default=1800)
    parser.add_argument("--no-qc-reduce", action="store_true")
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    return parser.parse_args()


def main():
    args = parse_args()
    header = read_cpm_header(args.input)
    root_count = header["L"] if not args.no_qc_reduce else header["P"] * header["L"]
    end = args.root_end or root_count
    roots = list(range(args.root_start, end))
    args.out_dir.mkdir(parents=True, exist_ok=True)
    results = []
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures = {pool.submit(run_root, args, root): root for root in roots}
        for future in as_completed(futures):
            item = future.result()
            results.append(item)
            print(
                json.dumps(
                    {
                        "root": item["root"],
                        "complete": item.get("complete"),
                        "found": item.get("found"),
                        "timeout": item.get("timeout", False),
                        "witness_weight": (item.get("witness") or {}).get("weight"),
                    }
                ),
                flush=True,
            )
    summary = aggregate(args, results, root_count)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"complete": summary["complete"], "found": summary["found"], "output": str(args.output)}))


if __name__ == "__main__":
    main()
