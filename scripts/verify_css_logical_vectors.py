#!/usr/bin/env python3
"""Independently verify normalized CSS logical vectors for a fixed CPM input."""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "software/cpm_distance"))
from verify_certificate import (  # noqa: E402
    gf2_basis,
    in_span,
    lifted_rows,
    popcount,
    read_instance,
    row_bits,
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def atomic_json(path: Path, data: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    temporary.replace(path)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--vectors", required=True, type=Path)
    parser.add_argument("--expected-weight", required=True, type=int)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    if args.input.suffix.lower() == ".npz":
        try:
            import numpy as np
        except ImportError as error:
            raise SystemExit("NumPy is required to verify an NPZ fixed input") from error
        with np.load(args.input, allow_pickle=False) as source_npz:
            hx = source_npz["Hx"]
            hz = source_npz["Hz"]
            if hx.ndim != 2 or hz.ndim != 2 or hx.shape[1] != hz.shape[1]:
                raise SystemExit("NPZ Hx/Hz arrays have incompatible shapes")
            if not np.all((hx == 0) | (hx == 1)) or not np.all((hz == 0) | (hz == 1)):
                raise SystemExit("NPZ Hx/Hz arrays are not binary")
            n = int(hx.shape[1])
            hx_bits = [
                sum(1 << int(q) for q in np.flatnonzero(row)) for row in hx
            ]
            hz_bits = [
                sum(1 << int(q) for q in np.flatnonzero(row)) for row in hz
            ]
        name = args.input.stem
    else:
        name, p, ell, ex, ez = read_instance(args.input)
        n = p * ell
        hx_bits = row_bits(lifted_rows(ex, p, ell))
        hz_bits = row_bits(lifted_rows(ez, p, ell))
    hx_basis = gf2_basis(hx_bits)
    hz_basis = gf2_basis(hz_bits)
    source = json.loads(args.vectors.read_text(encoding="utf-8"))
    vectors = source.get("vectors")
    if not isinstance(vectors, list) or not vectors:
        raise SystemExit("normalized vector list is empty or malformed")

    results = []
    failures = []
    for index, item in enumerate(vectors):
        try:
            side = item["side"]
            support = item["support"]
            if side not in {"X", "Z"}:
                raise ValueError("side must be X or Z")
            if not isinstance(support, list) or support != sorted(set(support)):
                raise ValueError("support is not a sorted unique list")
            if any(not isinstance(q, int) or not 0 <= q < n for q in support):
                raise ValueError("support coordinate outside the fixed input")
            if len(support) != args.expected_weight:
                raise ValueError(
                    f"weight {len(support)} does not equal {args.expected_weight}"
                )
            vector = sum(1 << q for q in support)
            checks = hz_bits if side == "X" else hx_bits
            stabilizer_basis = hx_basis if side == "X" else hz_basis
            nonzero_rows = [
                row for row, check in enumerate(checks)
                if popcount(vector & check) % 2
            ]
            outside = not in_span(vector, stabilizer_basis)
            if nonzero_rows:
                raise ValueError(f"nonzero syndrome rows: {nonzero_rows[:16]}")
            if not outside:
                raise ValueError("vector lies in the opposite stabilizer row space")
            results.append({
                "index": index,
                "side": side,
                "weight": len(support),
                "zero_syndrome": True,
                "outside_opposite_stabilizer_row_space": True,
            })
        except Exception as error:
            failures.append({"index": index, "error": str(error)})

    passed = len(results) == len(vectors) and not failures
    report = {
        "schema": "css-logical-vector-verification-v1",
        "verification_passed": passed,
        "input": str(args.input),
        "input_sha256": sha256(args.input),
        "instance": name,
        "n": n,
        "vectors": str(args.vectors),
        "vectors_sha256": sha256(args.vectors),
        "expected_weight": args.expected_weight,
        "verified": results,
        "failures": failures,
    }
    atomic_json(args.output, report)
    if not passed:
        raise SystemExit("logical-vector verification failed")
    print(json.dumps({
        "verification_passed": True,
        "verified_count": len(results),
        "sides": sorted({item["side"] for item in results}),
        "output": str(args.output),
    }))


if __name__ == "__main__":
    main()
