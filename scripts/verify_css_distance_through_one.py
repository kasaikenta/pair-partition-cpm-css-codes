#!/usr/bin/env python3
"""Exhaustively certify that a fixed CSS input has no weight-one logical."""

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


def atomic_json(path: Path, payload: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    temporary.replace(path)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--expected-k", type=int, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    name, p, ell, ex, ez = read_instance(args.input)
    n = p * ell
    hx = row_bits(lifted_rows(ex, p, ell))
    hz = row_bits(lifted_rows(ez, p, ell))
    hx_basis = gf2_basis(hx)
    hz_basis = gf2_basis(hz)
    rank_hx, rank_hz = len(hx_basis), len(hz_basis)
    k = n - rank_hx - rank_hz
    if k != args.expected_k:
        raise SystemExit(f"dimension mismatch: computed {k}, expected {args.expected_k}")
    if any(popcount(left & right) % 2 for left in hx for right in hz):
        raise SystemExit("fixed input is not CSS-orthogonal")

    sides = {}
    failures = []
    for side, checks, stabilizer_basis in (
        ("X", hz, hx_basis),
        ("Z", hx, hz_basis),
    ):
        zero_syndrome = []
        logical = []
        for coordinate in range(n):
            vector = 1 << coordinate
            if all(popcount(vector & row) % 2 == 0 for row in checks):
                zero_syndrome.append(coordinate)
                if not in_span(vector, stabilizer_basis):
                    logical.append(coordinate)
        if logical:
            failures.append({"side": side, "logical_weight_one": logical})
        sides[side] = {
            "tested_unit_vectors": n,
            "zero_syndrome_unit_coordinates": zero_syndrome,
            "logical_weight_one_coordinates": logical,
            "certified_exclusion_through_weight": 1 if not logical else 0,
        }

    report = {
        "schema": "css-distance-through-one-exhaustive-certificate-v1",
        "verification_passed": not failures,
        "input": str(args.input),
        "input_sha256": sha256(args.input),
        "instance": name,
        "n": n,
        "k": k,
        "P": p,
        "base_columns": ell,
        "rank_HX": rank_hx,
        "rank_HZ": rank_hz,
        "css_orthogonality": True,
        "sides": sides,
        "failures": failures,
    }
    atomic_json(args.output, report)
    if failures:
        raise SystemExit("weight-one logical found")
    print(json.dumps({
        "verification_passed": True,
        "instance": name,
        "n": n,
        "k": k,
        "output": str(args.output),
    }))


if __name__ == "__main__":
    main()
