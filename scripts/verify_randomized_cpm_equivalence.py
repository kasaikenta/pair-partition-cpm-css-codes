#!/usr/bin/env python3
"""Verify a randomized CPM representative and map source logical supports."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_cpm(path: Path):
    tokens = path.read_text(encoding="utf-8").split()
    if not tokens or tokens[0] != "CPM_CSS_V1":
        raise ValueError("bad CPM input")
    name = tokens[1]
    p, ell, jx, jz = map(int, tokens[2:6])
    values = list(map(int, tokens[6:]))
    if len(values) != (jx + jz) * ell:
        raise ValueError("wrong CPM exponent count")
    rows = [values[k:k + ell] for k in range(0, len(values), ell)]
    return name, p, ell, rows[:jx], rows[jx:]


def write_cpm(path: Path, name: str, p: int, ell: int, ex, ez) -> None:
    lines = ["CPM_CSS_V1", f"{name} {p} {ell} {len(ex)} {len(ez)}"]
    lines.extend(" ".join(map(str, row)) for row in ex + ez)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def lifted_rows(exponents, p: int, ell: int):
    return {
        frozenset(
            ell * ((fiber - exponent) % p) + column
            for column, exponent in enumerate(base_row)
        )
        for base_row in exponents
        for fiber in range(p)
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--construction", required=True, type=Path)
    parser.add_argument("--source-vectors", required=True, type=Path)
    parser.add_argument(
        "--source-support-order",
        choices=("cpm-fiber-major", "slot-major"),
        default="cpm-fiber-major",
    )
    parser.add_argument("--source-cpm-output", required=True, type=Path)
    parser.add_argument("--mapped-vectors-output", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    name, p, ell, ex, ez = read_cpm(args.input)
    construction = json.loads(args.construction.read_text(encoding="utf-8"))
    shifts = construction["random_row_and_column_shifts"]
    alpha = list(map(int, shifts["alpha"]))
    beta = list(map(int, shifts["beta"]))
    tau = list(map(int, shifts["tau"]))
    if construction.get("instance") != name:
        raise SystemExit("construction/fixed-input instance mismatch")
    if construction.get("E") != ex or construction.get("D") != ez:
        raise SystemExit("construction/fixed-input exponent mismatch")
    if len(tau) != ell or len(alpha) != len(ex) or len(beta) != len(ez):
        raise SystemExit("random-shift dimensions are inconsistent")

    source_ex = [
        [(value - alpha[row] - tau[column]) % p
         for column, value in enumerate(ex[row])]
        for row in range(len(ex))
    ]
    source_ez = [
        [(value - beta[row] - tau[column]) % p
         for column, value in enumerate(ez[row])]
        for row in range(len(ez))
    ]
    source_name = construction["source_instance"]
    write_cpm(args.source_cpm_output, source_name, p, ell, source_ex, source_ez)

    column_map = [0] * (p * ell)
    for fiber in range(p):
        for column in range(ell):
            source_q = ell * fiber + column
            target_fiber = (fiber - tau[column]) % p
            column_map[source_q] = ell * target_fiber + column
    is_permutation = sorted(column_map) == list(range(p * ell))
    source_hx = lifted_rows(source_ex, p, ell)
    source_hz = lifted_rows(source_ez, p, ell)
    target_hx = lifted_rows(ex, p, ell)
    target_hz = lifted_rows(ez, p, ell)

    def image(rows):
        return {frozenset(column_map[q] for q in row) for row in rows}

    hx_matches = image(source_hx) == target_hx
    hz_matches = image(source_hz) == target_hz
    if not (is_permutation and hx_matches and hz_matches):
        raise SystemExit("randomized representative equivalence check failed")

    source_vectors = json.loads(args.source_vectors.read_text(encoding="utf-8"))
    mapped = []
    for vector in source_vectors["vectors"]:
        recorded_support = vector["support"]
        support = (
            sorted(ell * (q % p) + (q // p) for q in recorded_support)
            if args.source_support_order == "slot-major"
            else recorded_support
        )
        mapped.append({
            **vector,
            "support": sorted(column_map[q] for q in support),
            "recorded_source_support": recorded_support,
            "source_support_in_cpm_fiber_major_order": support,
        })
    args.mapped_vectors_output.parent.mkdir(parents=True, exist_ok=True)
    args.mapped_vectors_output.write_text(json.dumps({
        "schema": "normalized-css-logical-vectors-v1",
        "vectors": mapped,
    }, indent=2) + "\n", encoding="utf-8")

    report = {
        "schema": "randomized-cpm-equivalence-verification-v1",
        "verification_passed": True,
        "fixed_input": str(args.input),
        "fixed_input_sha256": sha256(args.input),
        "construction": str(args.construction),
        "construction_sha256": sha256(args.construction),
        "source_cpm": str(args.source_cpm_output),
        "source_cpm_sha256": sha256(args.source_cpm_output),
        "column_map_is_permutation": is_permutation,
        "source_HX_rows_map_exactly_to_fixed_HX_rows": hx_matches,
        "source_HZ_rows_map_exactly_to_fixed_HZ_rows": hz_matches,
        "preserves_hamming_weight_and_both_css_quotients": True,
        "source_support_order": args.source_support_order,
        "mapped_vectors": str(args.mapped_vectors_output),
        "mapped_vectors_sha256": sha256(args.mapped_vectors_output),
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "verification_passed": True,
        "source_cpm_sha256": report["source_cpm_sha256"],
        "mapped_vector_count": len(mapped),
        "output": str(args.output),
    }))


if __name__ == "__main__":
    main()
