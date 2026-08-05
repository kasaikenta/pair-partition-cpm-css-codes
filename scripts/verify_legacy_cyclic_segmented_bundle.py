#!/usr/bin/env python3
"""Audit a legacy cyclic segmented CSS lower-bound certificate bundle."""

from __future__ import annotations

import argparse
import hashlib
import json
import re
from pathlib import Path


SHARD_NAME = re.compile(
    r"(?P<side>[XZ])_root(?P<root>\d+)_shard"
    r"(?P<shard>\d+)-of-(?P<count>\d+)\.json$"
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


def row_word(row: list[int]) -> int:
    word = 0
    for column in row:
        word ^= 1 << column
    return word


def gf2_basis(rows: list[list[int]]) -> dict[int, int]:
    basis: dict[int, int] = {}
    for row in rows:
        value = row_word(row)
        while value:
            pivot = value.bit_length() - 1
            if pivot in basis:
                value ^= basis[pivot]
            else:
                basis[pivot] = value
                break
    return basis


def in_span(support: list[int], basis: dict[int, int]) -> bool:
    value = row_word(support)
    while value:
        pivot = value.bit_length() - 1
        if pivot not in basis:
            return False
        value ^= basis[pivot]
    return True


def read_cpm(path: Path):
    tokens = path.read_text(encoding="utf-8").split()
    if not tokens or tokens[0] != "CPM_CSS_V1":
        raise AssertionError("bad CPM magic")
    name = tokens[1]
    p, ell, jx, jz = map(int, tokens[2:6])
    values = list(map(int, tokens[6:]))
    assert len(values) == (jx + jz) * ell
    rows = [values[offset:offset + ell]
            for offset in range(0, len(values), ell)]
    return name, p, ell, rows[:jx], rows[jx:]


def lifted_rows(exponents: list[list[int]], p: int, ell: int) -> list[list[int]]:
    rows = [[] for _ in range(len(exponents) * p)]
    for lift in range(p):
        for slot in range(ell):
            column = lift * ell + slot
            for family, exponent_row in enumerate(exponents):
                check = family * p + (lift + exponent_row[slot]) % p
                rows[check].append(column)
    return rows


def family_partition_audit(rows: list[list[int]], p: int, n: int) -> bool:
    for family in range(len(rows) // p):
        counts = [0] * n
        for row in rows[family * p:(family + 1) * p]:
            for column in row:
                counts[column] += 1
        if any(count != 1 for count in counts):
            return False
    return True


def syndrome_zero(rows: list[list[int]], support: list[int]) -> bool:
    support_set = set(support)
    return all(sum(column in support_set for column in row) % 2 == 0
               for row in rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--array", type=Path, required=True)
    parser.add_argument("--fixed-cpm", type=Path, required=True)
    parser.add_argument("--hx-rows", type=Path, required=True)
    parser.add_argument("--hz-rows", type=Path, required=True)
    parser.add_argument("--shards", type=Path, required=True)
    parser.add_argument("--witness", type=Path, required=True)
    parser.add_argument("--aggregate", type=Path, required=True)
    parser.add_argument("--expected-distance", type=int, required=True)
    parser.add_argument("--branch-shards", type=int, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--retry-output", type=Path, required=True)
    args = parser.parse_args()

    source = json.loads(args.array.read_text(encoding="utf-8"))
    array_hash = sha256(args.array)
    p, ell = int(source["p"]), int(source["r"])
    ex, ez = source["E_X"], source["E_Z"]
    name, cpm_p, cpm_ell, cpm_ex, cpm_ez = read_cpm(args.fixed_cpm)
    assert (cpm_p, cpm_ell, cpm_ex, cpm_ez) == (p, ell, ex, ez)
    n = p * ell
    hx, hz = lifted_rows(ex, p, ell), lifted_rows(ez, p, ell)
    saved_hx = json.loads(args.hx_rows.read_text(encoding="utf-8"))
    saved_hz = json.loads(args.hz_rows.read_text(encoding="utf-8"))
    assert saved_hx == hx and saved_hz == hz
    assert all(len(row) == ell for row in hx + hz)
    assert family_partition_audit(hx, p, n)
    assert family_partition_audit(hz, p, n)
    hx_words = [row_word(row) for row in hx]
    hz_words = [row_word(row) for row in hz]
    assert all((left & right).bit_count() % 2 == 0
               for left in hx_words for right in hz_words)
    rank_hx, rank_hz = len(gf2_basis(hx)), len(gf2_basis(hz))

    witness = json.loads(args.witness.read_text(encoding="utf-8"))
    assert witness["candidate_sha256"] == array_hash
    item = witness["witness"]
    side = item["logical_side"]
    support = list(map(int, item["support"]))
    assert side in {"X", "Z"}
    assert support == sorted(set(support))
    assert len(support) == int(item["weight"]) == args.expected_distance
    checks, boundary = (hz, hx) if side == "X" else (hx, hz)
    assert syndrome_zero(checks, support)
    assert not in_span(support, gf2_basis(boundary))

    expected = {
        (side_name, root, shard)
        for side_name in ("X", "Z")
        for root in range(ell)
        for shard in range(args.branch_shards)
    }
    observed: set[tuple[str, int, int]] = set()
    shard_hashes = []
    failures = []
    for path in sorted(args.shards.glob("*.json")):
        match = SHARD_NAME.fullmatch(path.name)
        if match is None:
            continue
        try:
            payload = json.loads(path.read_text(encoding="utf-8"))
            metadata, result = payload["metadata"], payload["result"]
            coordinate = (
                metadata["side"],
                int(metadata["root_slot"]),
                int(metadata["branch_shard"]),
            )
            assert coordinate == (
                match.group("side"), int(match.group("root")),
                int(match.group("shard")),
            )
            assert int(match.group("count")) == args.branch_shards
            assert coordinate in expected and coordinate not in observed
            assert metadata["candidate_sha256"] == array_hash
            assert int(metadata["max_weight"]) == args.expected_distance - 2
            assert int(metadata["branch_shards"]) == args.branch_shards
            assert int(result["branch_shard_count"]) == args.branch_shards
            assert int(result["branch_shard_index"]) == coordinate[2]
            assert result["complete"] is True
            assert result["reject"] is False
            assert result["incomplete_reason"] is None
            assert result["minimum_slot_owner"] is True
            assert result["root_slots_completed"] == [coordinate[1]]
            assert not result.get("pending_assignments", [])
            observed.add(coordinate)
            shard_hashes.append({
                "file": path.name,
                "sha256": sha256(path),
                "coordinate": list(coordinate),
            })
        except Exception as error:
            failures.append({"file": str(path), "error": str(error)})

    missing = sorted(expected - observed)
    aggregate = json.loads(args.aggregate.read_text(encoding="utf-8"))
    assert aggregate["candidate_sha256"] == array_hash
    assert aggregate["complete"] is True and aggregate["reject"] is False
    assert int(aggregate["max_weight_searched"]) == args.expected_distance - 2
    for side_name in ("X", "Z"):
        side_result = aggregate["sides"][side_name]
        assert side_result["complete"] is True
        assert side_result["reject"] is False
        assert side_result["pending_assignments"] == []
        assert side_result["completed_root_slots"] == list(range(ell))

    # Complete exclusion through d-2 plus the independently checked family
    # partition proves that all kernel vectors have even weight, excluding d-1.
    passed = not failures and not missing and observed == expected
    retry = {
        "schema": "legacy-cyclic-segmented-retry-manifest-v1",
        "fixed_input_sha256": sha256(args.fixed_cpm),
        "array_sha256": array_hash,
        "expected_shards": len(expected),
        "verified_shards": len(observed),
        "missing_coordinates": [list(item) for item in missing],
        "failed_shards": failures,
        "retry_scope": [list(item) for item in missing],
        "complete": passed,
    }
    atomic_json(args.retry_output, retry)
    report = {
        "schema": "legacy-cyclic-segmented-bundle-verification-v1",
        "verification_passed": passed,
        "instance": name,
        "code": [n, n - rank_hx - rank_hz, args.expected_distance],
        "fixed_input": str(args.fixed_cpm),
        "fixed_input_sha256": sha256(args.fixed_cpm),
        "array": str(args.array),
        "array_sha256": array_hash,
        "expanded_matrix_sha256": {
            "HX": sha256(args.hx_rows),
            "HZ": sha256(args.hz_rows),
        },
        "ranks": {"HX": rank_hx, "HZ": rank_hz},
        "css_orthogonality": True,
        "both_sides_family_partition_all_columns": True,
        "all_kernel_vectors_even_weight": True,
        "lower_bound": {
            "both_sides_complete_exclusion_through": args.expected_distance - 2,
            "odd_next_weight_excluded_by_even_kernel": args.expected_distance - 1,
            "certified_distance_at_least": args.expected_distance,
            "expected_shards": len(expected),
            "verified_shards": len(observed),
            "missing_coordinates": [list(item) for item in missing],
            "failed_shards": failures,
        },
        "upper_bound": {
            "side": side,
            "weight": len(support),
            "zero_syndrome": True,
            "outside_stabilizer_row_space": True,
            "witness_sha256": sha256(args.witness),
        },
        "aggregate_sha256": sha256(args.aggregate),
        "retry_manifest": str(args.retry_output),
        "retry_manifest_sha256": sha256(args.retry_output),
        "shards": shard_hashes,
    }
    atomic_json(args.output, report)
    if not passed:
        raise SystemExit("legacy segmented bundle verification failed")
    print(json.dumps({
        "verification_passed": True,
        "code": report["code"],
        "verified_shards": len(observed),
        "output": str(args.output),
    }))


if __name__ == "__main__":
    main()
