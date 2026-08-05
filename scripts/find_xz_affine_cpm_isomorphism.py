#!/usr/bin/env python3
"""Find and verify a CPM-affine Tanner-graph isomorphism between H_X and H_Z."""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path


def read_cpm(path: Path) -> tuple[str, int, int, list[list[int]], list[list[int]]]:
    tokens = path.read_text(encoding="utf-8").split()
    if not tokens or tokens[0] != "CPM_CSS_V1":
        raise ValueError("bad CPM input")
    name = tokens[1]
    p, ell, jx, jz = map(int, tokens[2:6])
    values = list(map(int, tokens[6:]))
    if len(values) != (jx + jz) * ell:
        raise ValueError("wrong exponent count")
    rows = [values[k : k + ell] for k in range(0, len(values), ell)]
    return name, p, ell, rows[:jx], rows[jx:]


def find_maps(
    p: int, ell: int, ex: list[list[int]], ez: list[list[int]]
) -> list[dict]:
    if len(ex) != len(ez):
        return []
    j = len(ex)
    solutions: list[dict] = []
    for rho in itertools.permutations(range(j)):
        normalized_z = [
            tuple((ez[rho[i]][m] - ez[rho[0]][m]) % p for i in range(1, j))
            for m in range(ell)
        ]
        for alpha in range(1, p):
            normalized_x = [
                tuple(
                    (alpha * (ex[i][column] - ex[0][column])) % p
                    for i in range(1, j)
                )
                for column in range(ell)
            ]
            for reference_z in range(ell):
                gamma = [0] + [
                    (normalized_z[reference_z][i] - normalized_x[0][i]) % p
                    for i in range(j - 1)
                ]
                by_signature: dict[tuple[int, ...], list[int]] = {}
                for column, signature in enumerate(normalized_z):
                    by_signature.setdefault(signature, []).append(column)
                pi: list[int] = []
                used: set[int] = set()
                for signature in normalized_x:
                    wanted = tuple(
                        (signature[i] + gamma[i + 1]) % p for i in range(j - 1)
                    )
                    options = [
                        column
                        for column in by_signature.get(wanted, [])
                        if column not in used
                    ]
                    if not options:
                        break
                    selected = options[0]
                    used.add(selected)
                    pi.append(selected)
                if len(pi) != ell:
                    continue
                beta = [
                    (ez[rho[0]][pi[column]] - alpha * ex[0][column]) % p
                    for column in range(ell)
                ]
                if not all(
                    (
                        ez[rho[row]][pi[column]]
                        - alpha * ex[row][column]
                        - gamma[row]
                        - beta[column]
                    )
                    % p
                    == 0
                    for row in range(j)
                    for column in range(ell)
                ):
                    continue
                solutions.append(
                    {
                        "alpha": alpha,
                        "rho": list(rho),
                        "pi": pi,
                        "gamma": gamma,
                        "beta": beta,
                    }
                )
    return solutions


def verify_lifted_map(
    p: int,
    ell: int,
    ex: list[list[int]],
    ez: list[list[int]],
    mapping: dict,
) -> dict:
    alpha = mapping["alpha"]
    rho = mapping["rho"]
    pi = mapping["pi"]
    gamma = mapping["gamma"]
    beta = mapping["beta"]
    column_map = [0] * (p * ell)
    for fiber in range(p):
        for column in range(ell):
            mapped_fiber = (alpha * fiber - beta[column]) % p
            column_map[ell * fiber + column] = ell * mapped_fiber + pi[column]
    row_map = [0] * (p * len(ex))
    for row in range(len(ex)):
        for fiber in range(p):
            mapped_fiber = (alpha * fiber + gamma[row]) % p
            row_map[p * row + fiber] = p * rho[row] + mapped_fiber
    all_rows_match = True
    for row in range(len(ex)):
        for fiber in range(p):
            source = {
                ell * ((fiber - ex[row][column]) % p) + column
                for column in range(ell)
            }
            mapped = {column_map[q] for q in source}
            target_row = rho[row]
            target_fiber = (alpha * fiber + gamma[row]) % p
            target = {
                ell * ((target_fiber - ez[target_row][column]) % p) + column
                for column in range(ell)
            }
            if mapped != target:
                all_rows_match = False
                break
    hx_rows = {
        frozenset(
            ell * ((fiber - ex[row][column]) % p) + column
            for column in range(ell)
        )
        for row in range(len(ex))
        for fiber in range(p)
    }
    hz_rows = {
        frozenset(
            ell * ((fiber - ez[row][column]) % p) + column
            for column in range(ell)
        )
        for row in range(len(ez))
        for fiber in range(p)
    }

    def image(rows: set[frozenset[int]]) -> set[frozenset[int]]:
        return {frozenset(column_map[q] for q in row) for row in rows}

    column_map_is_permutation = sorted(column_map) == list(range(p * ell))
    column_map_is_involutive = all(
        column_map[column_map[q]] == q for q in range(p * ell)
    )
    hx_to_hz = image(hx_rows) == hz_rows
    hz_to_hx = image(hz_rows) == hx_rows
    return {
        "column_map_is_permutation": column_map_is_permutation,
        "column_map_is_involutive": column_map_is_involutive,
        "row_map_is_permutation": sorted(row_map) == list(range(p * len(ex))),
        "all_HX_rows_map_to_HZ": all_rows_match and hx_to_hz,
        "all_HZ_rows_map_to_HX": hz_to_hx,
        "preserves_hamming_weight": column_map_is_permutation,
        "proves_dX_equals_dZ": (
            column_map_is_permutation
            and column_map_is_involutive
            and hx_to_hz
            and hz_to_hx
        ),
        "column_map": column_map,
        "row_map": row_map,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    name, p, ell, ex, ez = read_cpm(args.input)
    maps = find_maps(p, ell, ex, ez)
    verified = [verify_lifted_map(p, ell, ex, ez, mapping) for mapping in maps]
    result = {
        "schema": "cpm-css-xz-affine-isomorphism-v1",
        "instance": name,
        "P": p,
        "L": ell,
        "J": len(ex),
        "map_count": len(maps),
        "maps": [
            {"parameters": mapping, "verified": audit}
        for mapping, audit in zip(maps, verified)
        ],
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"instance": name, "map_count": len(maps)}, indent=2))


if __name__ == "__main__":
    main()
