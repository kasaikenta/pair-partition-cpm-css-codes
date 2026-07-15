#!/usr/bin/env python3
"""Expand bundled CPM CSS inputs into binary sparse matrices and audit CSS orthogonality."""
from __future__ import annotations

import argparse
import json
from collections import Counter
from pathlib import Path


def read_cpm(path: Path):
    tok = path.read_text(encoding="utf-8").split()
    if not tok or tok[0] != "CPM_CSS_V1":
        raise ValueError(f"{path}: bad CPM magic")
    name = tok[1]
    p, ell, jx, jz = map(int, tok[2:6])
    vals = list(map(int, tok[6:]))
    need = (jx + jz) * ell
    if len(vals) != need:
        raise ValueError(f"{path}: expected {need} exponents, got {len(vals)}")
    rows = [vals[i : i + ell] for i in range(0, need, ell)]
    return name, p, ell, rows[:jx], rows[jx:]


def lifted_sparse_rows(exponents: list[list[int]], p: int, ell: int) -> list[list[int]]:
    rows: list[list[int]] = []
    for base_row in exponents:
        for a in range(p):
            rows.append([ell * ((a - e) % p) + t for t, e in enumerate(base_row)])
    return rows


def sparse_to_bits(rows: list[list[int]]) -> list[int]:
    out: list[int] = []
    for row in rows:
        word = 0
        for q in row:
            word ^= 1 << q
        out.append(word)
    return out


def gf2_rank(rows: list[int]) -> int:
    basis: dict[int, int] = {}
    for row in rows:
        x = row
        while x:
            pivot = x.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = x
                break
            x ^= basis[pivot]
    return len(basis)


def col_weight_hist(rows: list[list[int]], n: int) -> dict[int, int]:
    weights = [0] * n
    for row in rows:
        for q in row:
            weights[q] += 1
    return dict(sorted(Counter(weights).items()))


def row_weight_hist(rows: list[list[int]]) -> dict[int, int]:
    return dict(sorted(Counter(len(row) for row in rows).items()))


def pair_dot_audit(hx: list[list[int]], hz: list[list[int]]) -> dict:
    hz_bits = sparse_to_bits(hz)
    overlap_hist: Counter[int] = Counter()
    odd_pairs: list[dict[str, int]] = []
    max_overlap = 0
    for i, xb in enumerate(sparse_to_bits(hx)):
        for j, zb in enumerate(hz_bits):
            overlap = (xb & zb).bit_count()
            overlap_hist[overlap] += 1
            max_overlap = max(max_overlap, overlap)
            if overlap % 2:
                odd_pairs.append({"hx_row": i, "hz_row": j, "overlap": overlap})
                if len(odd_pairs) >= 20:
                    break
        if len(odd_pairs) >= 20:
            break
    return {
        "orthogonal": not odd_pairs,
        "odd_pair_count_reported": len(odd_pairs),
        "first_odd_pairs": odd_pairs,
        "overlap_histogram": dict(sorted(overlap_hist.items())),
        "max_overlap": max_overlap,
    }


def base_pair_dot_audit(ex: list[list[int]], ez: list[list[int]], p: int, ell: int) -> dict:
    hist: Counter[int] = Counter()
    bad: list[dict[str, int]] = []
    for i, erow in enumerate(ex):
        for j, zrow in enumerate(ez):
            diffs = Counter((zrow[t] - erow[t]) % p for t in range(ell))
            for shift, multiplicity in diffs.items():
                hist[multiplicity] += 1
                if multiplicity % 2:
                    bad.append(
                        {
                            "x_base_row": i,
                            "z_base_row": j,
                            "relative_shift": shift,
                            "multiplicity": multiplicity,
                        }
                    )
    return {
        "all_relative_shift_multiplicities_even": not bad,
        "bad_relative_shift_count": len(bad),
        "first_bad_relative_shifts": bad[:20],
        "multiplicity_histogram": dict(sorted(hist.items())),
    }


def write_matrix_market(path: Path, rows: list[list[int]], ncols: int) -> None:
    entries = sum(len(row) for row in rows)
    lines = [
        "%%MatrixMarket matrix coordinate integer general",
        f"{len(rows)} {ncols} {entries}",
    ]
    for i, row in enumerate(rows, start=1):
        for j in row:
            lines.append(f"{i} {j + 1} 1")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def process(path: Path, out_dir: Path) -> dict:
    name, p, ell, ex, ez = read_cpm(path)
    n = p * ell
    hx = lifted_sparse_rows(ex, p, ell)
    hz = lifted_sparse_rows(ez, p, ell)
    hx_bits = sparse_to_bits(hx)
    hz_bits = sparse_to_bits(hz)
    rank_hx = gf2_rank(hx_bits)
    rank_hz = gf2_rank(hz_bits)
    instance_dir = out_dir / name
    instance_dir.mkdir(parents=True, exist_ok=True)

    (instance_dir / "exponents.json").write_text(
        json.dumps({"P": p, "L": ell, "E": ex, "D": ez}, indent=2),
        encoding="utf-8",
    )
    (instance_dir / "Hx_rows.json").write_text(json.dumps(hx, indent=2), encoding="utf-8")
    (instance_dir / "Hz_rows.json").write_text(json.dumps(hz, indent=2), encoding="utf-8")
    write_matrix_market(instance_dir / "Hx.mtx", hx, n)
    write_matrix_market(instance_dir / "Hz.mtx", hz, n)

    dot_audit = pair_dot_audit(hx, hz)
    result = {
        "instance": name,
        "source_cpm": str(path),
        "matrix_files": {
            "Hx_rows_json": str(instance_dir / "Hx_rows.json"),
            "Hz_rows_json": str(instance_dir / "Hz_rows.json"),
            "Hx_matrix_market": str(instance_dir / "Hx.mtx"),
            "Hz_matrix_market": str(instance_dir / "Hz.mtx"),
        },
        "parameters": {
            "P": p,
            "L": ell,
            "Jx": len(ex),
            "Jz": len(ez),
            "n": n,
            "Hx_shape": [len(hx), n],
            "Hz_shape": [len(hz), n],
            "rank_Hx": rank_hx,
            "rank_Hz": rank_hz,
            "k": n - rank_hx - rank_hz,
        },
        "matrix_checks": {
            "Hx_row_weight_histogram": row_weight_hist(hx),
            "Hz_row_weight_histogram": row_weight_hist(hz),
            "Hx_column_weight_histogram": col_weight_hist(hx, n),
            "Hz_column_weight_histogram": col_weight_hist(hz, n),
            "HxHzT": dot_audit,
        },
        "base_shift_check": base_pair_dot_audit(ex, ez, p, ell),
    }
    (instance_dir / "orthogonality_audit.json").write_text(
        json.dumps(result, indent=2), encoding="utf-8"
    )
    return result


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("inputs", nargs="+", type=Path)
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    results = [process(path, args.out_dir) for path in args.inputs]
    summary = [
        {
            "instance": item["instance"],
            **item["parameters"],
            "orthogonal": item["matrix_checks"]["HxHzT"]["orthogonal"],
            "overlap_histogram": item["matrix_checks"]["HxHzT"]["overlap_histogram"],
            "matrix_dir": str(args.out_dir / item["instance"]),
        }
        for item in results
    ]
    (args.out_dir / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    for row in summary:
        print(json.dumps(row, ensure_ascii=True))


if __name__ == "__main__":
    main()
