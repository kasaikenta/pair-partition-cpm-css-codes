#!/usr/bin/env python3
"""Independently check CPM distance-certificate metadata and witnesses."""

import argparse
import json
from pathlib import Path


def read_instance(path):
    tok = Path(path).read_text().split()
    if not tok or tok[0] != "CPM_CSS_V1":
        raise ValueError("bad input magic")
    name, p, ell, jx, jz = tok[1], *map(int, tok[2:6])
    vals = list(map(int, tok[6:]))
    need = (jx + jz) * ell
    if len(vals) != need:
        raise ValueError(f"expected {need} exponents, got {len(vals)}")
    rows = [vals[i:i + ell] for i in range(0, need, ell)]
    return name, p, ell, rows[:jx], rows[jx:]


def lifted_rows(exponents, p, ell):
    out = []
    for base_row in exponents:
        for a in range(p):
            out.append([ell * ((a - e) % p) + t
                        for t, e in enumerate(base_row)])
    return out


def row_bits(rows):
    return [sum(1 << q for q in row) for row in rows]


def popcount(x):
    return bin(x).count("1")


def gf2_basis(rows):
    basis = {}
    for x in rows:
        while x:
            pivot = x.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = x
                break
            x ^= basis[pivot]
    return basis


def in_span(x, basis):
    while x:
        pivot = x.bit_length() - 1
        if pivot not in basis:
            return False
        x ^= basis[pivot]
    return True


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--certificate", required=True)
    args = ap.parse_args()
    name, p, ell, ex, ez = read_instance(args.input)
    cert = json.loads(Path(args.certificate).read_text())
    assert cert["schema"] == "cpm-distance-certificate-v1"
    assert cert["instance"] == name
    assert cert["n"] == p * ell and cert["P"] == p
    assert cert["base_columns"] == ell
    expected_roots = list(range(cert["root_start"], cert["root_end"]))
    completed = sorted(cert["completed_roots"])
    assert len(completed) == len(set(completed)), "duplicate completed root"
    if cert["complete"]:
        assert not cert["found"]
        assert completed == expected_roots, "incomplete root coverage"
    if cert["qc_root_reduction"]:
        assert cert["max_weight"] < p
        assert 0 <= cert["root_start"] <= cert["root_end"] <= ell

    hx, hz = lifted_rows(ex, p, ell), lifted_rows(ez, p, ell)
    if cert["mode"] == "classical":
        checks = hx if cert["side"] == "X" else hz
        stabilizers = []
    elif cert["side"] == "X":
        checks, stabilizers = hz, hx
    else:
        checks, stabilizers = hx, hz
    assert cert["check_rows"] == len(checks)
    assert cert["stabilizer_rows"] == len(stabilizers)
    degree = [0] * (p * ell)
    for row in checks:
        for q in row:
            degree[q] += 1
    even_kernel = all(d % 2 == 1 for d in degree)
    assert cert.get("kernel_even_weight", False) == even_kernel
    expected_limit = cert["max_weight"] - (
        1 if even_kernel and cert["max_weight"] % 2 else 0)
    assert cert.get("effective_max_weight", cert["max_weight"]) == expected_limit

    if cert["found"]:
        support = cert["witness"]["support"]
        assert support == sorted(set(support))
        assert cert["witness"]["weight"] == len(support)
        assert len(support) <= cert["max_weight"]
        x = sum(1 << q for q in support)
        for row in row_bits(checks):
            assert popcount(x & row) % 2 == 0, "nonzero syndrome"
        if stabilizers:
            assert not in_span(x, gf2_basis(row_bits(stabilizers))), \
                "witness lies in stabilizer row space"
    print(f"OK: {Path(args.certificate).name}")


if __name__ == "__main__":
    main()
