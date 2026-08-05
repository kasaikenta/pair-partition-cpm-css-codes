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
    assert cert["schema"] in {
        "cpm-distance-certificate-v1",
        "cpm-distance-branch-certificate-v1",
        "cpm-distance-branch2-certificate-v1",
        "cpm-distance-branch3-certificate-v1",
        "cpm-distance-branch4-certificate-v1",
        "cpm-distance-branch5-certificate-v1",
        "cpm-distance-branch6-certificate-v1",
        "cpm-distance-branch7-certificate-v1",
        "cpm-distance-random-prefix-witness-probe-v1",
        "cpm-distance-sat-certificate-v1",
    }
    sat_certificate = cert["schema"] == "cpm-distance-sat-certificate-v1"
    branch_shard = cert["schema"] in {
        "cpm-distance-branch-certificate-v1",
        "cpm-distance-branch2-certificate-v1",
        "cpm-distance-branch3-certificate-v1",
        "cpm-distance-branch4-certificate-v1",
        "cpm-distance-branch5-certificate-v1",
        "cpm-distance-branch6-certificate-v1",
        "cpm-distance-branch7-certificate-v1",
    }
    branch2_shard = cert["schema"] == \
        "cpm-distance-branch2-certificate-v1"
    branch2_shard = branch2_shard or cert["schema"] == \
        "cpm-distance-branch3-certificate-v1"
    branch2_shard = branch2_shard or cert["schema"] == \
        "cpm-distance-branch4-certificate-v1"
    branch2_shard = branch2_shard or cert["schema"] == \
        "cpm-distance-branch5-certificate-v1"
    branch2_shard = branch2_shard or cert["schema"] == \
        "cpm-distance-branch6-certificate-v1"
    branch2_shard = branch2_shard or cert["schema"] == \
        "cpm-distance-branch7-certificate-v1"
    branch3_shard = cert["schema"] in {
        "cpm-distance-branch3-certificate-v1",
        "cpm-distance-branch4-certificate-v1",
        "cpm-distance-branch5-certificate-v1",
        "cpm-distance-branch6-certificate-v1",
        "cpm-distance-branch7-certificate-v1",
    }
    branch4_shard = cert["schema"] in {
        "cpm-distance-branch4-certificate-v1",
        "cpm-distance-branch5-certificate-v1",
        "cpm-distance-branch6-certificate-v1",
        "cpm-distance-branch7-certificate-v1",
    }
    branch5_shard = cert["schema"] in {
        "cpm-distance-branch5-certificate-v1",
        "cpm-distance-branch6-certificate-v1",
        "cpm-distance-branch7-certificate-v1",
    }
    branch6_shard = cert["schema"] in {
        "cpm-distance-branch6-certificate-v1",
        "cpm-distance-branch7-certificate-v1",
    }
    branch7_shard = cert["schema"] == \
        "cpm-distance-branch7-certificate-v1"
    random_prefix_probe = cert["schema"] == \
        "cpm-distance-random-prefix-witness-probe-v1"
    assert cert["instance"] == name
    assert cert["n"] == p * ell and cert["P"] == p
    assert cert["base_columns"] == ell
    if not sat_certificate:
        expected_roots = list(range(cert["root_start"], cert["root_end"]))
        completed = sorted(cert["completed_roots"])
        assert len(completed) == len(set(completed)), "duplicate completed root"
        if cert["complete"]:
            assert not cert["found"]
            assert completed == expected_roots, "incomplete root coverage"
        if random_prefix_probe:
            assert not cert["complete"], \
                "random prefix cannot certify a lower bound"
            assert cert["root_end"] == cert["root_start"] + 1
            choices = cert["random_prefix_choices"]
            counts = cert["random_prefix_counts"]
            assert len(choices) == len(counts)
            assert len(choices) <= cert["random_prefix_depth"]
            assert all(0 <= choice < count
                       for choice, count in zip(choices, counts))
        if cert["qc_root_reduction"]:
            # The max_weight < P condition is needed only when absence of a
            # witness is certified by fixing one cyclic representative.
            if not cert["found"]:
                assert cert["max_weight"] < p
            assert 0 <= cert["root_start"] <= cert["root_end"] <= ell
        if branch_shard:
            assert cert["root_end"] == cert["root_start"] + 1
            if cert["branch_count"]:
                assert 0 <= cert["branch_start"] < \
                    cert["branch_end"] <= cert["branch_count"]
        if branch2_shard and cert["branch2_count"]:
            assert cert["branch_end"] == cert["branch_start"] + 1
            assert 0 <= cert["branch2_start"] < \
                cert["branch2_end"] <= cert["branch2_count"]
        if branch3_shard and cert["branch3_count"]:
            assert cert["branch2_end"] == cert["branch2_start"] + 1
            assert 0 <= cert["branch3_start"] < \
                cert["branch3_end"] <= cert["branch3_count"]
        if branch4_shard and cert["branch4_count"]:
            assert cert["branch3_end"] == cert["branch3_start"] + 1
            assert 0 <= cert["branch4_start"] < \
                cert["branch4_end"] <= cert["branch4_count"]
        if branch5_shard and cert["branch5_count"]:
            assert cert["branch4_end"] == cert["branch4_start"] + 1
            assert 0 <= cert["branch5_start"] < \
                cert["branch5_end"] <= cert["branch5_count"]
        if branch6_shard and cert["branch6_count"]:
            assert cert["branch5_end"] == cert["branch5_start"] + 1
            assert 0 <= cert["branch6_start"] < \
                cert["branch6_end"] <= cert["branch6_count"]
        if branch7_shard and cert["branch7_count"]:
            assert cert["branch6_end"] == cert["branch6_start"] + 1
            assert 0 <= cert["branch7_start"] < \
                cert["branch7_end"] <= cert["branch7_count"]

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
    check_bits = row_bits(checks)
    all_one = (1 << (p * ell)) - 1
    even_kernel = in_span(all_one, gf2_basis(check_bits))
    reported_even_kernel = cert.get("kernel_even_weight", False)
    # The search executable reports only its directly detected sufficient
    # condition.  The independent span test can prove even kernel weight in
    # additional instances, so a false report need not contradict it.
    if reported_even_kernel:
        assert even_kernel
    expected_limit = cert["max_weight"] - (
        1 if reported_even_kernel and cert["max_weight"] % 2 else 0)
    assert cert.get("effective_max_weight", cert["max_weight"]) == expected_limit

    if cert["found"]:
        support = cert["witness"]["support"]
        assert support == sorted(set(support))
        assert cert["witness"]["weight"] == len(support)
        assert len(support) <= cert["max_weight"]
        x = sum(1 << q for q in support)
        for row in check_bits:
            assert popcount(x & row) % 2 == 0, "nonzero syndrome"
        if stabilizers:
            assert not in_span(x, gf2_basis(row_bits(stabilizers))), \
                "witness lies in stabilizer row space"
        if sat_certificate:
            assert len(support) >= cert.get("min_weight", 1)
    elif sat_certificate:
        raise AssertionError(
            "UNSAT SAT certificates require an independently checked proof")
    print(f"OK: {Path(args.certificate).name}")


if __name__ == "__main__":
    main()
