#!/usr/bin/env python3
"""Cross-check the C++ minimum search against exhaustive subset enumeration."""

import itertools
import json
import subprocess
import tempfile
from pathlib import Path

from verify_certificate import gf2_basis, in_span, lifted_rows, popcount, row_bits


HERE = Path(__file__).resolve().parent
BIN = HERE / "cpm_distance"


def brute(n, checks, stabilizers, limit):
    check_bits = row_bits(checks)
    basis = gf2_basis(row_bits(stabilizers))
    for w in range(1, limit + 1):
        for support in itertools.combinations(range(n), w):
            x = sum(1 << q for q in support)
            if all(popcount(x & r) % 2 == 0 for r in check_bits):
                if not stabilizers or not in_span(x, basis):
                    return w
    return None


def cpp(path, mode, side, limit):
    with tempfile.NamedTemporaryFile(suffix=".json") as f:
        subprocess.run([
            str(BIN), "--input", str(path), "--mode", mode, "--side", side,
            "--max-weight", str(limit), "--threads", "2", "--no-qc-reduce",
            "--quiet", "--output", f.name,
        ], check=True, stdout=subprocess.DEVNULL)
        data = json.load(open(f.name))
    return data["witness"]["weight"] if data["found"] else None


def main():
    # Small orthogonal CPM-CSS instance (P=3, L=4); exhaustive search has
    # only 2^12 subsets and is independent of the C++ branching algorithm.
    text = """CPM_CSS_V1
tiny 3 4 1 1
0 0 0 0
0 0 0 0
"""
    with tempfile.NamedTemporaryFile("w", suffix=".cpm") as f:
        f.write(text); f.flush()
        p, ell = 3, 4
        ex = [[0, 0, 0, 0]]; ez = [[0, 0, 0, 0]]
        hx, hz = lifted_rows(ex, p, ell), lifted_rows(ez, p, ell)
        cases = [
            ("classical", "X", hx, []),
            ("classical", "Z", hz, []),
            ("css", "X", hz, hx),
            ("css", "Z", hx, hz),
        ]
        for mode, side, checks, stabilizers in cases:
            expected = brute(p * ell, checks, stabilizers, 4)
            actual = cpp(f.name, mode, side, 4)
            assert actual == expected, (mode, side, expected, actual)
    print("OK: exhaustive classical/CSS cross-check")


if __name__ == "__main__":
    main()
