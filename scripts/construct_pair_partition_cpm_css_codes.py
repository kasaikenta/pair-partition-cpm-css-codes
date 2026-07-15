#!/usr/bin/env python3
"""Construct and audit pair-partition CPM CSS code instances.

The input file for an instance contains a pair-partition array ``M`` and two
exponent arrays ``E`` and ``D`` over ``F_P``.  This script builds the binary
CPM block matrices ``H_X=(C(e_{j ell}))`` and ``H_Z=(C(d_{j ell}))`` and checks
the algebraic and graph conditions used in the paper.
"""
from __future__ import annotations

import argparse
import json
from collections import Counter, deque
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_INPUT = ROOT / "data" / "reconstructed_instances"
DEFAULT_OUTPUT = ROOT / "output" / "constructed_instances"


def load_json(path: Path):
    with path.open("r", encoding="utf-8") as f:
        return json.load(f)


def write_json(path: Path, data) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")


def _load_targets() -> dict[str, dict]:
    summary_path = DEFAULT_INPUT / "summary.json"
    if not summary_path.exists():
        return {}
    targets = {}
    for item in load_json(summary_path):
        name = item["instance"]
        target = {key: int(item[key]) for key in ("M_rows", "J", "L", "P", "g", "n", "k", "d")}
        if "exact_distance_known" in item:
            target["exact_distance_known"] = bool(item["exact_distance_known"])
        if "distance_lower_bound" in item:
            target["distance_lower_bound"] = int(item["distance_lower_bound"])
        targets[name] = target
    return targets


TARGETS = _load_targets()


def normalize_exponents(array, p: int):
    return [[int(x) % p for x in row] for row in array]


def cpm_rows(exponents, p: int):
    """Return sparse rows of the CPM block matrix for row convention C(s)."""
    j = len(exponents)
    l = len(exponents[0])
    rows = []
    for block_row in range(j):
        for a in range(p):
            rows.append(
                sorted(l * ((a - exponents[block_row][col]) % p) + col for col in range(l))
            )
    return rows


def sparse_to_bits(rows):
    out = []
    for row in rows:
        word = 0
        for col in row:
            word ^= 1 << col
        out.append(word)
    return out


def gf2_rank(bit_rows):
    basis = {}
    for row in bit_rows:
        x = row
        while x:
            pivot = x.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = x
                break
            x ^= basis[pivot]
    return len(basis)


def row_weight_hist(rows):
    return dict(sorted(Counter(len(row) for row in rows).items()))


def column_weight_hist(rows, n: int):
    counts = [0] * n
    for row in rows:
        for col in row:
            counts[col] += 1
    return dict(sorted(Counter(counts).items()))


def css_orthogonal(hx_rows, hz_rows):
    hz_bits = sparse_to_bits(hz_rows)
    for x in sparse_to_bits(hx_rows):
        for z in hz_bits:
            if (x & z).bit_count() % 2:
                return False
    return True


def tanner_girth(rows, n: int):
    check_count = len(rows)
    graph = [[] for _ in range(n + check_count)]
    for r, row in enumerate(rows):
        check_node = n + r
        for v in row:
            graph[v].append(check_node)
            graph[check_node].append(v)

    best = None
    for start in range(n + check_count):
        dist = [-1] * (n + check_count)
        parent = [-1] * (n + check_count)
        dist[start] = 0
        queue = deque([start])
        while queue:
            u = queue.popleft()
            if best is not None and 2 * dist[u] + 1 >= best:
                continue
            for v in graph[u]:
                if dist[v] == -1:
                    dist[v] = dist[u] + 1
                    parent[v] = u
                    queue.append(v)
                elif parent[u] != v and parent[v] != u:
                    length = dist[u] + dist[v] + 1
                    if best is None or length < best:
                        best = length
        if best == 4:
            break
    return best


def validate_pair_partitions(m, j: int, l: int):
    if len(m) != j or any(len(row) != j for row in m):
        raise ValueError(f"M must be a {j} x {j} array")
    canonical = []
    for i in range(j):
        crow = []
        for r in range(j):
            cell = []
            seen = []
            for pair in m[i][r]:
                if len(pair) != 2:
                    raise ValueError(f"M[{i}][{r}] has a non-pair entry {pair}")
                u, v = map(int, pair)
                if not (0 <= u < l and 0 <= v < l) or u == v:
                    raise ValueError(f"M[{i}][{r}] has an invalid pair {pair}")
                cell.append(sorted([u, v]))
                seen.extend([u, v])
            if sorted(seen) != list(range(l)):
                raise ValueError(f"M[{i}][{r}] is not a pair partition of Z_{l}")
            crow.append(sorted(cell))
        canonical.append(crow)
    return canonical


def validate_pair_equations(m, e, d, p: int):
    j = len(e)
    l = len(e[0])
    equation_count = 0
    for i in range(j):
        for r in range(j):
            paired_differences = []
            for u, v in m[i][r]:
                left = (d[r][u] - e[i][u]) % p
                right = (d[r][v] - e[i][v]) % p
                if left != right:
                    raise ValueError(
                        f"paired-difference equation failed at M[{i}][{r}] pair {(u, v)}"
                    )
                paired_differences.append(left)
                equation_count += 1
            if len(set(paired_differences)) != l // 2:
                raise ValueError(f"mixed-distinctness failed at M[{i}][{r}]")
    return equation_count


def write_cpm(path: Path, name: str, p: int, l: int, j: int, e, d) -> None:
    lines = ["CPM_CSS_V1", f"{name} {p} {l} {j} {j}"]
    lines.extend(" ".join(map(str, row)) for row in e)
    lines.extend(" ".join(map(str, row)) for row in d)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def audit_instance(path: Path, out_dir: Path):
    data = load_json(path)
    name = data["instance"]
    target = data.get("parameters") or TARGETS.get(name)
    if target is None:
        raise ValueError(f"{name}: parameters are missing")
    target = {
        **{key: int(target[key]) for key in ("M_rows", "J", "L", "P", "g", "n", "k", "d")},
        **({"exact_distance_known": bool(target["exact_distance_known"])}
           if "exact_distance_known" in target else {}),
        **({"distance_lower_bound": int(target["distance_lower_bound"])}
           if "distance_lower_bound" in target else {}),
    }

    p = target["P"]
    j = target["J"]
    l = target["L"]
    n = target["n"]
    e = normalize_exponents(data["E"], p)
    d = normalize_exponents(data["D"], p)
    m = validate_pair_partitions(data["M"], j, l)
    pair_equations = validate_pair_equations(m, e, d, p)

    hx_rows = cpm_rows(e, p)
    hz_rows = cpm_rows(d, p)
    rank_hx = gf2_rank(sparse_to_bits(hx_rows))
    rank_hz = gf2_rank(sparse_to_bits(hz_rows))
    k = n - rank_hx - rank_hz
    girth_hx = tanner_girth(hx_rows, n)
    girth_hz = tanner_girth(hz_rows, n)

    checks = {
        "M_is_J_by_J_pair_partition_array": True,
        "pair_difference_equations_over_Fp": pair_equations,
        "mixed_distinctness": True,
        "css_orthogonal": css_orthogonal(hx_rows, hz_rows),
        "Hx_row_weight_histogram": row_weight_hist(hx_rows),
        "Hz_row_weight_histogram": row_weight_hist(hz_rows),
        "Hx_column_weight_histogram": column_weight_hist(hx_rows, n),
        "Hz_column_weight_histogram": column_weight_hist(hz_rows, n),
        "rank_Hx": rank_hx,
        "rank_Hz": rank_hz,
        "girth_Hx": girth_hx,
        "girth_Hz": girth_hz,
    }
    observed = {"M_rows": len(m), "J": j, "L": l, "P": p, "g": min(girth_hx, girth_hz), "n": n, "k": k}
    expected_observed = {key: target[key] for key in observed}
    if observed != expected_observed:
        raise ValueError(f"{name}: observed parameters {observed} do not match {expected_observed}")
    if not all(
        [
            checks["css_orthogonal"],
            checks["Hx_row_weight_histogram"] == {l: j * p},
            checks["Hz_row_weight_histogram"] == {l: j * p},
            checks["Hx_column_weight_histogram"] == {j: n},
            checks["Hz_column_weight_histogram"] == {j: n},
            girth_hx == target["g"],
            girth_hz == target["g"],
        ]
    ):
        raise ValueError(f"{name}: one or more construction checks failed")

    instance_out = out_dir / name
    parameters = {**observed, "d": target["d"]}
    if target.get("exact_distance_known") is False:
        parameters["exact_distance_known"] = False
        parameters["distance_lower_bound"] = target.get("distance_lower_bound", target["d"])
    elif "exact_distance_known" in target:
        parameters["exact_distance_known"] = True

    write_json(
        instance_out / "construction.json",
        {
            "instance": name,
            "M": m,
            "E": e,
            "D": d,
            "parameters": parameters,
            "checks": checks,
        },
    )
    write_json(instance_out / "Hx_rows.json", hx_rows)
    write_json(instance_out / "Hz_rows.json", hz_rows)
    write_cpm(instance_out / f"{name}.cpm", name, p, l, j, e, d)

    return {
        "instance": name,
        **parameters,
        "rank_Hx": rank_hx,
        "rank_Hz": rank_hz,
        "girth_Hx": girth_hx,
        "girth_Hz": girth_hz,
        "pair_equations_over_Fp": pair_equations,
    }


def write_readme(out_dir: Path, summary) -> None:
    rows = [
        "| instance | M | J | L | P | girth | n | k | d |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for item in summary:
        distance_label = (
            f">={item['distance_lower_bound']}"
            if item.get("exact_distance_known") is False
            else str(item["d"])
        )
        rows.append(
            f"| {item['instance']} | {item['M_rows']}x{item['M_rows']} | {item['J']} | "
            f"{item['L']} | {item['P']} | {item['g']} | {item['n']} | {item['k']} | {distance_label} |"
        )
    text = "\n".join(
        [
            "# Constructed CPM CSS Instances",
            "",
            "Each instance directory contains `construction.json`, sparse row lists for `H_X` and `H_Z`, and a `.cpm` text file for the distance verifier.",
            "",
            *rows,
            "",
        ]
    )
    (out_dir / "README.md").write_text(text, encoding="utf-8")


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--instances", nargs="*", default=list(TARGETS))
    return parser.parse_args()


def main():
    args = parse_args()
    summary = []
    for name in args.instances:
        path = args.input / name / "reconstructed_exponents.json"
        summary.append(audit_instance(path, args.output))
    write_json(args.output / "summary.json", summary)
    write_readme(args.output, summary)
    for item in summary:
        distance_label = (
            f">={item['distance_lower_bound']}"
            if item.get("exact_distance_known") is False
            else str(item["d"])
        )
        distance_text = f"d{distance_label}" if distance_label.startswith(">=") else f"d={distance_label}"
        print(
            f"{item['instance']}: M={item['M_rows']}x{item['M_rows']} "
            f"J={item['J']} L={item['L']} P={item['P']} g={item['g']} "
            f"n={item['n']} k={item['k']} {distance_text}"
        )


if __name__ == "__main__":
    main()
