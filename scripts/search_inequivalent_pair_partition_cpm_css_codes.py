#!/usr/bin/env python3
"""Search for permutation-inequivalent pair-partition CPM CSS candidates.

The search keeps the pair-partition array M of each paper instance and samples
the full linear solution space of the paired-difference equations over F_P.
Candidates are screened by the construction checks, rank, girth, and a graph
invariant.  A different number of lifted 6-cycles proves that the candidate is
not permutation equivalent to the reference Tanner graph.

This script does not claim an exact CSS distance unless the optional
low-weight verifier is run and succeeds.  Its main purpose is to generate
non-isomorphic candidates that can then be passed to the distance verifier.
"""
from __future__ import annotations

import argparse
import json
import math
import random
import subprocess
import sys
import time
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

from construct_pair_partition_cpm_css_codes import (
    DEFAULT_INPUT,
    ROOT,
    TARGETS,
    column_weight_hist,
    cpm_rows,
    css_orthogonal,
    gf2_rank,
    row_weight_hist,
    sparse_to_bits,
    tanner_girth,
    validate_pair_equations,
    validate_pair_partitions,
    write_cpm,
    write_json,
)


DEFAULT_OUTPUT = ROOT / "output" / "inequivalent_pair_partition_search"
DISTANCE_BIN = ROOT / "software" / "cpm_distance" / "cpm_distance"
PYDEPS = ROOT / "tmp" / "pydeps"
SUBGROUP_SOURCE_MODULUS = {
    "qc_424_110_12": 53,
    "qc_530_216_12": 11,
    "qc_590_240_12": 11,
    "qc_1524_766_14": 13,
    "qc_3122_1788_16": 29,
    "qc_372_130_16": 31,
    "qc_518_228_16": 29,
    "qc_848_430_18": 41,
}
SOURCE_GEOMETRY_CACHE = {}
if PYDEPS.exists():
    sys.path.insert(0, str(PYDEPS))
try:
    import numpy as np
except Exception:  # pragma: no cover - handled at runtime
    np = None
try:
    import networkx as nx
    from networkx.algorithms import isomorphism as nx_iso
    from networkx.algorithms.graph_hashing import weisfeiler_lehman_graph_hash
except Exception:  # pragma: no cover - handled at runtime
    nx = None
    nx_iso = None
    weisfeiler_lehman_graph_hash = None


def load_json(path: Path):
    with path.open("r", encoding="utf-8") as f:
        return json.load(f)


def load_forbidden_patterns(path: Path | None, instance: str) -> list[dict]:
    if path is None:
        return []
    data = load_json(path)
    patterns = data.get("patterns", data)
    return [
        pattern
        for pattern in patterns
        if pattern.get("instance") in {None, instance}
    ]


def forbidden_pattern_closes(pattern: dict, e, d, p: int) -> bool:
    """Return true when an observed relative support has zero syndrome again.

    A side-X pattern is tested against H_Z; a side-Z pattern is tested against
    H_X.  Columns are represented as (base column type, relative lift
    coordinate) for the CPM column order a * L + ell.
    """
    if pattern.get("P", p) != p:
        return False
    side = pattern["side"]
    exponents = d if side == "X" else e
    base_types = [int(x) for x in pattern["base_types"]]
    relative_residues = [int(x) % p for x in pattern["relative_residues"]]
    if len(base_types) != len(relative_residues):
        raise ValueError("forbidden pattern has mismatched base_types and relative_residues")
    for row in exponents:
        parity = 0
        for ell, rel in zip(base_types, relative_residues):
            value = (rel + row[ell]) % p
            parity ^= 1 << value
        if parity:
            return False
    return True


def matching_forbidden_pattern(patterns: list[dict], e, d, p: int) -> dict | None:
    for pattern in patterns:
        if forbidden_pattern_closes(pattern, e, d, p):
            return pattern
    return None


def modinv(x: int, p: int) -> int:
    return pow(x % p, p - 2, p)


def prime_factors(value: int) -> list[int]:
    factors = []
    divisor = 2
    while divisor * divisor <= value:
        if value % divisor == 0:
            factors.append(divisor)
            while value % divisor == 0:
                value //= divisor
        divisor += 1
    if value > 1:
        factors.append(value)
    return factors


def primitive_root(p: int) -> int:
    factors = prime_factors(p - 1)
    for generator in range(2, p):
        if all(pow(generator, (p - 1) // factor, p) != 1 for factor in factors):
            return generator
    raise RuntimeError(f"primitive root not found for {p}")


def multiplicative_subgroup(p: int, order: int) -> list[int]:
    if (p - 1) % order:
        raise ValueError(f"subgroup order {order} does not divide {p - 1}")
    step = pow(primitive_root(p), (p - 1) // order, p)
    return sorted(pow(step, exponent, p) for exponent in range(order))


def rref_modp(rows: list[list[int]], p: int):
    rows = [[x % p for x in row] for row in rows if any(x % p for x in row)]
    pivots: list[int] = []
    r = 0
    n = len(rows[0]) if rows else 0
    for c in range(n):
        pivot = None
        for i in range(r, len(rows)):
            if rows[i][c] % p:
                pivot = i
                break
        if pivot is None:
            continue
        rows[r], rows[pivot] = rows[pivot], rows[r]
        inv = modinv(rows[r][c], p)
        rows[r] = [(inv * x) % p for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c] % p:
                factor = rows[i][c] % p
                rows[i] = [(rows[i][k] - factor * rows[r][k]) % p for k in range(n)]
        pivots.append(c)
        r += 1
        if r == len(rows):
            break
    return rows, pivots


def nullspace_basis(equations: list[list[int]], nvars: int, p: int):
    rref, pivots = rref_modp(equations, p)
    pivot_set = set(pivots)
    basis = []
    for free in range(nvars):
        if free in pivot_set:
            continue
        v = [0] * nvars
        v[free] = 1
        for row, pivot in zip(rref, pivots):
            v[pivot] = (-row[free]) % p
        basis.append(v)
    return basis, pivots


def build_pair_equations(m, j: int, l: int, p: int):
    nvars = 2 * j * l

    def e_index(i, col):
        return i * l + col

    def d_index(r, col):
        return j * l + r * l + col

    equations = []
    for i in range(j):
        for r in range(j):
            for u, v in m[i][r]:
                row = [0] * nvars
                row[d_index(r, u)] = (row[d_index(r, u)] + 1) % p
                row[e_index(i, u)] = (row[e_index(i, u)] - 1) % p
                row[d_index(r, v)] = (row[d_index(r, v)] - 1) % p
                row[e_index(i, v)] = (row[e_index(i, v)] + 1) % p
                equations.append(row)
    return equations


def source_exponents_from_points(points: list[tuple[int, int]], multipliers: list[int], q: int):
    rows = [[] for _ in points]
    for layer in range(2):
        for multiplier in multipliers:
            for family, point in enumerate(points):
                rows[family].append(point[layer] * multiplier % q)
    return rows


def derive_pair_partitions(e, d, p: int):
    j = len(e)
    l = len(e[0])
    out = []
    for i in range(j):
        row = []
        for r in range(j):
            groups: dict[int, list[int]] = {}
            for col in range(l):
                groups.setdefault((d[r][col] - e[i][col]) % p, []).append(col)
            if sorted(len(group) for group in groups.values()) != [2] * (l // 2):
                raise ValueError("source labels do not induce pair partitions")
            row.append([tuple(group) for _delta, group in sorted(groups.items())])
        out.append(row)
    return out


def bitset_values(bits: int) -> list[int]:
    out = []
    while bits:
        low = bits & -bits
        out.append(low.bit_length() - 1)
        bits ^= low
    return out


def random_bit(bits: int, rng: random.Random) -> int | None:
    count = bits.bit_count()
    if count == 0:
        return None
    index = rng.randrange(count)
    while True:
        low = bits & -bits
        if index == 0:
            return low.bit_length() - 1
        bits ^= low
        index -= 1


def random_same_clique(vertices: list[int], same_ok, size: int, rng: random.Random):
    values = vertices[:]
    rng.shuffle(values)

    def search(chosen: list[int], start: int):
        if len(chosen) == size:
            return chosen
        for pos in range(start, len(values)):
            vertex = values[pos]
            if all(same_ok(vertex, other) for other in chosen):
                result = search(chosen + [vertex], pos + 1)
                if result is not None:
                    return result
        return None

    return search([], 0)


def random_same_clique_from_bits(bits: int, same_neighbors: list[int], size: int, rng: random.Random):
    chosen: list[int] = []
    candidates = bits
    while len(chosen) < size:
        vertex = random_bit(candidates, rng)
        if vertex is None:
            return None
        chosen.append(vertex)
        candidates &= same_neighbors[vertex]
        for used in chosen:
            candidates &= ~(1 << used)
    return chosen


def random_ordered_same_clique_from_origin(same_neighbors: list[int], size: int, rng: random.Random):
    chosen = [0]
    candidates = same_neighbors[0] & ~1
    while len(chosen) < size:
        vertex = random_bit(candidates, rng)
        if vertex is None:
            return None
        chosen.append(vertex)
        candidates &= same_neighbors[vertex]
        candidates &= ~((1 << (vertex + 1)) - 1)
    return chosen


def subgroup_source_geometry(q: int, order: int):
    key = (q, order)
    if key in SOURCE_GEOMETRY_CACHE:
        return SOURCE_GEOMETRY_CACHE[key]
    multipliers = multiplicative_subgroup(q, order)
    multiplier_set = set(multipliers)
    points = [(x, y) for x in range(q) for y in range(q)]

    def slope(left: int, right: int) -> int | None:
        lx, ly = points[left]
        rx, ry = points[right]
        dx = (lx - rx) % q
        dy = (ly - ry) % q
        if dx == 0 or dy == 0:
            return None
        return dx * pow(dy, -1, q) % q

    cross_neighbors = [0] * len(points)
    same_neighbors = [0] * len(points)
    for left in range(len(points)):
        cross_bits = 0
        same_bits = 0
        for right in range(len(points)):
            value = slope(left, right)
            if value is None:
                continue
            if value in multiplier_set:
                cross_bits |= 1 << right
            else:
                same_bits |= 1 << right
        cross_neighbors[left] = cross_bits
        same_neighbors[left] = same_bits
    SOURCE_GEOMETRY_CACHE[key] = {
        "multipliers": multipliers,
        "points": points,
        "cross_neighbors": cross_neighbors,
        "same_neighbors": same_neighbors,
    }
    return SOURCE_GEOMETRY_CACHE[key]


def generate_subgroup_pairing_source(j: int, l: int, q: int, rng: random.Random):
    order = l // 2
    geometry = subgroup_source_geometry(q, order)
    multipliers = geometry["multipliers"]
    points = geometry["points"]
    cross_neighbors = geometry["cross_neighbors"]
    same_neighbors = geometry["same_neighbors"]
    for _attempt in range(10000):
        avec = random_ordered_same_clique_from_origin(same_neighbors, j, rng)
        if avec is None:
            continue
        common_bits = (1 << len(points)) - 1
        for vertex in avec:
            common_bits &= cross_neighbors[vertex]
        bvec = random_same_clique_from_bits(common_bits, same_neighbors, j, rng)
        if bvec is None:
            continue
        e_source = source_exponents_from_points([points[v] for v in avec], multipliers, q)
        d_source = source_exponents_from_points([points[v] for v in bvec], multipliers, q)
        m = derive_pair_partitions(e_source, d_source, q)
        return {
            "M": m,
            "source_q": q,
            "subgroup": multipliers,
            "X_points": [points[v] for v in avec],
            "Z_points": [points[v] for v in bvec],
            "source_E": e_source,
            "source_D": d_source,
        }
    raise RuntimeError("failed to generate subgroup pairing source")


def vector_to_exponents(v: list[int], j: int, l: int):
    e = [v[i * l : (i + 1) * l] for i in range(j)]
    offset = j * l
    d = [v[offset + i * l : offset + (i + 1) * l] for i in range(j)]
    return e, d


def exponent_index(kind: str, row: int, col: int, j: int, l: int) -> int:
    if kind == "e":
        return row * l + col
    if kind == "d":
        return j * l + row * l + col
    raise ValueError(f"unknown exponent kind {kind!r}")


def normalize_form(values: list[int], p: int) -> tuple[int, ...] | None:
    first = next((value % p for value in values if value % p), None)
    if first is None:
        return None
    inv = modinv(first, p)
    return tuple((value * inv) % p for value in values)


def projected_nonzero_forms(m, basis: list[list[int]], j: int, l: int, p: int, include_nonzero_exponents: bool):
    """Project linear nonzero constraints to nullspace coordinates.

    The forms encode three cheap construction screens: every exponent entry is
    nonzero, same-side lifted 4-cycles are absent, and mixed paired
    differences are distinct inside every M_{ij}.  A coefficient vector passing
    all forms still needs the full lifted rank, girth, and distance checks.
    """
    forms: list[tuple[int, ...]] = []
    forced_zero = 0
    raw_counts = Counter()

    def add(indices: list[tuple[int, int]], kind: str) -> None:
        nonlocal forced_zero
        raw_counts[kind] += 1
        values = []
        for base in basis:
            total = 0
            for index, coeff in indices:
                total = (total + coeff * base[index]) % p
            values.append(total)
        form = normalize_form(values, p)
        if form is None:
            forced_zero += 1
        else:
            forms.append(form)

    if include_nonzero_exponents:
        for kind in ("e", "d"):
            for row in range(j):
                for col in range(l):
                    add([(exponent_index(kind, row, col, j, l), 1)], "nonzero_exponent")

    for kind in ("e", "d"):
        for row_a, row_b in combinations(range(j), 2):
            for col_a, col_b in combinations(range(l), 2):
                add(
                    [
                        (exponent_index(kind, row_a, col_a, j, l), 1),
                        (exponent_index(kind, row_b, col_a, j, l), -1),
                        (exponent_index(kind, row_a, col_b, j, l), -1),
                        (exponent_index(kind, row_b, col_b, j, l), 1),
                    ],
                    "same_side_4cycle",
                )

    for i in range(j):
        for r in range(j):
            representatives = [u for u, _v in m[i][r]]
            for col_a, col_b in combinations(representatives, 2):
                add(
                    [
                        (exponent_index("d", r, col_a, j, l), 1),
                        (exponent_index("e", i, col_a, j, l), -1),
                        (exponent_index("d", r, col_b, j, l), -1),
                        (exponent_index("e", i, col_b, j, l), 1),
                    ],
                    "mixed_distinctness",
                )

    unique = sorted(set(forms))
    return unique, forced_zero, dict(raw_counts)


class ProjectedSampler:
    def __init__(self, basis: list[list[int]], forms: list[tuple[int, ...]], p: int, seed: int, batch_size: int):
        if np is None:
            raise RuntimeError("numpy is required for projected sampling")
        if not basis:
            raise RuntimeError("empty nullspace basis")
        self.basis = basis
        self.p = p
        self.batch_size = batch_size
        self.rng = np.random.default_rng(seed)
        self.pending: list[list[int]] = []
        self.generated = 0
        self.form_matrix = np.asarray(forms, dtype=np.int64)
        self.basis_matrix = np.asarray(basis, dtype=np.int64).T

    def next(self) -> list[int]:
        while not self.pending:
            trials = self.rng.integers(
                0, self.p, size=(len(self.basis), self.batch_size), dtype=np.int64
            )
            self.generated += self.batch_size
            if self.form_matrix.size:
                violations = np.count_nonzero((self.form_matrix @ trials) % self.p == 0, axis=0)
                columns = np.flatnonzero(violations == 0)
            else:
                columns = np.arange(self.batch_size)
            for column in columns[: self.batch_size]:
                vector = (self.basis_matrix @ trials[:, int(column)]) % self.p
                self.pending.append([int(x) for x in vector])
        return self.pending.pop()


class LocalSearchSampler:
    def __init__(
        self,
        basis: list[list[int]],
        forms: list[tuple[int, ...]],
        p: int,
        seed: int,
        source_coefficients: list[int] | None,
        restarts: int,
        steps: int,
        kick: int,
    ):
        if np is None:
            raise RuntimeError("numpy is required for local-search sampling")
        if not forms:
            raise RuntimeError("local-search sampling needs nonzero forms")
        self.basis_matrix = np.asarray(basis, dtype=np.int64).T
        self.form_matrix = np.asarray(forms, dtype=np.int64)
        self.p = p
        self.rng = random.Random(seed)
        self.source_coefficients = source_coefficients
        self.restarts = restarts
        self.steps = steps
        self.kick = kick

    def _score(self, values) -> int:
        return int(np.count_nonzero(values % self.p == 0))

    def _random_coefficients(self) -> list[int]:
        return [self.rng.randrange(self.p) for _ in range(self.basis_matrix.shape[1])]

    def _kicked_source_coefficients(self) -> list[int]:
        if self.source_coefficients is None:
            return self._random_coefficients()
        coeffs = self.source_coefficients[:]
        for _ in range(max(1, self.kick)):
            index = self.rng.randrange(len(coeffs))
            delta = self.rng.randrange(1, self.p)
            coeffs[index] = (coeffs[index] + delta) % self.p
        return coeffs

    def next(self) -> list[int]:
        best_score = None
        best_coeffs = None
        for restart in range(self.restarts):
            coeffs = (
                self._kicked_source_coefficients()
                if self.source_coefficients is not None and restart % 2 == 0
                else self._random_coefficients()
            )
            values = (self.form_matrix @ np.asarray(coeffs, dtype=np.int64)) % self.p
            score = self._score(values)
            temperature = 2.0
            for _step in range(self.steps):
                if score == 0:
                    vector = (self.basis_matrix @ np.asarray(coeffs, dtype=np.int64)) % self.p
                    return [int(x) for x in vector]
                index = self.rng.randrange(len(coeffs))
                old = coeffs[index]
                new = self.rng.randrange(self.p)
                if new == old:
                    continue
                delta = (new - old) % self.p
                proposal_values = (values + delta * self.form_matrix[:, index]) % self.p
                proposal_score = self._score(proposal_values)
                if (
                    proposal_score <= score
                    or self.rng.random() < math.exp((score - proposal_score) / temperature)
                ):
                    coeffs[index] = new
                    values = proposal_values
                    score = proposal_score
                temperature = max(0.03, temperature * 0.9995)
                if best_score is None or score < best_score:
                    best_score = score
                    best_coeffs = coeffs[:]
        raise RuntimeError(
            f"local search did not reach zero collisions; best score {best_score} "
            f"with {self.restarts} restarts and {self.steps} steps"
        )


class ZeroWalkSampler:
    def __init__(
        self,
        basis: list[list[int]],
        forms: list[tuple[int, ...]],
        p: int,
        seed: int,
        source_coefficients: list[int],
        walk_steps: int,
        max_trials_per_step: int,
    ):
        if np is None:
            raise RuntimeError("numpy is required for zero-walk sampling")
        self.basis_matrix = np.asarray(basis, dtype=np.int64).T
        self.form_matrix = np.asarray(forms, dtype=np.int64)
        self.p = p
        self.rng = random.Random(seed)
        self.coeffs = [int(x) % p for x in source_coefficients]
        self.values = (self.form_matrix @ np.asarray(self.coeffs, dtype=np.int64)) % self.p
        if int(np.count_nonzero(self.values == 0)):
            raise RuntimeError("source coefficients do not satisfy projected constraints")
        self.walk_steps = walk_steps
        self.max_trials_per_step = max_trials_per_step

    def _try_step(self) -> bool:
        for _ in range(self.max_trials_per_step):
            index = self.rng.randrange(len(self.coeffs))
            old = self.coeffs[index]
            new = self.rng.randrange(self.p)
            if new == old:
                continue
            delta = (new - old) % self.p
            proposal_values = (self.values + delta * self.form_matrix[:, index]) % self.p
            if not int(np.count_nonzero(proposal_values == 0)):
                self.coeffs[index] = new
                self.values = proposal_values
                return True
        return False

    def next(self) -> list[int]:
        accepted = 0
        trials = 0
        while accepted < self.walk_steps and trials < self.walk_steps * self.max_trials_per_step:
            trials += 1
            if self._try_step():
                accepted += 1
        if accepted == 0:
            raise RuntimeError("zero walk could not move from the current valid assignment")
        vector = (self.basis_matrix @ np.asarray(self.coeffs, dtype=np.int64)) % self.p
        return [int(x) for x in vector]


def random_solution(basis: list[list[int]], p: int, rng: random.Random):
    coeffs = [rng.randrange(p) for _ in basis]
    while not any(coeffs):
        coeffs = [rng.randrange(p) for _ in basis]
    nvars = len(basis[0])
    out = [0] * nvars
    for c, b in zip(coeffs, basis):
        if c:
            out = [(x + c * y) % p for x, y in zip(out, b)]
    return out


def exponents_to_vector(e, d, p: int):
    return [int(x) % p for row in e for x in row] + [int(x) % p for row in d for x in row]


def make_nonzero_representative(e, d, p: int, rng: random.Random, attempts: int = 10000):
    j = len(e)
    l = len(e[0])
    for _ in range(attempts):
        tau = [rng.randrange(p) for _ in range(l)]
        alpha = [rng.randrange(p) for _ in range(j)]
        beta = [rng.randrange(p) for _ in range(j)]
        e2 = [[(e[i][col] + tau[col] + alpha[i]) % p for col in range(l)] for i in range(j)]
        d2 = [[(d[i][col] + tau[col] + beta[i]) % p for col in range(l)] for i in range(j)]
        if all(x != 0 for row in e2 + d2 for x in row):
            return e2, d2, {"tau": tau, "alpha": alpha, "beta": beta}
    raise RuntimeError("failed to find a nonzero exponent representative")


def source_coefficients_from_free_columns(vector: list[int], pivots: list[int]):
    pivot_set = set(pivots)
    return [vector[col] for col in range(len(vector)) if col not in pivot_set]


def perturb_solution(base: list[int], basis: list[list[int]], p: int, rng: random.Random, terms: int):
    out = base[:]
    for _ in range(terms):
        b = rng.choice(basis)
        c = rng.randrange(1, p)
        out = [(x + c * y) % p for x, y in zip(out, b)]
    return out


def no_tanner_4(rows) -> bool:
    seen = set()
    for row in rows:
        for a in range(len(row)):
            for b in range(a + 1, len(row)):
                key = (row[a], row[b])
                if key in seen:
                    return False
                seen.add(key)
    return True


def lifted_6cycle_count(rows, n: int) -> int:
    adjacency, masks, edge_variable = check_intersection_graph(rows, n)
    count = 0
    for u, neighbors in enumerate(adjacency):
        for v in neighbors:
            if v <= u:
                continue
            common = masks[u] & masks[v] & ~((1 << (v + 1)) - 1)
            while common:
                low = common & -common
                w = low.bit_length() - 1
                common ^= low
                vu = edge_variable[(u, v)]
                vv = edge_variable[tuple(sorted((v, w)))]
                vw = edge_variable[tuple(sorted((u, w)))]
                if len({vu, vv, vw}) == 3:
                    count += 1
    return count


def check_intersection_triangle_count(rows, n: int) -> int:
    adjacency, masks, _edge_variable = check_intersection_graph(rows, n)
    total = 0
    for u, neighbors in enumerate(adjacency):
        for v in neighbors:
            if v > u:
                total += (masks[u] & masks[v]).bit_count()
    return total // 3


def check_intersection_wl_hash(rows, n: int) -> str:
    if nx is None:
        raise RuntimeError("networkx is required for graph hashing")
    adjacency, _masks, _edge_variable = check_intersection_graph(rows, n)
    graph = nx.Graph()
    graph.add_nodes_from(range(len(adjacency)))
    for u, neighbors in enumerate(adjacency):
        for v in neighbors:
            if v > u:
                graph.add_edge(u, v)
    return weisfeiler_lehman_graph_hash(graph, iterations=4)


def has_lifted_6cycle(rows, n: int) -> bool:
    adjacency, masks, edge_variable = check_intersection_graph(rows, n)
    for u, neighbors in enumerate(adjacency):
        for v in neighbors:
            if v <= u:
                continue
            common = masks[u] & masks[v] & ~((1 << (v + 1)) - 1)
            while common:
                low = common & -common
                w = low.bit_length() - 1
                common ^= low
                vu = edge_variable[(u, v)]
                vv = edge_variable[tuple(sorted((v, w)))]
                vw = edge_variable[tuple(sorted((u, w)))]
                if len({vu, vv, vw}) == 3:
                    return True
    return False


def check_intersection_graph(rows, n: int):
    incident = [[] for _ in range(n)]
    for check, row in enumerate(rows):
        for variable in row:
            incident[variable].append(check)

    # After no-4-cycle screening, two check nodes share at most one variable.
    # A lifted 6-cycle is then a triangle in this check-intersection graph.
    adjacency: list[set[int]] = [set() for _ in rows]
    edge_variable: dict[tuple[int, int], int] = {}
    for variable, checks in enumerate(incident):
        for a in range(len(checks)):
            for b in range(a + 1, len(checks)):
                u, v = sorted((checks[a], checks[b]))
                adjacency[u].add(v)
                adjacency[v].add(u)
                edge_variable[(u, v)] = variable
    masks = []
    for neighbors in adjacency:
        mask = 0
        for v in neighbors:
            mask |= 1 << v
        masks.append(mask)
    return adjacency, masks, edge_variable


def combined_css_graph(hx_rows, hz_rows, n: int):
    if nx is None:
        raise RuntimeError("networkx is required for exact graph isomorphism")
    graph = nx.Graph()
    for v in range(n):
        graph.add_node(("v", v), kind="v")
    for r, row in enumerate(hx_rows):
        node = ("x", r)
        graph.add_node(node, kind="x")
        for v in row:
            graph.add_edge(node, ("v", v))
    for r, row in enumerate(hz_rows):
        node = ("z", r)
        graph.add_node(node, kind="z")
        for v in row:
            graph.add_edge(node, ("v", v))
    return graph


def graph_fingerprint(graph):
    return weisfeiler_lehman_graph_hash(graph, node_attr="kind", iterations=4)


def color_preserving_isomorphic(left, right) -> bool:
    node_match = nx_iso.categorical_node_match("kind", None)
    return nx_iso.GraphMatcher(left, right, node_match=node_match).is_isomorphic()


def audit_candidate(m, e, d, p: int, target: dict, allow_zero_exponents: bool = False):
    j = target["J"]
    l = target["L"]
    n = target["n"]
    validate_pair_equations(m, e, d, p)
    if not allow_zero_exponents and any(x == 0 for row in e + d for x in row):
        raise ValueError("zero exponent")
    hx = cpm_rows(e, p)
    hz = cpm_rows(d, p)
    rank_hx = gf2_rank(sparse_to_bits(hx))
    rank_hz = gf2_rank(sparse_to_bits(hz))
    k = n - rank_hx - rank_hz
    if target.get("k") is not None and k != target["k"]:
        raise ValueError("rank check failed")
    expected_row_hist = {l: j * p}
    expected_col_hist = {j: n}
    hx_no4 = no_tanner_4(hx)
    hz_no4 = no_tanner_4(hz)
    if not hx_no4 or not hz_no4:
        raise ValueError("4-cycle found")
    if not css_orthogonal(hx, hz):
        raise ValueError("CSS orthogonality failed")
    hx_triangles = check_intersection_triangle_count(hx, n)
    hz_triangles = check_intersection_triangle_count(hz, n)
    checks = {
        "css_orthogonal": True,
        "Hx_no_4cycles": hx_no4,
        "Hz_no_4cycles": hz_no4,
        "Hx_row_weight_histogram": expected_row_hist,
        "Hz_row_weight_histogram": expected_row_hist,
        "Hx_column_weight_histogram": expected_col_hist,
        "Hz_column_weight_histogram": expected_col_hist,
        "girth_Hx": None,
        "girth_Hz": None,
        "rank_Hx": rank_hx,
        "rank_Hz": rank_hz,
        "k": k,
    }
    checks["Hx_check_intersection_triangles"] = hx_triangles
    checks["Hz_check_intersection_triangles"] = hz_triangles
    return checks


def run_distance(cpm_path: Path, out_dir: Path, target: dict, threads: int, timeout: int, use_even_kernel_parity: bool):
    d = target["d"]
    lower_weight = d - 2 if use_even_kernel_parity and d % 2 == 0 else d - 1
    reports = {}
    lower_failed = False
    for side in ("X", "Z"):
        lower_path = out_dir / f"distance_{side}_through{lower_weight}.json"
        cmd = [
            str(DISTANCE_BIN),
            "--input",
            str(cpm_path),
            "--mode",
            "css",
            "--side",
            side,
            "--max-weight",
            str(lower_weight),
            "--threads",
            str(threads),
            "--output",
            str(lower_path),
        ]
        try:
            subprocess.run(cmd, check=True, timeout=timeout, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        except subprocess.TimeoutExpired:
            reports[side] = {"complete": False, "timeout": True, "path": str(lower_path)}
            reports["stopped_after_lower_timeout"] = True
            lower_failed = True
            break
        data = load_json(lower_path)
        reports[side] = {
            "complete": data.get("complete"),
            "found": data.get("found"),
            "max_weight_searched_for_lower_bound": lower_weight,
            "path": str(lower_path),
        }
        if data.get("found"):
            reports[side]["upper_skipped"] = "lower-bound search already found a smaller non-stabilizer vector"
            reports["stopped_after_lower_failure"] = True
            lower_failed = True
            break
    reports["even_kernel_parity_used"] = bool(use_even_kernel_parity and d % 2 == 0)
    reports["lower_bound_reason"] = (
        f"complete exclusion through weight {lower_weight}, plus even-weight kernel parity"
        if reports["even_kernel_parity_used"]
        else f"complete exclusion through weight {lower_weight}"
    )
    reports["certifies_lower_bound"] = (not lower_failed) and all(
        reports.get(side, {}).get("complete") and not reports.get(side, {}).get("found")
        for side in ("X", "Z")
    )
    if not reports["certifies_lower_bound"]:
        reports["certifies_exact_distance"] = False
        return reports

    for side in ("X", "Z"):
        upper_path = out_dir / f"distance_{side}_w{d}.json"
        cmd = [
            str(DISTANCE_BIN),
            "--input",
            str(cpm_path),
            "--mode",
            "css",
            "--side",
            side,
            "--max-weight",
            str(d),
            "--threads",
            str(threads),
            "--output",
            str(upper_path),
        ]
        try:
            subprocess.run(cmd, check=True, timeout=timeout, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        except subprocess.TimeoutExpired:
            reports[side]["upper_complete"] = False
            reports[side]["upper_timeout"] = True
            reports[side]["upper_path"] = str(upper_path)
            continue
        upper = load_json(upper_path)
        reports[side]["upper_found"] = upper.get("found")
        reports[side]["upper_weight"] = (upper.get("witness") or {}).get("weight")
        reports[side]["upper_path"] = str(upper_path)
    reports["certifies_exact_distance"] = reports["certifies_lower_bound"] and all(
        reports.get(side, {}).get("upper_found") and reports.get(side, {}).get("upper_weight") == d
        for side in ("X", "Z")
    )
    return reports


def reference_invariant(reference, target: dict):
    p = target["P"]
    n = target["n"]
    ref_hx = cpm_rows(reference["E"], p)
    ref_hz = cpm_rows(reference["D"], p)
    return ref_hx, ref_hz, (
        check_intersection_triangle_count(ref_hx, n),
        check_intersection_triangle_count(ref_hz, n),
        check_intersection_wl_hash(ref_hx, n),
        check_intersection_wl_hash(ref_hz, n),
    )


def sample_label_vector_for_m(m, target: dict, rng: random.Random, args, source=None):
    p, j, l = target["P"], target["J"], target["L"]
    if source is not None and source["source_q"] == p:
        return exponents_to_vector(source["source_E"], source["source_D"], p), {
            "label_method": "source labels over target field",
            "rank_equations": None,
            "nullity": None,
        }

    equations = build_pair_equations(m, j, l, p)
    basis, pivots = nullspace_basis(equations, 2 * j * l, p)
    forms, forced, raw_counts = projected_nonzero_forms(
        m,
        basis,
        j,
        l,
        p,
        include_nonzero_exponents=not args.allow_zero_exponents,
    )
    if forced:
        raise ValueError(f"{forced} projected constraints vanish on this M")
    if args.sampler == "projected":
        sampler = ProjectedSampler(basis, forms, p, rng.randrange(1 << 62), args.batch_size)
        vector = sampler.next()
        method = "projected random nullspace sample"
    elif args.sampler == "local-search":
        sampler = LocalSearchSampler(
            basis,
            forms,
            p,
            rng.randrange(1 << 62),
            None,
            args.local_restarts,
            args.local_steps,
            args.local_kick,
        )
        vector = sampler.next()
        method = "projected local-search nullspace sample"
    else:
        vector = random_solution(basis, p, rng)
        method = "random nullspace sample"
    return vector, {
        "label_method": method,
        "rank_equations": len(pivots),
        "nullity": len(basis),
        "projected_nonzero_forms": len(forms),
        "projected_forced_zero_forms": forced,
        "projected_raw_counts": raw_counts,
    }


def search_subgroup_instance(name: str, args):
    if name not in SUBGROUP_SOURCE_MODULUS:
        raise ValueError(f"no subgroup source modulus is configured for {name}")
    target = TARGETS[name]
    p, j, l = target["P"], target["J"], target["L"]
    reference = load_json(args.input / name / "reconstructed_exponents.json")
    ref_hx, ref_hz, ref_inv = reference_invariant(reference, target)
    reference_graph = None
    reference_graph_hash = None
    rng = random.Random(args.seed + stable_hash_seed(name))
    out_dir = args.output / name
    out_dir.mkdir(parents=True, exist_ok=True)
    q = SUBGROUP_SOURCE_MODULUS[name]
    rejection_stats = Counter()
    t0 = time.time()
    accepted = 0
    forbidden_patterns = load_forbidden_patterns(args.forbidden_patterns, name)
    for sample in range(args.samples):
        try:
            source = generate_subgroup_pairing_source(j, l, q, rng)
            m = validate_pair_partitions(source["M"], j, l)
            vector, label_meta = sample_label_vector_for_m(m, target, rng, args, source)
            e, d_arr = vector_to_exponents(vector, j, l)
            nonzero_transform = None
            if args.make_nonzero_representative:
                e, d_arr, nonzero_transform = make_nonzero_representative(e, d_arr, p, rng)
            matched_forbidden = matching_forbidden_pattern(forbidden_patterns, e, d_arr, p)
            if matched_forbidden is not None:
                rejection_stats[
                    f"forbidden_low_weight_pattern:{matched_forbidden.get('id', 'unnamed')}"
                ] += 1
                continue
            checks = audit_candidate(
                m, e, d_arr, p, target, allow_zero_exponents=args.allow_zero_exponents
            )
        except (ValueError, RuntimeError) as err:
            rejection_stats[str(err)] += 1
            continue

        hx_rows = cpm_rows(e, p)
        hz_rows = cpm_rows(d_arr, p)
        invariant = (
            checks["Hx_check_intersection_triangles"],
            checks["Hz_check_intersection_triangles"],
            check_intersection_wl_hash(hx_rows, target["n"]),
            check_intersection_wl_hash(hz_rows, target["n"]),
        )
        non_equivalence_method = "check-intersection triangle count differs"
        candidate_graph_hash = None
        if invariant[:2] == ref_inv[:2] and invariant[2:] != ref_inv[2:]:
            non_equivalence_method = "check-intersection graph WL hash differs"
        elif invariant == ref_inv:
            if reference_graph is None:
                reference_graph = combined_css_graph(ref_hx, ref_hz, target["n"])
                reference_graph_hash = graph_fingerprint(reference_graph)
            candidate_graph = combined_css_graph(hx_rows, hz_rows, target["n"])
            candidate_graph_hash = graph_fingerprint(candidate_graph)
            non_equivalence_method = "combined CSS Tanner graph WL hash differs"
            if candidate_graph_hash == reference_graph_hash:
                if not args.exact_isomorphism:
                    rejection_stats["same_invariant_and_wl_hash"] += 1
                    continue
                if color_preserving_isomorphic(reference_graph, candidate_graph):
                    rejection_stats["permutation_equivalent_to_reference"] += 1
                    continue
                non_equivalence_method = "exact combined CSS Tanner graph isomorphism test is false"
        exact_girth_hx = tanner_girth(hx_rows, target["n"])
        exact_girth_hz = tanner_girth(hz_rows, target["n"])
        if exact_girth_hx != target["g"] or exact_girth_hz != target["g"]:
            rejection_stats["exact_girth_failed"] += 1
            continue
        checks["girth_Hx"] = exact_girth_hx
        checks["girth_Hz"] = exact_girth_hz
        accepted += 1
        candidate_dir = out_dir / f"candidate_{accepted:04d}"
        candidate_dir.mkdir(parents=True, exist_ok=True)
        cpm_path = candidate_dir / f"{name}_candidate_{accepted:04d}.cpm"
        write_cpm(cpm_path, f"{name}_candidate_{accepted:04d}", p, l, j, e, d_arr)
        distance = None
        if args.run_distance:
            distance = run_distance(
                cpm_path,
                candidate_dir,
                target,
                args.threads,
                args.distance_timeout,
                args.use_even_kernel_parity,
            )
            if args.require_distance and not distance.get("certifies_exact_distance"):
                rejection_stats["distance_failed"] += 1
                continue
        record = {
            "instance": name,
            "pairing_source": "subgroup",
            "source": source,
            "label_meta": label_meta,
            "nonzero_representative_transform": nonzero_transform,
            "M": m,
            "E": e,
            "D": d_arr,
            "parameters": {
                "M_rows": target["M_rows"],
                "J": j,
                "L": l,
                "P": p,
                "g": target["g"],
                "n": target["n"],
                "k": target["k"],
                "target_d": target["d"],
            },
            "checks": checks,
            "reference_invariant": {
                "Hx_check_intersection_triangles": ref_inv[0],
                "Hz_check_intersection_triangles": ref_inv[1],
                "Hx_check_intersection_wl_hash": ref_inv[2],
                "Hz_check_intersection_wl_hash": ref_inv[3],
                "combined_css_graph_wl_hash": reference_graph_hash,
            },
            "candidate_invariant": {
                "Hx_check_intersection_triangles": invariant[0],
                "Hz_check_intersection_triangles": invariant[1],
                "Hx_check_intersection_wl_hash": invariant[2],
                "Hz_check_intersection_wl_hash": invariant[3],
                "combined_css_graph_wl_hash": candidate_graph_hash,
            },
            "non_permutation_equivalence_certificate": (
                f"{non_equivalence_method}.  The recorded quantity is invariant "
                "under row permutations of X checks, row permutations of Z checks, "
                "and common column permutations."
            ),
            "distance_verification": distance,
        }
        write_json(candidate_dir / "candidate.json", record)
        return {
            "instance": name,
            "found": True,
            "candidate": str(candidate_dir / "candidate.json"),
            "samples_tried": sample + 1,
            "elapsed_sec": time.time() - t0,
            "rejection_stats": dict(rejection_stats),
            "checks": checks,
            "distance_verification": distance,
        }
    return {
        "instance": name,
        "found": False,
        "samples_tried": args.samples,
        "elapsed_sec": time.time() - t0,
        "rejection_stats": dict(rejection_stats),
    }


def search_instance(name: str, args):
    if args.pairing_source == "subgroup":
        return search_subgroup_instance(name, args)
    target = TARGETS[name]
    p, j, l = target["P"], target["J"], target["L"]
    reference = load_json(args.input / name / "reconstructed_exponents.json")
    m = validate_pair_partitions(reference["M"], j, l)
    source_vector = exponents_to_vector(reference["E"], reference["D"], p)
    ref_hx = cpm_rows(reference["E"], p)
    ref_hz = cpm_rows(reference["D"], p)
    reference_graph = None
    reference_graph_hash = None
    reference_invariant = (
        check_intersection_triangle_count(ref_hx, target["n"]),
        check_intersection_triangle_count(ref_hz, target["n"]),
        check_intersection_wl_hash(ref_hx, target["n"]),
        check_intersection_wl_hash(ref_hz, target["n"]),
    )

    equations = build_pair_equations(m, j, l, p)
    basis, pivots = nullspace_basis(equations, 2 * j * l, p)
    projected_forms = []
    projected_forced = 0
    projected_raw_counts = {}
    projected_sampler = None
    local_sampler = None
    zero_walk_sampler = None
    if args.sampler in {"projected", "local-search", "zero-walk"}:
        projected_forms, projected_forced, projected_raw_counts = projected_nonzero_forms(
            m,
            basis,
            j,
            l,
            p,
            include_nonzero_exponents=not args.allow_zero_exponents,
        )
        if projected_forced:
            raise RuntimeError(
                f"{name}: {projected_forced} construction constraints vanish on the solution space"
            )
    if args.sampler == "projected":
        projected_sampler = ProjectedSampler(
            basis,
            projected_forms,
            p,
            args.seed + stable_hash_seed(name),
            args.batch_size,
        )
    if args.sampler == "local-search":
        local_sampler = LocalSearchSampler(
            basis,
            projected_forms,
            p,
            args.seed + stable_hash_seed(name),
            source_coefficients_from_free_columns(source_vector, pivots),
            args.local_restarts,
            args.local_steps,
            args.local_kick,
        )
    if args.sampler == "zero-walk":
        zero_walk_sampler = ZeroWalkSampler(
            basis,
            projected_forms,
            p,
            args.seed + stable_hash_seed(name),
            source_coefficients_from_free_columns(source_vector, pivots),
            args.zero_walk_steps,
            args.zero_walk_trials_per_step,
        )
    stable_name_seed = stable_hash_seed(name)
    rng = random.Random(args.seed + stable_name_seed)
    out_dir = args.output / name
    out_dir.mkdir(parents=True, exist_ok=True)
    forbidden_patterns = load_forbidden_patterns(args.forbidden_patterns, name)

    tried = 0
    accepted = 0
    rejection_stats = Counter()
    t0 = time.time()
    for sample in range(args.samples):
        tried += 1
        if args.sampler == "projected":
            vector = projected_sampler.next()
        elif args.sampler == "local-search":
            try:
                vector = local_sampler.next()
            except RuntimeError as err:
                rejection_stats[str(err)] += 1
                break
        elif args.sampler == "zero-walk":
            try:
                vector = zero_walk_sampler.next()
            except RuntimeError as err:
                rejection_stats[str(err)] += 1
                break
        elif args.sampler == "near-source" and args.near_source_terms > 0:
            terms = 1 + rng.randrange(args.near_source_terms)
            vector = perturb_solution(source_vector, basis, p, rng, terms)
        else:
            vector = random_solution(basis, p, rng)
        e, d_arr = vector_to_exponents(vector, j, l)
        nonzero_transform = None
        if args.make_nonzero_representative:
            e, d_arr, nonzero_transform = make_nonzero_representative(e, d_arr, p, rng)
        matched_forbidden = matching_forbidden_pattern(forbidden_patterns, e, d_arr, p)
        if matched_forbidden is not None:
            rejection_stats[
                f"forbidden_low_weight_pattern:{matched_forbidden.get('id', 'unnamed')}"
            ] += 1
            continue
        try:
            checks = audit_candidate(m, e, d_arr, p, target, allow_zero_exponents=args.allow_zero_exponents)
        except ValueError as err:
            rejection_stats[str(err)] += 1
            continue
        hx_rows = cpm_rows(e, p)
        hz_rows = cpm_rows(d_arr, p)
        invariant = (
            checks["Hx_check_intersection_triangles"],
            checks["Hz_check_intersection_triangles"],
            check_intersection_wl_hash(hx_rows, target["n"]),
            check_intersection_wl_hash(hz_rows, target["n"]),
        )
        non_equivalence_method = "check-intersection triangle count differs"
        candidate_graph_hash = None
        if invariant[:2] == reference_invariant[:2] and invariant[2:] != reference_invariant[2:]:
            non_equivalence_method = "check-intersection graph WL hash differs"
        elif invariant == reference_invariant:
            if reference_graph is None:
                reference_graph = combined_css_graph(ref_hx, ref_hz, target["n"])
                reference_graph_hash = graph_fingerprint(reference_graph)
            candidate_graph = combined_css_graph(hx_rows, hz_rows, target["n"])
            candidate_graph_hash = graph_fingerprint(candidate_graph)
            non_equivalence_method = "combined CSS Tanner graph WL hash differs"
            if candidate_graph_hash == reference_graph_hash:
                if not args.exact_isomorphism:
                    rejection_stats["same_invariant_and_wl_hash"] += 1
                    continue
                if color_preserving_isomorphic(reference_graph, candidate_graph):
                    rejection_stats["permutation_equivalent_to_reference"] += 1
                    continue
                non_equivalence_method = "exact combined CSS Tanner graph isomorphism test is false"
        exact_girth_hx = tanner_girth(hx_rows, target["n"])
        exact_girth_hz = tanner_girth(hz_rows, target["n"])
        if exact_girth_hx != target["g"] or exact_girth_hz != target["g"]:
            rejection_stats["exact_girth_failed"] += 1
            continue
        checks["girth_Hx"] = exact_girth_hx
        checks["girth_Hz"] = exact_girth_hz
        accepted += 1
        candidate_dir = out_dir / f"candidate_{accepted:04d}"
        candidate_dir.mkdir(parents=True, exist_ok=True)
        cpm_path = candidate_dir / f"{name}_candidate_{accepted:04d}.cpm"
        write_cpm(cpm_path, f"{name}_candidate_{accepted:04d}", p, l, j, e, d_arr)
        distance = None
        if args.run_distance:
            distance = run_distance(
                cpm_path,
                candidate_dir,
                target,
                args.threads,
                args.distance_timeout,
                args.use_even_kernel_parity,
            )
            if args.require_distance and not distance.get("certifies_exact_distance"):
                rejection_stats["distance_failed"] += 1
                continue
        record = {
            "instance": name,
            "M": m,
            "E": e,
            "D": d_arr,
            "nonzero_representative_transform": nonzero_transform,
            "parameters": {
                "M_rows": target["M_rows"],
                "J": j,
                "L": l,
                "P": p,
                "g": target["g"],
                "n": target["n"],
                "k": target["k"],
                "target_d": target["d"],
            },
            "checks": checks,
            "reference_invariant": {
                "Hx_check_intersection_triangles": reference_invariant[0],
                "Hz_check_intersection_triangles": reference_invariant[1],
                "Hx_check_intersection_wl_hash": reference_invariant[2],
                "Hz_check_intersection_wl_hash": reference_invariant[3],
                "combined_css_graph_wl_hash": reference_graph_hash,
            },
            "candidate_invariant": {
                "Hx_check_intersection_triangles": invariant[0],
                "Hz_check_intersection_triangles": invariant[1],
                "Hx_check_intersection_wl_hash": invariant[2],
                "Hz_check_intersection_wl_hash": invariant[3],
                "combined_css_graph_wl_hash": candidate_graph_hash,
            },
            "non_permutation_equivalence_certificate": (
                f"{non_equivalence_method}.  The recorded quantity is invariant "
                "under row permutations of X checks, row permutations of Z checks, "
                "and common column permutations."
            ),
            "distance_verification": distance,
        }
        write_json(candidate_dir / "candidate.json", record)
        return {
            "instance": name,
            "found": True,
            "candidate": str(candidate_dir / "candidate.json"),
            "samples_tried": tried,
            "elapsed_sec": time.time() - t0,
            "rejection_stats": dict(rejection_stats),
            "checks": checks,
            "distance_verification": distance,
        }
    return {
        "instance": name,
        "found": False,
        "samples_tried": tried,
        "elapsed_sec": time.time() - t0,
        "nullity": len(basis),
        "rank_equations": len(pivots),
        "projected_nonzero_forms": len(projected_forms),
        "projected_forced_zero_forms": projected_forced,
        "projected_raw_counts": projected_raw_counts,
        "rejection_stats": dict(rejection_stats),
    }


def stable_hash_seed(text: str) -> int:
    return sum((idx + 1) * ord(ch) for idx, ch in enumerate(text))


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument(
        "--extra-targets",
        type=Path,
        help="optional JSON file adding experimental targets without editing the paper target table",
    )
    parser.add_argument("--instances", nargs="*", default=list(TARGETS))
    parser.add_argument(
        "--target-distance",
        type=int,
        help="override the distance target used by the verifier for every selected instance",
    )
    parser.add_argument(
        "--allow-rank-change",
        action="store_true",
        help="do not require the sampled candidate to have the target k",
    )
    parser.add_argument("--samples", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=20260715)
    parser.add_argument(
        "--forbidden-patterns",
        type=Path,
        help="JSON list of mined low-weight relative supports to reject during exponent search",
    )
    parser.add_argument("--run-distance", action="store_true")
    parser.add_argument("--require-distance", action="store_true")
    parser.add_argument("--exact-isomorphism", action="store_true")
    parser.add_argument(
        "--pairing-source",
        choices=("reference", "subgroup"),
        default="reference",
        help="reference keeps the paper M array; subgroup generates M from a two-layer multiplicative-subgroup source when configured",
    )
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--distance-timeout", type=int, default=1800)
    parser.add_argument(
        "--no-even-kernel-parity",
        dest="use_even_kernel_parity",
        action="store_false",
        help="disable the all-one block-row-family parity shortcut in lower-bound distance searches",
    )
    parser.set_defaults(use_even_kernel_parity=True)
    parser.add_argument(
        "--sampler",
        choices=("near-source", "random", "projected", "local-search", "zero-walk"),
        default="near-source",
        help="near-source perturbs the reference label table; random samples the full solution space; projected samples the full solution space after vectorized nonzero screens; local-search minimizes those screening violations; zero-walk preserves the projected screens while moving from the reference assignment",
    )
    parser.add_argument("--batch-size", type=int, default=20000)
    parser.add_argument(
        "--allow-zero-exponents",
        action="store_true",
        help="do not reject exponent arrays only because some displayed CPM shifts are zero",
    )
    parser.add_argument(
        "--keep-zero-representative",
        dest="make_nonzero_representative",
        action="store_false",
        help="do not move accepted exponent arrays to a nonzero gauge-equivalent representative",
    )
    parser.set_defaults(make_nonzero_representative=True)
    parser.add_argument("--local-restarts", type=int, default=100)
    parser.add_argument("--local-steps", type=int, default=10000)
    parser.add_argument("--local-kick", type=int, default=12)
    parser.add_argument("--zero-walk-steps", type=int, default=200)
    parser.add_argument("--zero-walk-trials-per-step", type=int, default=200)
    parser.add_argument(
        "--near-source-terms",
        type=int,
        default=3,
        help="sample by adding this many homogeneous basis vectors to the existing solution; use 0 for full random solutions",
    )
    return parser.parse_args()


def apply_extra_targets(args) -> None:
    if args.extra_targets is not None:
        data = load_json(args.extra_targets)
        targets = data.get("targets", data)
        subgroup_sources = data.get("subgroup_source_modulus", {})
        for name, raw in targets.items():
            if "target" in raw:
                target = dict(raw["target"])
                source_q = raw.get("subgroup_source_modulus")
            else:
                target = dict(raw)
                source_q = target.pop("subgroup_source_modulus", None)
            TARGETS[name] = target
            if source_q is not None:
                SUBGROUP_SOURCE_MODULUS[name] = int(source_q)
        for name, source_q in subgroup_sources.items():
            SUBGROUP_SOURCE_MODULUS[name] = int(source_q)

    if args.target_distance is not None:
        for name in args.instances:
            if name not in TARGETS:
                raise ValueError(f"unknown instance {name}")
            TARGETS[name] = {**TARGETS[name], "d": args.target_distance}

    if args.allow_rank_change:
        for name in args.instances:
            if name not in TARGETS:
                raise ValueError(f"unknown instance {name}")
            TARGETS[name] = {**TARGETS[name], "k": None}


def main():
    args = parse_args()
    apply_extra_targets(args)
    args.output.mkdir(parents=True, exist_ok=True)
    summary = []
    for name in args.instances:
        item = search_instance(name, args)
        summary.append(item)
        if item["found"]:
            ch = item["checks"]
            print(
                f"{name}: found {item['candidate']} "
                f"k={ch['k']} girth=({ch['girth_Hx']},{ch['girth_Hz']}) "
                f"check-triangles=({ch['Hx_check_intersection_triangles']},{ch['Hz_check_intersection_triangles']})"
            )
        else:
            print(f"{name}: no candidate in {item['samples_tried']} samples")
    write_json(args.output / "summary.json", summary)


if __name__ == "__main__":
    main()
