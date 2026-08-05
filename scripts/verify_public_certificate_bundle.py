#!/usr/bin/env python3
"""Independently verify a published exact-distance certificate bundle."""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
import tarfile
import tempfile
from collections import defaultdict
from pathlib import Path, PurePosixPath
from typing import Any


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


CPM_SCHEMAS = {
    "cpm-distance-certificate-v1": 0,
    "cpm-distance-branch-certificate-v1": 1,
    "cpm-distance-branch2-certificate-v1": 2,
    "cpm-distance-branch3-certificate-v1": 3,
    "cpm-distance-branch4-certificate-v1": 4,
    "cpm-distance-branch5-certificate-v1": 5,
    "cpm-distance-branch6-certificate-v1": 6,
}
LEVELS = ("root", "branch", "branch2", "branch3", "branch4", "branch5", "branch6")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def bits_from_binary_rows(matrix: Any) -> list[int]:
    import numpy as np

    return [sum(1 << int(q) for q in np.flatnonzero(row)) for row in matrix]


class MatrixContext:
    def __init__(
        self,
        *,
        name: str,
        p: int,
        ell: int,
        ex: list[list[int]],
        ez: list[list[int]],
        hx_bits: list[int],
        hz_bits: list[int],
        path: Path,
    ) -> None:
        self.name = name
        self.p = p
        self.ell = ell
        self.ex = ex
        self.ez = ez
        self.hx_bits = hx_bits
        self.hz_bits = hz_bits
        self.hx_basis = gf2_basis(hx_bits)
        self.hz_basis = gf2_basis(hz_bits)
        self.n = p * ell
        self.k = self.n - len(self.hx_basis) - len(self.hz_basis)
        self.x_kernel_even = in_span((1 << self.n) - 1, self.hz_basis)
        self.z_kernel_even = in_span((1 << self.n) - 1, self.hx_basis)
        self.path = path
        self.path_sha256 = sha256(path)
        if any(popcount(left & right) % 2 for left in hx_bits for right in hz_bits):
            raise AssertionError(f"{path}: H_X H_Z^T is nonzero")

    @classmethod
    def from_path(cls, path: Path, code: list[int]) -> "MatrixContext":
        if path.suffix.lower() != ".npz":
            name, p, ell, ex, ez = read_instance(path)
            return cls(
                name=name,
                p=p,
                ell=ell,
                ex=ex,
                ez=ez,
                hx_bits=row_bits(lifted_rows(ex, p, ell)),
                hz_bits=row_bits(lifted_rows(ez, p, ell)),
                path=path,
            )

        try:
            import numpy as np
        except ImportError as error:
            raise SystemExit("NumPy is required to verify an NPZ fixed input") from error
        with np.load(path, allow_pickle=False) as source:
            hx = source["Hx"]
            hz = source["Hz"]
            ex_array = source["E_x"]
            ez_array = source["E_z"]
            p = int(source["P"])
            ell = int(source["L"])
            if hx.ndim != 2 or hz.ndim != 2 or hx.shape[1] != hz.shape[1]:
                raise AssertionError(f"{path}: incompatible Hx/Hz shapes")
            if not np.all((hx == 0) | (hx == 1)) or not np.all((hz == 0) | (hz == 1)):
                raise AssertionError(f"{path}: nonbinary Hx/Hz")
            if int(source["n"]) != p * ell or hx.shape[1] != p * ell:
                raise AssertionError(f"{path}: inconsistent NPZ lift size")
            ex = [[int(value) for value in row] for row in ex_array]
            ez = [[int(value) for value in row] for row in ez_array]
            hx_bits = bits_from_binary_rows(hx)
            hz_bits = bits_from_binary_rows(hz)

        def slot_major_rows(exponents: list[list[int]]) -> list[int]:
            return [
                sum(
                    1 << (column * p + ((row_lift - exponent) % p))
                    for column, exponent in enumerate(base_row)
                )
                for base_row in exponents
                for row_lift in range(p)
            ]

        if hx_bits != slot_major_rows(ex) or hz_bits != slot_major_rows(ez):
            raise AssertionError(f"{path}: E_x/E_z do not reconstruct Hx/Hz")
        return cls(
            name=f"qc_{code[0]}_{code[1]}_{code[2]}",
            p=p,
            ell=ell,
            ex=ex,
            ez=ez,
            hx_bits=hx_bits,
            hz_bits=hz_bits,
            path=path,
        )


def verify_cpm_certificate(
    context: MatrixContext, certificate: dict[str, Any], label: str
) -> dict[str, Any]:
    schema = certificate.get("schema")
    if schema not in CPM_SCHEMAS:
        raise AssertionError(f"{label}: unsupported CPM certificate schema {schema!r}")
    depth = CPM_SCHEMAS[schema]
    if certificate.get("instance") != context.name:
        raise AssertionError(f"{label}: instance mismatch")
    if certificate.get("mode") != "css" or certificate.get("side") not in {"X", "Z"}:
        raise AssertionError(f"{label}: unsupported mode or side")
    if certificate.get("n") != context.n or certificate.get("P") != context.p:
        raise AssertionError(f"{label}: lift metadata mismatch")
    if certificate.get("base_columns") != context.ell:
        raise AssertionError(f"{label}: base-column mismatch")

    side = certificate["side"]
    checks = context.hz_bits if side == "X" else context.hx_bits
    stabilizer_basis = context.hx_basis if side == "X" else context.hz_basis
    stabilizer_rows = len(context.hx_bits) if side == "X" else len(context.hz_bits)
    even_kernel = context.x_kernel_even if side == "X" else context.z_kernel_even
    if certificate.get("check_rows") != len(checks):
        raise AssertionError(f"{label}: check-row count mismatch")
    if certificate.get("stabilizer_rows") != stabilizer_rows:
        raise AssertionError(f"{label}: stabilizer-row count mismatch")

    max_weight = certificate.get("max_weight")
    if not isinstance(max_weight, int) or max_weight < 0:
        raise AssertionError(f"{label}: invalid max weight")
    reported_even = certificate.get("kernel_even_weight", False)
    if reported_even and not even_kernel:
        raise AssertionError(f"{label}: false even-kernel claim")
    effective = max_weight - (1 if reported_even and max_weight % 2 else 0)
    if certificate.get("effective_max_weight", max_weight) != effective:
        raise AssertionError(f"{label}: effective max-weight mismatch")
    if certificate.get("qc_root_reduction") and not certificate.get("found"):
        if max_weight >= context.p:
            raise AssertionError(f"{label}: invalid QC root reduction")

    coordinate = None
    root_range = None
    counts: dict[str, int] = {}
    if depth == 0:
        start, end = certificate.get("root_start"), certificate.get("root_end")
        if not isinstance(start, int) or not isinstance(end, int) or not 0 <= start <= end <= context.ell:
            raise AssertionError(f"{label}: invalid root range")
        root_range = (start, end)
        if certificate.get("completed_roots") != list(range(start, end)):
            raise AssertionError(f"{label}: incomplete root coverage")
    else:
        values = []
        for index, level in enumerate(LEVELS[: depth + 1]):
            start = certificate.get(f"{level}_start")
            end = certificate.get(f"{level}_end")
            count = context.ell if index == 0 else certificate.get(f"{level}_count")
            if not isinstance(count, int) or not isinstance(start, int):
                raise AssertionError(f"{label}: invalid {level} metadata")
            if end != start + 1 or not 0 <= start < count:
                raise AssertionError(f"{label}: invalid {level} range")
            counts[f"{level}_count"] = count
            values.append(start)
        coordinate = tuple(values)
        if certificate.get("completed_roots") != [coordinate[0]]:
            raise AssertionError(f"{label}: incomplete root coverage")

    if certificate.get("complete") is not True or certificate.get("found") is not False:
        raise AssertionError(f"{label}: timeout/incomplete/witness result is not a lower proof")
    return {
        "context": context.name,
        "side": side,
        "max_weight": max_weight,
        "depth": depth,
        "coordinate": coordinate,
        "root_range": root_range,
        "counts": counts,
        "label": label,
    }


def coverage_complete(records: list[dict[str, Any]], ell: int) -> bool:
    direct_roots: set[int] = set()
    exact_coordinates: set[tuple[int, ...]] = set()
    for record in records:
        if record["depth"] == 0:
            direct_roots.update(range(*record["root_range"]))
        else:
            exact_coordinates.add(record["coordinate"])

    def covered(prefix: tuple[int, ...]) -> bool:
        if len(prefix) == 1 and prefix[0] in direct_roots:
            return True
        if prefix in exact_coordinates:
            return True
        descendants = [
            record for record in records
            if record["coordinate"] is not None
            and len(record["coordinate"]) > len(prefix)
            and record["coordinate"][: len(prefix)] == prefix
        ]
        if not descendants or len(prefix) >= len(LEVELS):
            return False
        count_field = f"{LEVELS[len(prefix)]}_count"
        counts = {record["counts"].get(count_field) for record in descendants}
        if len(counts) != 1 or None in counts:
            return False
        count = next(iter(counts))
        return all(covered(prefix + (child,)) for child in range(count))

    return all(covered((root,)) for root in range(ell))


def mapped_rows(rows: list[int], column_map: list[int]) -> set[int]:
    images = set()
    for row in rows:
        image = 0
        value = row
        while value:
            low = value & -value
            coordinate = low.bit_length() - 1
            image ^= 1 << column_map[coordinate]
            value ^= low
        images.add(image)
    return images


def verify_affine_transfer(
    root: Path, artifacts: list[dict[str, Any]], contexts: dict[str, MatrixContext]
) -> set[str]:
    verified_contexts = set()
    for artifact in artifacts:
        if artifact["role"] != "xz_transfer" or not artifact["path"].endswith(".json"):
            continue
        payload = json.loads((root / artifact["path"]).read_text(encoding="utf-8"))
        if payload.get("schema") != "cpm-css-xz-affine-isomorphism-v1":
            continue
        context = contexts.get(payload.get("instance"))
        if context is None:
            continue
        for mapping in payload.get("maps", []):
            column_map = mapping.get("verified", {}).get("column_map")
            if not isinstance(column_map, list) or len(column_map) != context.n:
                continue
            if sorted(column_map) != list(range(context.n)):
                continue
            if mapped_rows(context.hx_bits, column_map) != set(context.hz_bits):
                continue
            if mapped_rows(context.hz_bits, column_map) != set(context.hx_bits):
                continue
            verified_contexts.add(context.name)
            break
    return verified_contexts


def verify_randomized_equivalence(
    root: Path,
    artifacts: list[dict[str, Any]],
    contexts: dict[str, MatrixContext],
    primary: MatrixContext,
) -> set[str]:
    connected = {primary.name}
    hash_to_path = {artifact["sha256"]: root / artifact["path"] for artifact in artifacts}
    for artifact in artifacts:
        if artifact["role"] != "coordinate_equivalence" or not artifact["path"].endswith(".json"):
            continue
        proof = json.loads((root / artifact["path"]).read_text(encoding="utf-8"))
        if proof.get("schema") != "randomized-cpm-equivalence-verification-v1":
            continue
        if proof.get("fixed_input_sha256") != primary.path_sha256:
            continue
        source_path = hash_to_path.get(proof.get("source_cpm_sha256"))
        construction_path = hash_to_path.get(proof.get("construction_sha256"))
        if source_path is None or construction_path is None:
            continue
        source_context = next(
            (context for context in contexts.values() if context.path == source_path), None
        )
        if source_context is None:
            continue
        construction = json.loads(construction_path.read_text(encoding="utf-8"))
        shifts = construction.get("random_row_and_column_shifts", {})
        alpha = shifts.get("alpha")
        beta = shifts.get("beta")
        tau = shifts.get("tau")
        if not all(isinstance(values, list) for values in (alpha, beta, tau)):
            continue
        if construction.get("instance") != primary.name:
            continue
        if construction.get("E") != primary.ex or construction.get("D") != primary.ez:
            continue
        if len(alpha) != len(primary.ex) or len(beta) != len(primary.ez) or len(tau) != primary.ell:
            continue
        source_ex = [
            [(value - alpha[row] - tau[column]) % primary.p
             for column, value in enumerate(primary.ex[row])]
            for row in range(len(primary.ex))
        ]
        source_ez = [
            [(value - beta[row] - tau[column]) % primary.p
             for column, value in enumerate(primary.ez[row])]
            for row in range(len(primary.ez))
        ]
        if source_ex != source_context.ex or source_ez != source_context.ez:
            continue
        column_map = [0] * primary.n
        for fiber in range(primary.p):
            for column in range(primary.ell):
                source_q = primary.ell * fiber + column
                target_fiber = (fiber - tau[column]) % primary.p
                column_map[source_q] = primary.ell * target_fiber + column
        if sorted(column_map) != list(range(primary.n)):
            continue
        if mapped_rows(source_context.hx_bits, column_map) != set(primary.hx_bits):
            continue
        if mapped_rows(source_context.hz_bits, column_map) != set(primary.hz_bits):
            continue
        connected.add(source_context.name)
    return connected


def verify_upper_bound(
    primary: MatrixContext, vectors_path: Path, expected_weight: int
) -> int:
    payload = json.loads(vectors_path.read_text(encoding="utf-8"))
    vectors = payload.get("vectors")
    if not isinstance(vectors, list) or not vectors:
        raise AssertionError("normalized upper logical vector list is empty")
    for item in vectors:
        side = item.get("side")
        support = item.get("support")
        if side not in {"X", "Z"} or not isinstance(support, list):
            raise AssertionError("malformed normalized upper logical vector")
        if support != sorted(set(support)) or len(support) != expected_weight:
            raise AssertionError("upper logical support/weight mismatch")
        if any(not isinstance(q, int) or not 0 <= q < primary.n for q in support):
            raise AssertionError("upper logical coordinate outside fixed input")
        vector = sum(1 << q for q in support)
        checks = primary.hz_bits if side == "X" else primary.hx_bits
        stabilizer = primary.hx_basis if side == "X" else primary.hz_basis
        if any(popcount(vector & row) % 2 for row in checks):
            raise AssertionError("upper logical has nonzero syndrome")
        if in_span(vector, stabilizer):
            raise AssertionError("upper logical lies in opposite stabilizer row space")
    return len(vectors)


def verify_distance_two_payload(
    root: Path, artifacts: list[dict[str, Any]], primary: MatrixContext
) -> bool:
    reports = []
    for artifact in artifacts:
        if artifact["role"] != "lower_certificate" or not artifact["path"].endswith(".json"):
            continue
        payload = json.loads((root / artifact["path"]).read_text(encoding="utf-8"))
        if payload.get("schema") == "css-distance-through-one-exhaustive-certificate-v1":
            reports.append(payload)
    if len(reports) != 1:
        return False
    report = reports[0]
    if report.get("input_sha256") != primary.path_sha256 or report.get("verification_passed") is not True:
        return False
    for side, checks, stabilizer in (
        ("X", primary.hz_bits, primary.hx_basis),
        ("Z", primary.hx_bits, primary.hz_basis),
    ):
        logical = []
        for coordinate in range(primary.n):
            vector = 1 << coordinate
            if all(popcount(vector & row) % 2 == 0 for row in checks) and not in_span(vector, stabilizer):
                logical.append(coordinate)
        if logical or report.get("sides", {}).get(side, {}).get("logical_weight_one_coordinates") != []:
            return False
    return True


def verify_legacy_848(root: Path, artifacts: list[dict[str, Any]], distance: int) -> bool:
    by_name = {Path(item["path"]).name: root / item["path"] for item in artifacts}
    required = (
        "array.json", "Hx_rows.json", "Hz_rows.json", "distance_through16.json",
        "distance_witness_weight18.json",
    )
    if any(name not in by_name for name in required):
        return False
    fixed = next(
        root / item["path"] for item in artifacts
        if item["role"] == "fixed_input" and item["path"].endswith(".cpm")
    )
    with tempfile.TemporaryDirectory(prefix="verify_legacy_848_") as temporary:
        output = Path(temporary) / "verification.json"
        retry = Path(temporary) / "retry.json"
        command = [
            sys.executable,
            str(ROOT / "scripts/verify_legacy_cyclic_segmented_bundle.py"),
            "--array", str(by_name["array.json"]),
            "--fixed-cpm", str(fixed),
            "--hx-rows", str(by_name["Hx_rows.json"]),
            "--hz-rows", str(by_name["Hz_rows.json"]),
            "--shards", str(root / "artifacts/lower_bound"),
            "--witness", str(by_name["distance_witness_weight18.json"]),
            "--aggregate", str(by_name["distance_through16.json"]),
            "--expected-distance", str(distance),
            "--branch-shards", "8",
            "--output", str(output),
            "--retry-output", str(retry),
        ]
        result = subprocess.run(command, capture_output=True, text=True, check=False)
        if result.returncode != 0:
            raise AssertionError(result.stderr or result.stdout)
        report = json.loads(output.read_text(encoding="utf-8"))
        retry_report = json.loads(retry.read_text(encoding="utf-8"))
        return report.get("verification_passed") is True and retry_report.get("retry_scope") == []


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--index", type=Path, required=True)
    args = parser.parse_args()
    root = args.index.resolve().parent
    index = json.loads(args.index.read_text(encoding="utf-8"))
    code = list(map(int, index["code"]))
    n, k, distance = code

    manifest_path = root / index["artifact_manifest"]
    if sha256(manifest_path) != index["artifact_manifest_sha256"]:
        raise AssertionError("artifact manifest SHA-256 mismatch")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if manifest["code"] != code or manifest["claim"]["minimum_distance"] != distance:
        raise AssertionError("manifest claim mismatch")
    if manifest["fixed_input"] != index["fixed_input"]:
        raise AssertionError("manifest/index fixed-input mismatch")
    artifacts = manifest["artifacts"]
    for artifact in artifacts:
        path = root / artifact["path"]
        if not path.is_file() or path.stat().st_size != artifact["bytes"]:
            raise AssertionError(f"missing or truncated artifact {artifact['path']}")
        if sha256(path) != artifact["sha256"]:
            raise AssertionError(f"artifact SHA-256 mismatch: {artifact['path']}")

    fixed_paths = [
        root / artifact["path"] for artifact in artifacts
        if artifact["role"] == "fixed_input"
        and Path(artifact["path"]).suffix.lower() in {".cpm", ".npz"}
    ]
    contexts = {context.name: context for context in (
        MatrixContext.from_path(path, code) for path in fixed_paths
    )}
    primary_path = root / index["fixed_input"]["path"]
    if sha256(primary_path) != index["fixed_input"]["sha256"]:
        raise AssertionError("primary fixed-input SHA-256 mismatch")
    primary = next((context for context in contexts.values() if context.path == primary_path), None)
    if primary is None or primary.n != n or primary.k != k:
        raise AssertionError("fixed input does not realize the claimed [[n,k]]")

    upper_path = root / index["upper_bound"]["vectors"]
    if sha256(upper_path) != index["upper_bound"]["vectors_sha256"]:
        raise AssertionError("upper-vector SHA-256 mismatch")
    upper_count = verify_upper_bound(primary, upper_path, distance)

    records: list[dict[str, Any]] = []
    lower_payload_count = 0
    for artifact in artifacts:
        path = root / artifact["path"]
        if artifact["role"] == "lower_certificate" and path.suffix == ".json":
            payload = json.loads(path.read_text(encoding="utf-8"))
            if payload.get("schema") in CPM_SCHEMAS:
                context = contexts.get(payload.get("instance"))
                if context is None:
                    raise AssertionError(f"no fixed CPM/NPZ matches {path.name}")
                records.append(verify_cpm_certificate(context, payload, artifact["path"]))
                lower_payload_count += 1
        if artifact["role"] == "lower_archive":
            lower_payload_count += 1
            with tarfile.open(path, "r:gz") as archive:
                for member in archive.getmembers():
                    member_path = PurePosixPath(member.name)
                    if not member.isfile() or member_path.is_absolute() or ".." in member_path.parts:
                        raise AssertionError(f"unsafe lower archive member {member.name!r}")
                    extracted = archive.extractfile(member)
                    if extracted is None:
                        raise AssertionError(f"unreadable lower archive member {member.name!r}")
                    payload = json.load(extracted)
                    context = contexts.get(payload.get("instance"))
                    if context is None:
                        raise AssertionError(f"no fixed input matches archive member {member.name}")
                    records.append(verify_cpm_certificate(context, payload, member.name))

    lower_bounds: dict[tuple[str, str], int] = {}
    grouped: dict[tuple[str, str, int], list[dict[str, Any]]] = defaultdict(list)
    for record in records:
        grouped[(record["context"], record["side"], record["max_weight"])].append(record)
    for (context_name, side, max_weight), group in grouped.items():
        context = contexts[context_name]
        if not coverage_complete(group, context.ell):
            continue
        even = context.x_kernel_even if side == "X" else context.z_kernel_even
        exclusion = max_weight + (1 if even and max_weight % 2 == 0 else 0)
        lower_bounds[(context_name, side)] = max(
            lower_bounds.get((context_name, side), 0), exclusion
        )

    connected_contexts = verify_randomized_equivalence(root, artifacts, contexts, primary)
    transfer_contexts = verify_affine_transfer(root, artifacts, contexts)
    if distance == 2:
        if not verify_distance_two_payload(root, artifacts, primary):
            raise AssertionError("missing or invalid exhaustive distance-through-one payload")
        lower_bounds[(primary.name, "X")] = 1
        lower_bounds[(primary.name, "Z")] = 1
        lower_payload_count += 1
    if code == [848, 430, 18]:
        if not verify_legacy_848(root, artifacts, distance):
            raise AssertionError("legacy segmented lower certificate failed")
        lower_bounds[(primary.name, "X")] = distance - 1
        lower_bounds[(primary.name, "Z")] = distance - 1
        lower_payload_count += 256

    certified_sides = set()
    for context_name in connected_contexts:
        x_bound = lower_bounds.get((context_name, "X"), 0)
        z_bound = lower_bounds.get((context_name, "Z"), 0)
        if context_name in transfer_contexts:
            x_bound = z_bound = max(x_bound, z_bound)
        if x_bound >= distance - 1:
            certified_sides.add("X")
        if z_bound >= distance - 1:
            certified_sides.add("Z")
    if certified_sides != {"X", "Z"}:
        raise AssertionError(
            f"lower bound is incomplete: certified sides {sorted(certified_sides)}"
        )
    if lower_payload_count == 0:
        raise AssertionError("no per-instance lower certificate payload")

    archive_path = root / index["certificate_bundle"]["path"]
    if archive_path.stat().st_size != index["certificate_bundle"]["bytes"]:
        raise AssertionError("certificate bundle size mismatch")
    if sha256(archive_path) != index["certificate_bundle"]["sha256"]:
        raise AssertionError("certificate bundle SHA-256 mismatch")
    stem = root.name
    expected_archive_files = {
        f"{stem}/bundle_manifest.json": (manifest_path.stat().st_size, sha256(manifest_path)),
        **{
            f"{stem}/{artifact['path']}": (artifact["bytes"], artifact["sha256"])
            for artifact in artifacts
        },
    }
    observed_archive_files = set()
    with tarfile.open(archive_path, "r:gz") as bundle:
        for member in bundle.getmembers():
            member_path = PurePosixPath(member.name)
            if member_path.is_absolute() or ".." in member_path.parts or member.issym() or member.islnk():
                raise AssertionError(f"unsafe bundle member {member.name!r}")
            if member.isdir():
                continue
            if not member.isfile() or member.name not in expected_archive_files:
                raise AssertionError(f"unexpected bundle member {member.name!r}")
            extracted = bundle.extractfile(member)
            if extracted is None:
                raise AssertionError(f"unreadable bundle member {member.name!r}")
            payload = extracted.read()
            expected_size, expected_hash = expected_archive_files[member.name]
            if len(payload) != expected_size or hashlib.sha256(payload).hexdigest() != expected_hash:
                raise AssertionError(f"bundle member mismatch {member.name!r}")
            observed_archive_files.add(member.name)
    if observed_archive_files != set(expected_archive_files):
        raise AssertionError("bundle archive coverage mismatch")

    sums_path = root / "SHA256SUMS"
    sums = {
        name: digest for digest, name in (
            line.split(maxsplit=1) for line in sums_path.read_text(encoding="utf-8").splitlines()
            if line.strip()
        )
    }
    for path in (archive_path, manifest_path, args.index.resolve()):
        if sums.get(path.name) != sha256(path):
            raise AssertionError(f"SHA256SUMS mismatch for {path.name}")
    if index["claim"]["status"] != "exact_distance_machine_verified":
        raise AssertionError("index does not claim machine-verified exact distance")

    print(json.dumps({
        "verification_passed": True,
        "code": code,
        "fixed_input_sha256": primary.path_sha256,
        "computed_ranks": {"HX": len(primary.hx_basis), "HZ": len(primary.hz_basis)},
        "computed_dimension": primary.k,
        "lower_certificate_payloads_verified": lower_payload_count,
        "lower_certificate_records_verified": len(records),
        "certified_lower_sides": sorted(certified_sides),
        "upper_logical_vectors_verified": upper_count,
        "coordinate_equivalence_contexts": sorted(connected_contexts),
        "xz_transfer_contexts": sorted(transfer_contexts),
        "artifact_count": len(artifacts),
        "bundle_sha256": index["certificate_bundle"]["sha256"],
    }))


if __name__ == "__main__":
    main()
