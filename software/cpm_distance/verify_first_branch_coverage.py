#!/usr/bin/env python3
"""Verify exact first-branch coverage and certificate payloads for a CSS side."""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from collections import defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from audit_cpm_certificate_bundles import CertificateContext, atomic_json  # noqa: E402


NAME = re.compile(
    r"(?P<side>[XZ])_root(?P<root>\d+)_branch(?P<branch>\d+)"
    r"_w(?P<weight>\d+)\.json$"
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def verify_first_branch_certificate(
    context: CertificateContext,
    data: dict,
    side: str,
    max_weight: int,
    root: int,
    branch: int,
) -> None:
    """Independently check a complete first-branch negative certificate."""
    if data.get("schema") != "cpm-distance-branch-certificate-v1":
        raise ValueError("unexpected certificate schema")
    if data.get("instance") != context.name:
        raise ValueError("instance mismatch")
    if data.get("n") != context.n or data.get("P") != context.p:
        raise ValueError("lift metadata mismatch")
    if data.get("base_columns") != context.ell:
        raise ValueError("base-column mismatch")
    if data.get("mode") != "css" or data.get("side") != side:
        raise ValueError("mode or side mismatch")
    if data.get("max_weight") != max_weight:
        raise ValueError("max-weight mismatch")
    expected_checks = len(context.hz) if side == "X" else len(context.hx)
    expected_stabilizers = len(context.hx) if side == "X" else len(context.hz)
    if data.get("check_rows") != expected_checks:
        raise ValueError("check-row count mismatch")
    if data.get("stabilizer_rows") != expected_stabilizers:
        raise ValueError("stabilizer-row count mismatch")
    branch_count = data.get("branch_count")
    if not isinstance(branch_count, int) or not 0 <= branch < branch_count:
        raise ValueError("invalid branch count or coordinate")
    if data.get("root_start") != root or data.get("root_end") != root + 1:
        raise ValueError("invalid root range")
    if data.get("branch_start") != branch or data.get("branch_end") != branch + 1:
        raise ValueError("invalid branch range")
    if data.get("completed_roots") != [root]:
        raise ValueError("incomplete root coverage")
    if data.get("complete") is not True or data.get("found") is not False:
        raise ValueError("not a complete negative certificate")
    if data.get("qc_root_reduction") and max_weight >= context.p:
        raise ValueError("QC root reduction is invalid at this max weight")
    reported_even = data.get("kernel_even_weight", False)
    actual_even = context.x_kernel_even if side == "X" else context.z_kernel_even
    if reported_even and not actual_even:
        raise ValueError("false even-kernel claim")
    effective = max_weight - (1 if reported_even and max_weight % 2 else 0)
    if data.get("effective_max_weight", max_weight) != effective:
        raise ValueError("effective max-weight mismatch")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--directory", required=True, type=Path)
    parser.add_argument("--side", choices=("X", "Z"), required=True)
    parser.add_argument("--roots", required=True, type=int)
    parser.add_argument("--max-weight", required=True, type=int)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    context = CertificateContext(args.input)
    certificates = {}
    branch_counts: dict[int, set[int]] = defaultdict(set)
    failures = []
    for path in sorted(args.directory.rglob("*.json")):
        match = NAME.fullmatch(path.name)
        if match is None or match.group("side") != args.side:
            continue
        relative = str(path.relative_to(args.directory))
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
            if int(match.group("weight")) != args.max_weight:
                raise ValueError("filename max-weight mismatch")
            coordinate = (int(match.group("root")), int(match.group("branch")))
            verify_first_branch_certificate(
                context, data, args.side, args.max_weight, *coordinate
            )
            if coordinate in certificates:
                raise ValueError(f"duplicate coordinate {coordinate}")
            certificates[coordinate] = {
                "path": relative,
                "sha256": sha256(path),
            }
            branch_counts[coordinate[0]].add(int(data["branch_count"]))
        except Exception as error:
            failures.append({"path": relative, "error": str(error)})

    inconsistent_counts = {
        str(root): sorted(values)
        for root, values in branch_counts.items() if len(values) != 1
    }
    expected = set()
    missing_parent_roots = []
    hierarchy = []
    for root in range(args.roots):
        values = branch_counts.get(root, set())
        if not values:
            missing_parent_roots.append(root)
            continue
        if len(values) != 1:
            continue
        count = next(iter(values))
        expected.update((root, branch) for branch in range(count))
        hierarchy.append({"root": root, "branch_count": count})

    actual = set(certificates)
    missing = sorted(expected - actual)
    unexpected = sorted(actual - expected)
    coverage_complete = not any((
        failures, inconsistent_counts, missing_parent_roots, missing, unexpected,
    ))
    report = {
        "schema": "cpm-distance-first-branch-coverage-v1",
        "coverage_complete": coverage_complete,
        "all_certificates_complete_without_witness": not failures,
        "input": str(args.input),
        "input_sha256": sha256(args.input),
        "certificate_directory": str(args.directory),
        "side": args.side,
        "max_weight": args.max_weight,
        "certificate_count": len(certificates),
        "expected_certificate_count": len(expected),
        "hierarchy": hierarchy,
        "missing_parent_roots": missing_parent_roots,
        "inconsistent_branch_counts": inconsistent_counts,
        "missing_coordinates": missing,
        "unexpected_coordinates": unexpected,
        "failures": failures,
        "certificates": [
            {"root": key[0], "branch": key[1], **value}
            for key, value in sorted(certificates.items())
        ],
    }
    atomic_json(args.output, report)
    if not coverage_complete:
        raise SystemExit("first-branch coverage audit failed")
    print(json.dumps({
        "coverage_complete": True,
        "certificate_count": len(certificates),
        "output": str(args.output),
    }))


if __name__ == "__main__":
    main()
