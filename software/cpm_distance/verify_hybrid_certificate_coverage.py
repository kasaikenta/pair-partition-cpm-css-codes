#!/usr/bin/env python3
"""Verify branch2 certificates with complete branch3 replacement subtrees."""

from __future__ import annotations

import argparse
import json
import re
from collections import defaultdict
from pathlib import Path


B2 = re.compile(
    r"(?P<side>[XZ])_root(?P<root>\d+)_branch(?P<branch>\d+)"
    r"_branch2_(?P<branch2>\d+)_w(?P<weight>\d+)\.json$"
)
B3 = re.compile(
    r"(?P<side>[XZ])_root(?P<root>\d+)_branch(?P<branch>\d+)"
    r"_branch2_(?P<branch2>\d+)_branch3_(?P<branch3>\d+)"
    r"_w(?P<weight>\d+)\.json$"
)


def one(values: set[int], label: str) -> int:
    if len(values) != 1:
        raise AssertionError(f"inconsistent or missing {label}: {sorted(values)}")
    return next(iter(values))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory", required=True, type=Path)
    parser.add_argument("--side", choices=("X", "Z"), required=True)
    parser.add_argument("--roots", required=True, type=int)
    parser.add_argument("--max-weight", required=True, type=int)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    branch2 = {}
    branch3 = {}
    descendants = defaultdict(list)
    failures = []
    for path in sorted(args.directory.glob("*.json")):
        match2 = B2.fullmatch(path.name)
        match3 = B3.fullmatch(path.name)
        match = match3 or match2
        if match is None or match.group("side") != args.side:
            continue
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
            if int(match.group("weight")) != args.max_weight:
                raise ValueError("filename max-weight mismatch")
            if data.get("complete") is not True or data.get("found") is not False:
                raise ValueError("not a complete negative certificate")
            root = int(match.group("root"))
            first = int(match.group("branch"))
            second = int(match.group("branch2"))
            if (root, first, second) != (
                data.get("root_start"), data.get("branch_start"),
                data.get("branch2_start"),
            ):
                raise ValueError("filename/coordinate mismatch")
            descendants[(root, first)].append(data)
            if match3:
                third = int(match.group("branch3"))
                if data.get("schema") != "cpm-distance-branch3-certificate-v1":
                    raise ValueError("unexpected branch3 schema")
                if third != data.get("branch3_start"):
                    raise ValueError("branch3 coordinate mismatch")
                branch3[(root, first, second, third)] = data
            else:
                if data.get("schema") != "cpm-distance-branch2-certificate-v1":
                    raise ValueError("unexpected branch2 schema")
                branch2[(root, first, second)] = data
        except Exception as error:
            failures.append({"path": str(path), "error": str(error)})

    expected_branch2 = set()
    expected_branch3 = set()
    hierarchy = []
    for root in range(args.roots):
        root_data = [data for (r, _), values in descendants.items()
                     if r == root for data in values]
        branch_count = one(
            {int(data["branch_count"]) for data in root_data},
            f"branch_count at root {root}",
        )
        root_report = {"root": root, "branch_count": branch_count, "branches": []}
        for first in range(branch_count):
            data_here = descendants[(root, first)]
            branch2_count = one(
                {int(data["branch2_count"]) for data in data_here},
                f"branch2_count at {(root, first)}",
            )
            first_report = {
                "branch": first, "branch2_count": branch2_count,
                "branch3_replacements": [],
            }
            for second in range(branch2_count):
                parent = (root, first, second)
                children = [
                    data for (r, a, b, _), data in branch3.items()
                    if (r, a, b) == parent
                ]
                if parent in branch2:
                    expected_branch2.add(parent)
                    if children:
                        failures.append({
                            "coordinate": list(parent),
                            "error": "branch2 certificate overlaps branch3 replacements",
                        })
                    continue
                branch3_count = one(
                    {int(data["branch3_count"]) for data in children},
                    f"branch3_count at {parent}",
                )
                expected_branch3.update(
                    (*parent, third) for third in range(branch3_count)
                )
                first_report["branch3_replacements"].append({
                    "branch2": second, "branch3_count": branch3_count,
                })
            root_report["branches"].append(first_report)
        hierarchy.append(root_report)

    actual2 = set(branch2)
    actual3 = set(branch3)
    missing2 = sorted(expected_branch2 - actual2)
    unexpected2 = sorted(actual2 - expected_branch2)
    missing3 = sorted(expected_branch3 - actual3)
    unexpected3 = sorted(actual3 - expected_branch3)
    complete = not any((failures, missing2, unexpected2, missing3, unexpected3))
    report = {
        "schema": "cpm-distance-self-contained-hybrid-coverage-v1",
        "coverage_complete": complete,
        "all_certificates_complete_without_witness": not failures,
        "branch2_certificate_count": len(branch2),
        "branch3_certificate_count": len(branch3),
        "expected_branch2_certificate_count": len(expected_branch2),
        "expected_branch3_certificate_count": len(expected_branch3),
        "missing_branch2_coordinates": missing2,
        "unexpected_branch2_coordinates": unexpected2,
        "missing_branch3_coordinates": missing3,
        "unexpected_branch3_coordinates": unexpected3,
        "failures": failures,
        "hierarchy": hierarchy,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    if not complete:
        raise SystemExit("hybrid certificate coverage is incomplete")
    print(json.dumps({
        "coverage_complete": True,
        "branch2_certificate_count": len(branch2),
        "branch3_certificate_count": len(branch3),
        "output": str(args.output),
    }))


if __name__ == "__main__":
    main()
