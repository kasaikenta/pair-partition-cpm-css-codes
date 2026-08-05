#!/usr/bin/env python3
"""Verify rectangular depth-three CPM-distance shard coverage."""

from __future__ import annotations

import argparse
import json
import re
from collections import defaultdict
from pathlib import Path


NAME = re.compile(
    r"(?P<side>[XZ])_root(?P<root>\d+)_branch(?P<branch>\d+)"
    r"_branch2_(?P<branch2>\d+)_branch3_(?P<branch3>\d+)"
    r"_w(?P<weight>\d+)\.json$"
)


def one_value(values: set[int], label: str) -> int:
    if len(values) != 1:
        raise AssertionError(f"inconsistent or missing {label}: {sorted(values)}")
    return next(iter(values))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--directory", required=True, type=Path, action="append",
        help="certificate directory; repeat to merge disjoint or overlapping runs",
    )
    parser.add_argument("--side", choices=("X", "Z"), required=True)
    parser.add_argument("--roots", required=True, type=int)
    parser.add_argument("--slots", required=True, type=int)
    parser.add_argument("--max-weight", required=True, type=int)
    parser.add_argument(
        "--parent-resolution-certificate", type=Path, action="append", default=[],
        help=(
            "complete depth-four certificate used only to recover branch3_count "
            "for a depth-two parent absent from all depth-three runs"
        ),
    )
    parser.add_argument("--allow-incomplete", action="store_true")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--quiet", action="store_true")
    args = parser.parse_args()

    metadata_fields = (
        "instance", "mode", "side", "n", "P", "base_columns",
        "check_rows", "stabilizer_rows", "max_weight",
        "effective_max_weight", "qc_root_reduction",
    )
    certificates = {}
    duplicate_certificate_count = 0
    unreadable = []
    paths = sorted(
        path
        for directory in args.directory
        for path in directory.rglob("*.json")
    )
    for path in paths:
        match = NAME.match(path.name)
        if match is None or match.group("side") != args.side:
            continue
        key = tuple(int(match.group(name)) for name in (
            "root", "branch", "branch2", "branch3"
        ))
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as error:
            unreadable.append({"path": str(path), "error": str(error)})
            continue
        assert match.group("weight") == str(args.max_weight), path
        assert data["schema"] == "cpm-distance-branch3-certificate-v1", path
        assert data["side"] == args.side, path
        assert int(data["max_weight"]) == args.max_weight, path
        assert key == (
            int(data["root_start"]), int(data["branch_start"]),
            int(data["branch2_start"]), int(data["branch3_start"]),
        ), path
        assert int(data["root_end"]) == key[0] + 1, path
        assert int(data["branch_end"]) == key[1] + 1, path
        assert int(data["branch2_end"]) == key[2] + 1, path
        assert int(data["branch3_end"]) == key[3] + 1, path
        assert data.get("completed_roots") == [key[0]], path
        assert data.get("complete") and not data.get("found"), path
        if key in certificates:
            previous = certificates[key]
            assert tuple(previous.get(field) for field in metadata_fields) == tuple(
                data.get(field) for field in metadata_fields
            ), f"conflicting duplicate shard coordinate {key}"
            duplicate_certificate_count += 1
            continue
        certificates[key] = data

    metadata_values = {
        tuple(data.get(field) for field in metadata_fields)
        for data in certificates.values()
    }
    if len(metadata_values) > 1:
        raise AssertionError("mixed CPM instances or search settings")

    parent_resolutions = {}
    for path in args.parent_resolution_certificate:
        data = json.loads(path.read_text(encoding="utf-8"))
        assert data["schema"] == "cpm-distance-branch4-certificate-v1", path
        assert data["side"] == args.side, path
        assert int(data["max_weight"]) == args.max_weight, path
        assert data.get("complete") and not data.get("found"), path
        key = tuple(int(data[field]) for field in (
            "root_start", "branch_start", "branch2_start"
        ))
        assert int(data["root_end"]) == key[0] + 1, path
        assert int(data["branch_end"]) == key[1] + 1, path
        assert int(data["branch2_end"]) == key[2] + 1, path
        resolution_metadata = tuple(data.get(field) for field in metadata_fields)
        if metadata_values:
            assert resolution_metadata == next(iter(metadata_values)), path
        count = int(data["branch3_count"])
        assert 0 <= count <= args.slots, path
        if key in parent_resolutions:
            assert parent_resolutions[key]["branch3_count"] == count, path
        parent_resolutions[key] = {
            "branch3_count": count,
            "certificate": str(path),
        }

    by_root = defaultdict(list)
    by_branch = defaultdict(list)
    by_branch2 = defaultdict(list)
    for key, data in certificates.items():
        root, branch, branch2, _branch3 = key
        by_root[root].append(data)
        by_branch[(root, branch)].append(data)
        by_branch2[(root, branch, branch2)].append(data)

    expected = set()
    unknown_parents = []
    hierarchy = []
    for root in range(args.roots):
        root_data = by_root[root]
        if not root_data:
            unknown_parents.append([root])
            continue
        branch_count = one_value(
            {int(data["branch_count"]) for data in root_data},
            f"branch_count at root {root}",
        )
        assert 0 <= branch_count <= args.slots
        root_report = {"root": root, "branch_count": branch_count, "branches": []}
        for branch in range(branch_count):
            branch_data = by_branch[(root, branch)]
            if not branch_data:
                unknown_parents.append([root, branch])
                continue
            branch2_count = one_value(
                {int(data["branch2_count"]) for data in branch_data},
                f"branch2_count at {(root, branch)}",
            )
            assert 0 <= branch2_count <= args.slots
            branch_report = {
                "branch": branch, "branch2_count": branch2_count,
                "branch2": [],
            }
            for branch2 in range(branch2_count):
                parent_data = by_branch2[(root, branch, branch2)]
                if not parent_data:
                    resolution = parent_resolutions.get((root, branch, branch2))
                    if resolution is None:
                        unknown_parents.append([root, branch, branch2])
                        continue
                    branch3_count = resolution["branch3_count"]
                else:
                    branch3_count = one_value(
                        {int(data["branch3_count"]) for data in parent_data},
                        f"branch3_count at {(root, branch, branch2)}",
                    )
                    resolution = parent_resolutions.get((root, branch, branch2))
                    if resolution is not None:
                        assert resolution["branch3_count"] == branch3_count
                assert 0 <= branch3_count <= args.slots
                expected.update(
                    (root, branch, branch2, branch3)
                    for branch3 in range(branch3_count)
                )
                branch_report["branch2"].append({
                    "branch2": branch2, "branch3_count": branch3_count,
                })
            root_report["branches"].append(branch_report)
        hierarchy.append(root_report)

    actual = set(certificates)
    unexpected = sorted(actual - expected)
    missing = sorted(expected - actual)
    coverage_complete = (
        not unreadable and not unknown_parents and not unexpected and not missing
    )
    report = {
        "schema": "cpm-distance-branch3-rectangular-coverage-v1",
        "coverage_complete": coverage_complete,
        "all_certificates_complete_without_witness": (
            not unreadable and all(
                data.get("complete") and not data.get("found")
                for data in certificates.values()
            )
        ),
        "certificate_count": len(certificates),
        "duplicate_certificate_count": duplicate_certificate_count,
        "expected_certificate_count": len(expected),
        "metadata": dict(zip(
            metadata_fields, next(iter(metadata_values), (None,) * len(metadata_fields))
        )),
        "unreadable": unreadable,
        "unknown_parents": unknown_parents,
        "parent_resolutions": [
            {"parent": list(key), **value}
            for key, value in sorted(parent_resolutions.items())
        ],
        "unexpected_coordinates": unexpected,
        "missing_coordinates": missing,
        "hierarchy": hierarchy,
    }
    text = json.dumps(report, indent=2) + "\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(text, encoding="utf-8")
    if args.quiet:
        print(json.dumps({
            "coverage_complete": coverage_complete,
            "certificate_count": len(certificates),
            "duplicate_certificate_count": duplicate_certificate_count,
            "expected_certificate_count": len(expected),
            "unreadable_count": len(unreadable),
            "unknown_parent_count": len(unknown_parents),
            "unexpected_count": len(unexpected),
            "missing_count": len(missing),
        }))
    else:
        print(text, end="")
    if not coverage_complete and not args.allow_incomplete:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
