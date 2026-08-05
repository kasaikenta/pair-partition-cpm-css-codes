#!/usr/bin/env python3
"""Audit bundled CPM branch certificates without extracting small files."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import sys
import tarfile
import tempfile
from concurrent.futures import ThreadPoolExecutor, as_completed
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


BRANCH_NAME = re.compile(
    r"[XZ]_root(\d+)_branch(\d+)_branch2_(\d+)_branch3_(\d+)"
    r"(?:_branch4_(\d+))?(?:_branch5_(\d+))?(?:_branch6_(\d+))?"
    r"_w(\d+)\.json$"
)


def atomic_json(path: Path, data: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(prefix=f".{path.name}.", dir=path.parent)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            json.dump(data, handle, indent=2)
            handle.write("\n")
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, path)
    except BaseException:
        try:
            os.unlink(temporary)
        except FileNotFoundError:
            pass
        raise


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


class CertificateContext:
    def __init__(self, input_path: Path) -> None:
        self.name, self.p, self.ell, ex, ez = read_instance(input_path)
        self.n = self.p * self.ell
        self.hx = lifted_rows(ex, self.p, self.ell)
        self.hz = lifted_rows(ez, self.p, self.ell)
        self.hx_bits = row_bits(self.hx)
        self.hz_bits = row_bits(self.hz)
        self.hx_basis = gf2_basis(self.hx_bits)
        self.hz_basis = gf2_basis(self.hz_bits)
        all_one = (1 << self.n) - 1
        self.x_kernel_even = in_span(all_one, self.hz_basis)
        self.z_kernel_even = in_span(all_one, self.hx_basis)

    def verify(self, cert: dict[str, Any], member_name: str) -> str:
        if cert.get("instance") != self.name:
            raise ValueError(f"{member_name}: instance mismatch")
        if cert.get("n") != self.n or cert.get("P") != self.p:
            raise ValueError(f"{member_name}: lift metadata mismatch")
        if cert.get("base_columns") != self.ell:
            raise ValueError(f"{member_name}: base-column mismatch")
        if cert.get("mode") != "css" or cert.get("side") not in {"X", "Z"}:
            raise ValueError(f"{member_name}: unsupported mode or side")

        side = cert["side"]
        checks = self.hz_bits if side == "X" else self.hx_bits
        stabilizer_basis = self.hx_basis if side == "X" else self.hz_basis
        even_kernel = self.x_kernel_even if side == "X" else self.z_kernel_even
        if cert.get("check_rows") != len(checks):
            raise ValueError(f"{member_name}: check-row count mismatch")
        expected_stabilizers = len(self.hx) if side == "X" else len(self.hz)
        if cert.get("stabilizer_rows") != expected_stabilizers:
            raise ValueError(f"{member_name}: stabilizer-row count mismatch")

        match = BRANCH_NAME.fullmatch(PurePosixPath(member_name).name)
        if match is None:
            raise ValueError(f"{member_name}: malformed certificate filename")
        coordinate_values = [int(value) for value in match.groups()[:-1] if value is not None]
        coordinate = tuple(coordinate_values)
        levels = (
            "root_start", "branch_start", "branch2_start", "branch3_start",
            "branch4_start", "branch5_start", "branch6_start",
        )[:len(coordinate)]
        starts = tuple(cert.get(key) for key in levels)
        if starts != coordinate:
            raise ValueError(f"{member_name}: filename/range mismatch")
        schema_branch = len(coordinate) - 1
        expected_schema = f"cpm-distance-branch{schema_branch}-certificate-v1"
        if cert.get("schema") != expected_schema:
            raise ValueError(f"{member_name}: unexpected schema {cert.get('schema')!r}")
        if int(match.groups()[-1]) != cert.get("max_weight"):
            raise ValueError(f"{member_name}: filename/weight mismatch")

        ranges = (
            ("root", self.ell),
            ("branch", cert.get("branch_count")),
            ("branch2", cert.get("branch2_count")),
            ("branch3", cert.get("branch3_count")),
            ("branch4", cert.get("branch4_count")),
            ("branch5", cert.get("branch5_count")),
            ("branch6", cert.get("branch6_count")),
        )[:len(coordinate)]
        for level, count in ranges:
            start = cert.get(f"{level}_start")
            end = cert.get(f"{level}_end")
            if not isinstance(count, int) or count < 0:
                raise ValueError(f"{member_name}: invalid {level}_count")
            if not isinstance(start, int) or end != start + 1 or not 0 <= start < count:
                raise ValueError(f"{member_name}: invalid {level} range")

        completed = cert.get("completed_roots")
        if not isinstance(completed, list) or len(completed) != len(set(completed)):
            raise ValueError(f"{member_name}: invalid completed roots")
        if cert.get("complete") is True:
            if cert.get("found") is not False or completed != [cert["root_start"]]:
                raise ValueError(f"{member_name}: invalid complete certificate")
        if cert.get("qc_root_reduction") and not cert.get("found"):
            if cert.get("max_weight", self.p) >= self.p:
                raise ValueError(f"{member_name}: invalid QC root reduction")

        reported_even = cert.get("kernel_even_weight", False)
        if reported_even and not even_kernel:
            raise ValueError(f"{member_name}: false even-kernel claim")
        effective = cert["max_weight"] - (
            1 if reported_even and cert["max_weight"] % 2 else 0
        )
        if cert.get("effective_max_weight", cert["max_weight"]) != effective:
            raise ValueError(f"{member_name}: effective-weight mismatch")

        if cert.get("found") is True:
            support = cert.get("witness", {}).get("support")
            if not isinstance(support, list) or support != sorted(set(support)):
                raise ValueError(f"{member_name}: malformed witness support")
            if cert["witness"].get("weight") != len(support):
                raise ValueError(f"{member_name}: witness-weight mismatch")
            if len(support) > cert["max_weight"]:
                raise ValueError(f"{member_name}: overweight witness")
            vector = sum(1 << column for column in support)
            if any(popcount(vector & row) % 2 for row in checks):
                raise ValueError(f"{member_name}: nonzero witness syndrome")
            if in_span(vector, stabilizer_basis):
                raise ValueError(f"{member_name}: witness is a stabilizer")
            return "found"
        return "complete" if cert.get("complete") is True else "incomplete"


def audit_task(
    summary_path: Path, context: CertificateContext, allow_unfinished: bool
) -> dict[str, Any]:
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    bundle_info = summary.get("certificate_bundle")
    if not isinstance(bundle_info, dict):
        raise ValueError(f"{summary_path}: missing certificate_bundle")
    bundle = summary_path.with_name("certificates.tar.gz")
    if not bundle.is_file():
        raise ValueError(f"{summary_path}: missing bundle")
    actual_sha = sha256(bundle)
    if actual_sha != bundle_info.get("sha256"):
        raise ValueError(f"{summary_path}: bundle SHA-256 mismatch")

    states = {"complete": 0, "incomplete": 0, "unreadable": 0, "found": 0}
    names: set[str] = set()
    with tarfile.open(bundle, "r:gz") as archive:
        members = archive.getmembers()
        if len(members) != bundle_info.get("member_count"):
            raise ValueError(f"{summary_path}: bundle member-count mismatch")
        for member in members:
            path = PurePosixPath(member.name)
            if (not member.isfile() or path.is_absolute() or ".." in path.parts or
                    member.name in names):
                raise ValueError(f"{summary_path}: unsafe or duplicate tar member")
            names.add(member.name)
            extracted = archive.extractfile(member)
            if extracted is None:
                raise ValueError(f"{summary_path}: unreadable tar member")
            try:
                data = json.load(extracted)
            except (UnicodeError, json.JSONDecodeError):
                # A worker killed while writing may leave an empty or partial
                # certificate.  The corresponding coordinate remains on the
                # exact retry list, so preserve and count it without treating
                # it as negative-search evidence.
                states["incomplete"] += 1
                states["unreadable"] += 1
                continue
            if not isinstance(data, dict):
                raise ValueError(f"{summary_path}: non-object certificate")
            states[context.verify(data, member.name)] += 1

    summary_complete = int(summary.get("complete_shards", -1))
    summary_retry = int(summary.get("retry_shards", -1))
    if not summary_complete <= states["complete"] <= summary_complete + summary_retry:
        raise ValueError(f"{summary_path}: complete-certificate count mismatch")
    if bool(states["found"]) != bool(summary.get("found")):
        raise ValueError(f"{summary_path}: witness count mismatch")
    classified_members = states["complete"] + states["incomplete"] + states["found"]
    if classified_members != bundle_info.get("member_count"):
        raise ValueError(f"{summary_path}: classified member-count mismatch")
    if states["incomplete"] > summary_retry:
        raise ValueError(f"{summary_path}: too many incomplete certificates")
    requested = int(summary.get("requested_shards", -1))
    finished = int(summary.get("finished_shards", -1))
    unfinished = int(summary.get("unfinished_shards", -1))
    if min(requested, finished, unfinished) < 0:
        raise ValueError(f"{summary_path}: invalid work counts")
    if allow_unfinished:
        if requested != finished + unfinished:
            raise ValueError(f"{summary_path}: requested/finished/unfinished mismatch")
        unfinished_coordinates = summary.get("unfinished_coordinates")
        if (not isinstance(unfinished_coordinates, list) or
                len(unfinished_coordinates) != unfinished):
            raise ValueError(f"{summary_path}: unfinished-coordinate count mismatch")
        retry_coordinates = summary.get("retry_coordinates")
        if (not isinstance(retry_coordinates, list) or
                len(retry_coordinates) != summary_retry):
            raise ValueError(f"{summary_path}: retry-coordinate count mismatch")
    else:
        if unfinished != 0:
            raise ValueError(f"{summary_path}: map task has unfinished shards")
        if requested != finished:
            raise ValueError(f"{summary_path}: requested/finished mismatch")
    return {
        "task": summary_path.parent.name,
        "partition_index": int(summary["partition_index"]),
        "requested": requested,
        "finished": finished,
        "unfinished": unfinished,
        "valid": int(summary["valid_shards"]),
        "summary_complete": summary_complete,
        "verified_complete": states["complete"],
        "retry": summary_retry,
        "incomplete_certificates": states["incomplete"],
        "unreadable_certificates": states["unreadable"],
        "found": states["found"],
        "bundle_members": classified_members,
        "bundle_sha256": actual_sha,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--directory", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--expected-summaries", type=int)
    parser.add_argument("--expected-partition-start", type=int, default=0)
    parser.add_argument(
        "--allow-unfinished", action="store_true",
        help=("audit a time-budgeted exact stage whose summaries explicitly "
              "record unfinished coordinates"),
    )
    parser.add_argument("--jobs", type=int, default=8)
    args = parser.parse_args()

    summaries = sorted(args.directory.glob("task_*/summary.json"))
    partition_stop = (
        args.expected_partition_start + args.expected_summaries
        if args.expected_summaries is not None else None
    )
    summaries = [
        path for path in summaries
        if args.expected_partition_start <= int(
            json.loads(path.read_text(encoding="utf-8"))["partition_index"]
        ) and (
            partition_stop is None or int(
                json.loads(path.read_text(encoding="utf-8"))["partition_index"]
            ) < partition_stop
        )
    ]
    if args.expected_summaries is not None and len(summaries) != args.expected_summaries:
        parser.error(
            f"found {len(summaries)} summaries; expected {args.expected_summaries}"
        )
    context = CertificateContext(args.input)
    results = []
    failures = []
    with ThreadPoolExecutor(max_workers=args.jobs) as executor:
        futures = {
            executor.submit(
                audit_task, path, context, args.allow_unfinished
            ): path for path in summaries
        }
        for future in as_completed(futures):
            path = futures[future]
            try:
                results.append(future.result())
            except Exception as error:
                failures.append({"summary": str(path), "error": str(error)})
    results.sort(key=lambda item: item["partition_index"])
    indices = [item["partition_index"] for item in results]
    if len(indices) != len(set(indices)):
        failures.append({"summary": "all", "error": "duplicate partition indices"})
    if args.expected_summaries is not None and not failures:
        expected = list(range(
            args.expected_partition_start,
            args.expected_partition_start + args.expected_summaries,
        ))
        if indices != expected:
            failures.append({"summary": "all", "error": "partition-index mismatch"})

    totals = {
        key: sum(item[key] for item in results)
        for key in (
            "requested", "finished", "unfinished", "valid",
            "summary_complete", "verified_complete",
            "retry", "incomplete_certificates", "unreadable_certificates",
            "found", "bundle_members",
        )
    }
    report = {
        "schema": "cpm-distance-certificate-bundle-audit-v1",
        "input": str(args.input),
        "directory": str(args.directory),
        "summary_count": len(summaries),
        "verified_summary_count": len(results),
        "partition_index_min": min(indices) if indices else None,
        "partition_index_max": max(indices) if indices else None,
        "totals": totals,
        "failures": failures,
        "complete": not failures and len(results) == len(summaries),
        "bundles": results,
    }
    atomic_json(args.output, report)
    print(json.dumps({key: report[key] for key in (
        "summary_count", "verified_summary_count", "partition_index_min",
        "partition_index_max", "totals", "complete",
    )}, indent=2))
    if failures:
        raise SystemExit(f"{len(failures)} bundle audit failure(s)")


if __name__ == "__main__":
    main()
