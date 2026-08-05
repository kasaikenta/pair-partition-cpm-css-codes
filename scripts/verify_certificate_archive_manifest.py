#!/usr/bin/env python3
"""Verify a compressed certificate archive against an audited file manifest."""

from __future__ import annotations

import argparse
import hashlib
import json
import tarfile
from pathlib import Path, PurePosixPath

from audit_cpm_certificate_bundles import atomic_json, sha256


def normalized(name: str) -> str:
    path = PurePosixPath(name)
    parts = list(path.parts)
    while parts and parts[0] == ".":
        parts.pop(0)
    if not parts or path.is_absolute() or ".." in parts:
        raise ValueError(f"unsafe archive member {name!r}")
    return str(PurePosixPath(*parts))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", required=True, type=Path)
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    manifest = json.loads(args.manifest.read_text(encoding="utf-8"))
    expected = {
        item["path"]: item["sha256"] for item in manifest.get("certificates", [])
    }
    actual = {}
    failures = []
    with tarfile.open(args.archive, "r:gz") as archive:
        for member in archive.getmembers():
            try:
                if not member.isfile():
                    raise ValueError(f"non-file archive member {member.name!r}")
                name = normalized(member.name)
                if name in actual:
                    raise ValueError(f"duplicate archive member {name!r}")
                extracted = archive.extractfile(member)
                if extracted is None:
                    raise ValueError(f"unreadable archive member {name!r}")
                digest = hashlib.sha256()
                for chunk in iter(lambda: extracted.read(1024 * 1024), b""):
                    digest.update(chunk)
                actual[name] = digest.hexdigest()
            except Exception as error:
                failures.append({"member": member.name, "error": str(error)})

    missing = sorted(set(expected) - set(actual))
    unexpected = sorted(set(actual) - set(expected))
    mismatched = sorted(
        name for name in set(expected) & set(actual)
        if expected[name] != actual[name]
    )
    passed = bool(expected) and not any((failures, missing, unexpected, mismatched))
    report = {
        "schema": "cpm-certificate-archive-manifest-verification-v1",
        "verification_passed": passed,
        "archive": str(args.archive),
        "archive_sha256": sha256(args.archive),
        "source_manifest": str(args.manifest),
        "source_manifest_sha256": sha256(args.manifest),
        "expected_member_count": len(expected),
        "actual_member_count": len(actual),
        "missing_members": missing,
        "unexpected_members": unexpected,
        "hash_mismatches": mismatched,
        "failures": failures,
    }
    atomic_json(args.output, report)
    if not passed:
        raise SystemExit("certificate archive does not match its audited manifest")
    print(json.dumps({
        "verification_passed": True,
        "member_count": len(actual),
        "archive_sha256": report["archive_sha256"],
        "output": str(args.output),
    }))


if __name__ == "__main__":
    main()
