#!/usr/bin/env python3
"""Verify every CPM distance certificate in a directory against a fixed input."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

from audit_cpm_certificate_bundles import CertificateContext, atomic_json


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--directory", required=True, type=Path)
    parser.add_argument("--side", choices=("X", "Z"), required=True)
    parser.add_argument("--max-weight", required=True, type=int)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    context = CertificateContext(args.input)
    records = []
    failures = []
    for path in sorted(args.directory.rglob("*.json")):
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as error:
            failures.append({"path": str(path), "error": str(error)})
            continue
        if not isinstance(data, dict) or not str(data.get("schema", "")).startswith(
            "cpm-distance-branch"
        ):
            continue
        relative = str(path.relative_to(args.directory))
        try:
            if data.get("side") != args.side:
                raise ValueError(f"unexpected side {data.get('side')!r}")
            if data.get("max_weight") != args.max_weight:
                raise ValueError(
                    f"unexpected max_weight {data.get('max_weight')!r}"
                )
            state = context.verify(data, relative)
            if state != "complete":
                raise ValueError(f"certificate state is {state!r}, not 'complete'")
            records.append({"path": relative, "sha256": sha256(path)})
        except Exception as error:  # preserve every failed filename in the report
            failures.append({"path": relative, "error": str(error)})

    report = {
        "schema": "cpm-certificate-directory-audit-v1",
        "audit_passed": bool(records) and not failures,
        "input": str(args.input),
        "input_sha256": sha256(args.input),
        "certificate_directory": str(args.directory),
        "side": args.side,
        "max_weight": args.max_weight,
        "verified_complete_without_witness_count": len(records),
        "certificates": records,
        "failures": failures,
    }
    atomic_json(args.output, report)
    if not report["audit_passed"]:
        raise SystemExit(
            f"certificate-directory audit failed with {len(failures)} failure(s)"
        )
    print(json.dumps({
        "audit_passed": True,
        "verified_count": len(records),
        "output": str(args.output),
    }))


if __name__ == "__main__":
    main()
