#!/usr/bin/env python3
"""Convert a legacy all-one CPM array JSON into a fixed CPM_CSS_V1 input."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--array", type=Path, required=True)
    parser.add_argument("--name", required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()

    payload = json.loads(args.array.read_text(encoding="utf-8"))
    p = int(payload["p"])
    ell = int(payload["r"])
    ex = payload["E_X"]
    ez = payload["E_Z"]
    if payload.get("block_convention") != (
        "entry e maps column lift t to row t+e mod p"
    ):
        raise SystemExit("unsupported legacy block convention")
    if not ex or not ez or any(len(row) != ell for row in ex + ez):
        raise SystemExit("malformed exponent arrays")
    if any(not isinstance(value, int) or not 0 <= value < p
           for row in ex + ez for value in row):
        raise SystemExit("exponent outside the declared modulus")

    lines = [
        "CPM_CSS_V1",
        f"{args.name} {p} {ell} {len(ex)} {len(ez)}",
        *(" ".join(map(str, row)) for row in ex + ez),
    ]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.output.with_suffix(args.output.suffix + ".tmp")
    temporary.write_text("\n".join(lines) + "\n", encoding="utf-8")
    temporary.replace(args.output)

    report = {
        "schema": "legacy-array-to-cpm-conversion-v1",
        "conversion_passed": True,
        "array": str(args.array),
        "array_sha256": sha256(args.array),
        "fixed_cpm": str(args.output),
        "fixed_cpm_sha256": sha256(args.output),
        "instance": args.name,
        "P": p,
        "L": ell,
        "J_X": len(ex),
        "J_Z": len(ez),
        "coordinate_order": "q=L*lift+slot",
        "block_convention": payload["block_convention"],
    }
    args.report.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.report.with_suffix(args.report.suffix + ".tmp")
    temporary.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    temporary.replace(args.report)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
