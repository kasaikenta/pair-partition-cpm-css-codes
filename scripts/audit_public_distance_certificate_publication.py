#!/usr/bin/env python3
"""Create the definitive row-by-row audit table for a staged publication."""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
VERIFIER = ROOT / "scripts/verify_public_certificate_bundle.py"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def atomic_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(text, encoding="utf-8")
    temporary.replace(path)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("publication_root", type=Path)
    parser.add_argument("--json-output", type=Path, required=True)
    parser.add_argument("--markdown-output", type=Path, required=True)
    args = parser.parse_args()
    rows = []
    failures = []
    for directory in sorted(args.publication_root.glob("qc_*")):
        index_path = directory / "verification_index.json"
        if not index_path.is_file():
            continue
        verification = subprocess.run(
            ["python3", str(VERIFIER), "--index", str(index_path)],
            text=True,
            capture_output=True,
        )
        verifier_passed = verification.returncode == 0
        verifier_result = None
        if verifier_passed:
            try:
                verifier_result = json.loads(verification.stdout.strip().splitlines()[-1])
            except (IndexError, json.JSONDecodeError):
                verifier_passed = False
        if not verifier_passed:
            failures.append({
                "directory": directory.name,
                "stderr": verification.stderr,
                "stdout": verification.stdout,
            })
        index = json.loads(index_path.read_text(encoding="utf-8"))
        manifest_path = directory / index["artifact_manifest"]
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        by_role: dict[str, list[dict]] = {}
        for artifact in manifest["artifacts"]:
            by_role.setdefault(artifact["role"], []).append(artifact)
        fixed = directory / index["fixed_input"]["path"]
        upper_result_path = directory / index["upper_bound"][
            "independent_verification"
        ]
        upper_result = json.loads(upper_result_path.read_text(encoding="utf-8"))
        archive = directory / index["certificate_bundle"]["path"]
        lower_artifacts = (
            by_role.get("lower_certificate", []) + by_role.get("lower_archive", [])
        )
        row = {
            "code": index["code"],
            "status": index["claim"]["status"],
            "fixed_input": {
                "path": index["fixed_input"]["path"],
                "sha256": index["fixed_input"]["sha256"],
                "hash_recomputed_match": sha256(fixed) == index["fixed_input"]["sha256"],
            },
            "lower_bound": {
                "claimed": index["claim"]["lower_bound"],
                "certificate_payload_count": len(lower_artifacts),
                "complete_payload_available": bool(lower_artifacts),
                "coverage_or_retry_results": [
                    item["path"]
                    for role in ("coverage", "retry_manifest")
                    for item in by_role.get(role, [])
                ],
            },
            "upper_bound": {
                "claimed": index["claim"]["upper_bound"],
                "logical_vectors": index["upper_bound"]["vectors"],
                "logical_vectors_sha256": index["upper_bound"]["vectors_sha256"],
                "independent_verification_passed": upper_result.get(
                    "verification_passed"
                ) is True,
                "zero_syndrome_and_outside_stabilizer": bool(
                    upper_result.get("verified")
                ) and not upper_result.get("failures"),
            },
            "xz_transfer": {
                "used": index["lower_bound"]["transfer_used"],
                "proofs": [item["path"] for item in by_role.get("xz_transfer", [])],
            },
            "coordinate_equivalence": {
                "used": index["lower_bound"]["coordinate_equivalence_used"],
                "proofs": [
                    item["path"]
                    for item in by_role.get("coordinate_equivalence", [])
                ],
            },
            "certificate_bundle": {
                "path": index["certificate_bundle"]["path"],
                "sha256": index["certificate_bundle"]["sha256"],
                "hash_recomputed_match": sha256(archive)
                == index["certificate_bundle"]["sha256"],
            },
            "verification_index_sha256": sha256(index_path),
            "independent_verifier_result_available": index[
                "independent_verifier_result_available"
            ],
            "bundle_verifier_passed": verifier_passed,
            "independent_reverification": verifier_result,
            "verifier_commands": index["verifier_commands"],
            "publication_links": {
                "verification_index": f"{directory.name}/verification_index.json",
                "certificate_bundle": f"{directory.name}/certificate_bundle.tar.gz",
                "sha256_sums": f"{directory.name}/SHA256SUMS",
            },
        }
        row["row_audit_passed"] = all([
            row["status"] == "exact_distance_machine_verified",
            row["fixed_input"]["hash_recomputed_match"],
            row["lower_bound"]["complete_payload_available"],
            row["upper_bound"]["independent_verification_passed"],
            row["upper_bound"]["zero_syndrome_and_outside_stabilizer"],
            row["certificate_bundle"]["hash_recomputed_match"],
            row["independent_verifier_result_available"],
            row["bundle_verifier_passed"],
            (not row["xz_transfer"]["used"] or bool(row["xz_transfer"]["proofs"])),
            (
                not row["coordinate_equivalence"]["used"]
                or bool(row["coordinate_equivalence"]["proofs"])
            ),
        ])
        rows.append(row)

    report = {
        "schema": "public-distance-certificate-definitive-audit-v2",
        "publication_root": str(args.publication_root),
        "code_count": len(rows),
        "all_rows_passed": len(rows) == 69 and all(row["row_audit_passed"] for row in rows),
        "failed_row_count": sum(not row["row_audit_passed"] for row in rows),
        "bundle_verifier_failures": failures,
        "rows": rows,
    }
    atomic_text(args.json_output, json.dumps(report, indent=2) + "\n")
    markdown = [
        "# Public minimum-distance certificate audit",
        "",
        f"Rows audited: **{len(rows)}**; all passed: **{report['all_rows_passed']}**.",
        "",
        "| code | fixed input SHA-256 | lower payload | upper vector | X/Z transfer | equivalence | independent verifier | bundle SHA-256 | result |",
        "|---|---|---:|---|---|---|---|---|---|",
    ]
    for row in rows:
        code = "[[" + ",".join(map(str, row["code"])) + "]]"
        markdown.append(
            "| " + " | ".join([
                code,
                f"`{row['fixed_input']['sha256']}`",
                str(row["lower_bound"]["certificate_payload_count"]),
                "pass" if row["upper_bound"]["independent_verification_passed"] else "fail",
                "proved" if row["xz_transfer"]["used"] else "not used",
                "proved" if row["coordinate_equivalence"]["used"] else "not used",
                "pass" if row["bundle_verifier_passed"] else "fail",
                f"`{row['certificate_bundle']['sha256']}`",
                "pass" if row["row_audit_passed"] else "fail",
            ]) + " |"
        )
    markdown.append("")
    atomic_text(args.markdown_output, "\n".join(markdown))
    master_path = args.publication_root / "master_manifest.json"
    if master_path.is_file():
        master = json.loads(master_path.read_text(encoding="utf-8"))
        master["all_exact_distance_machine_verified"] = report["all_rows_passed"]
        master["independent_audit"] = {
            "path": args.json_output.name,
            "sha256": sha256(args.json_output),
            "schema": report["schema"],
            "all_rows_passed": report["all_rows_passed"],
        }
        atomic_text(master_path, json.dumps(master, indent=2) + "\n")
    if not report["all_rows_passed"]:
        raise SystemExit("publication audit failed")
    print(json.dumps({
        "all_rows_passed": True,
        "code_count": len(rows),
        "json_output": str(args.json_output),
        "markdown_output": str(args.markdown_output),
    }, indent=2))


if __name__ == "__main__":
    main()
