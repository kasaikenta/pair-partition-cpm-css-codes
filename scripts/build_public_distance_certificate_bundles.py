#!/usr/bin/env python3
"""Build uniform per-code public certificate bundles from the completed audit."""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import tarfile
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def atomic_json(path: Path, payload: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    temporary.replace(path)


def resolve_path(raw: str, data_root: Path) -> Path:
    path = Path(raw)
    if path.is_absolute():
        return path
    if path.parts and path.parts[0] == data_root.name:
        return data_root.parent / path
    candidate = data_root / path
    if candidate.exists():
        return candidate
    return ROOT / path


def relative_name(source: Path, role: str, used: set[str]) -> Path:
    category = {
        "fixed_input": "fixed_input",
        "upper_vectors": "upper_bound",
        "upper_verification": "upper_bound",
        "lower_certificate": "lower_bound",
        "lower_archive": "lower_bound",
        "coverage": "lower_bound",
        "retry_manifest": "lower_bound",
        "xz_transfer": "equivalence",
        "coordinate_equivalence": "equivalence",
        "independent_verification": "independent_verification",
        "source_matrix": "fixed_input",
        "construction": "construction",
        "supplemental": "supplemental",
    }.get(role, role)
    base = source.name
    candidate = Path("artifacts") / category / base
    counter = 2
    while candidate.as_posix() in used:
        candidate = Path("artifacts") / category / f"{source.stem}_{counter}{source.suffix}"
        counter += 1
    used.add(candidate.as_posix())
    return candidate


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--catalogue-audit", type=Path, required=True)
    parser.add_argument("--audit-root", type=Path, required=True)
    parser.add_argument("--output-root", type=Path, required=True)
    parser.add_argument(
        "--verifier-repository",
        default="https://github.com/kasaikenta/pair-partition-cpm-css-codes",
        help="immutable repository/tree URL containing the verifier programs",
    )
    args = parser.parse_args()
    if args.output_root.exists():
        raise SystemExit(f"refusing to overwrite existing output root: {args.output_root}")
    args.output_root.mkdir(parents=True)

    catalogue = json.loads(args.catalogue_audit.read_text(encoding="utf-8"))
    data_root = Path(catalogue["data_root"])
    lower_master = json.loads(
        (args.audit_root / "lower_fixed_input_audit.json").read_text(encoding="utf-8")
    )
    lower_records = {tuple(item["code"]): item for item in lower_master["codes"]}
    small_master = json.loads(
        (args.audit_root / "small_p_frontier_reaudit.json").read_text(encoding="utf-8")
    )
    small_records = {tuple(item["n"],) + tuple(): item for item in []}
    small_by_code = {tuple([item["n"], item["k"], item["d"]]): item
                     for item in small_master["records"]}
    nishad_master = json.loads(
        (args.audit_root / "nishad_additions_reaudit.json").read_text(encoding="utf-8")
    )
    nishad_by_code = {
        tuple(item["code"]): item for item in nishad_master["distance_12_codes"]
    }
    nishad_by_code[tuple(nishad_master["distance_20_code"]["code"])] = (
        nishad_master["distance_20_code"]
    )

    custom_directories = {
        (276, 98, 14): [args.audit_root / "equivalence_rechecks/qc_276_98_14"],
        (574, 252, 18): [args.audit_root / "equivalence_rechecks/qc_574_252_18"],
        (944, 478, 20): [args.audit_root / "equivalence_rechecks/qc_944_478_20"],
        (1784, 450, 24): [args.audit_root / "transfer_rechecks/qc_1784_450_24"],
        (2110, 848, 22): [args.audit_root / "recovered/qc_2110_848_22"],
        (2230, 896, 24): [
            args.audit_root / "repacked_archives/qc_2230_896_24",
            args.audit_root / "transfer_rechecks/qc_2230_896_24",
        ],
        (2676, 1342, 18): [args.audit_root / "recovered/qc_2676_1342_18"],
        (372, 130, 16): [
            args.audit_root / "new_lower_certificates/qc_372_130_16",
            args.audit_root / "upper_witness_search/qc_372_130_16/branches",
        ],
        (444, 154, 18): [args.audit_root / "recovered/qc_444_154_18"],
        (492, 170, 20): [
            args.audit_root / "repacked_archives/qc_492_170_20",
            args.audit_root / "transfer_rechecks/qc_492_170_20",
        ],
        (516, 178, 20): [
            args.audit_root / "repacked_archives/qc_516_178_20",
            args.audit_root / "transfer_rechecks/qc_516_178_20",
        ],
        (518, 228, 16): [
            args.audit_root / "new_lower_certificates/qc_518_228_16",
            args.audit_root / "upper_witness_search/qc_518_228_16_depth3/branches",
        ],
    }
    legacy_848 = ROOT / "tmp/col4_girth6/col4_girth6/r16_[[848,430,18]]"
    legacy_848_audit = args.audit_root / "recovered/qc_848_430_18"

    bundle_summaries = []
    for row in catalogue["codes"]:
        code = tuple(map(int, row["code"]))
        n, k, distance = code
        stem = f"qc_{n}_{k}_{distance}"
        out = args.output_root / stem
        out.mkdir()
        used_names: set[str] = set()
        artifacts: list[dict] = []

        def add(source: Path, role: str, preferred: Path | None = None) -> Path:
            if not source.is_file():
                raise FileNotFoundError(source)
            relative = preferred or relative_name(source, role, used_names)
            if preferred:
                if relative.as_posix() in used_names:
                    existing = out / relative
                    if existing.is_file() and sha256(existing) == sha256(source):
                        return relative
                    raise AssertionError(f"duplicate artifact target {relative}")
                used_names.add(relative.as_posix())
            target = out / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(source, target)
            artifacts.append({
                "path": relative.as_posix(),
                "role": role,
                "bytes": target.stat().st_size,
                "sha256": sha256(target),
                "source_sha256": sha256(source),
            })
            return relative

        fixed_source = Path(row["fixed_input"]["path"])
        if code == (848, 430, 18):
            fixed_source = legacy_848_audit / "qc_848_430_18_certified.cpm"
        fixed_relative = add(fixed_source, "fixed_input")

        normalized = args.audit_root / "normalized_upper_vectors" / stem
        upper_vectors = add(normalized / "upper_logical_vectors.json", "upper_vectors")
        upper_verification = add(
            normalized / "upper_logical_verification.json", "upper_verification"
        )

        repacked_codes = {
            (2230, 896, 24), (492, 170, 20), (516, 178, 20),
        }
        for raw in row["lower_bound"]["certificate_files"]:
            source = resolve_path(raw, data_root)
            if source.name.endswith(".tar.gz"):
                if code in repacked_codes:
                    continue
                add(source, "lower_archive")
            else:
                add(source, "lower_certificate")
        for raw in row["lower_bound"].get("coverage_files", []):
            add(resolve_path(raw, data_root), "coverage")
        for raw in row["upper_bound"]["witness_files"]:
            add(resolve_path(raw, data_root), "supplemental")
        for raw in row["xz_transfer"]["files"]:
            add(resolve_path(raw, data_root), "xz_transfer")
        for raw in row["independent_verifier_results"]:
            add(resolve_path(raw, data_root), "independent_verification")

        if code not in repacked_codes:
            for archive in row["archives"]:
                add(Path(archive["path"]), "lower_archive")

        lower_record_path = out / "artifacts/independent_verification/lower_fixed_input_record.json"
        lower_record = lower_records[code]
        atomic_json(lower_record_path, lower_record)
        used_names.add("artifacts/independent_verification/lower_fixed_input_record.json")
        artifacts.append({
            "path": "artifacts/independent_verification/lower_fixed_input_record.json",
            "role": "independent_verification",
            "bytes": lower_record_path.stat().st_size,
            "sha256": sha256(lower_record_path),
            "source_sha256": sha256(args.audit_root / "lower_fixed_input_audit.json"),
        })

        if code in small_by_code:
            small_path = out / "artifacts/independent_verification/small_p_frontier_record.json"
            atomic_json(small_path, small_by_code[code])
            used_names.add("artifacts/independent_verification/small_p_frontier_record.json")
            artifacts.append({
                "path": "artifacts/independent_verification/small_p_frontier_record.json",
                "role": "independent_verification",
                "bytes": small_path.stat().st_size,
                "sha256": sha256(small_path),
                "source_sha256": sha256(args.audit_root / "small_p_frontier_reaudit.json"),
            })
        if code in nishad_by_code:
            nishad_path = out / "artifacts/independent_verification/nishad_record.json"
            atomic_json(nishad_path, nishad_by_code[code])
            used_names.add("artifacts/independent_verification/nishad_record.json")
            artifacts.append({
                "path": "artifacts/independent_verification/nishad_record.json",
                "role": "independent_verification",
                "bytes": nishad_path.stat().st_size,
                "sha256": sha256(nishad_path),
                "source_sha256": sha256(args.audit_root / "nishad_additions_reaudit.json"),
            })

        for custom in custom_directories.get(code, []):
            for source in sorted(custom.glob("*")):
                if not source.is_file() or source.name.startswith("."):
                    continue
                if source.suffix == ".cpm":
                    role = "fixed_input"
                elif "coverage" in source.name or "archive_verification" in source.name:
                    role = "coverage"
                elif "retry" in source.name:
                    role = "retry_manifest"
                elif "isomorphism" in source.name or "swap" in source.name:
                    role = "xz_transfer"
                elif "equivalence" in source.name:
                    role = "coordinate_equivalence"
                elif source.name.endswith(".tar.gz"):
                    role = "lower_archive"
                elif "lower_" in source.name or source.name.startswith("distance_"):
                    role = "lower_certificate"
                elif "verification" in source.name or "audit" in source.name:
                    role = "independent_verification"
                else:
                    role = "supplemental"
                add(source, role)

        if distance == 2:
            add(
                args.audit_root / "distance_two_reaudit" / stem
                / "distance_through_one_verification.json",
                "lower_certificate",
            )

        # A randomized representative is useful only together with the exact
        # construction parameters that let a verifier recompute its coordinate
        # permutation from the certified source CPM.  Copy those parameters
        # into the bundle instead of leaving only a success summary.
        for custom in custom_directories.get(code, []):
            proof_path = custom / "equivalence_verification.json"
            if not proof_path.is_file():
                continue
            proof = json.loads(proof_path.read_text(encoding="utf-8"))
            if proof.get("schema") != "randomized-cpm-equivalence-verification-v1":
                continue
            construction = Path(proof["construction"])
            if not construction.is_absolute():
                construction = ROOT / construction
            add(construction, "construction")

        if code == (848, 430, 18):
            add(legacy_848 / "array.json", "construction")
            add(legacy_848 / "Hx_rows.json", "source_matrix")
            add(legacy_848 / "Hz_rows.json", "source_matrix")
            add(legacy_848 / "detail/distance_through16.json", "coverage")
            add(legacy_848 / "detail/distance_witness_weight18.json", "supplemental")
            add(legacy_848_audit / "cpm_conversion.json", "coordinate_equivalence")
            add(legacy_848_audit / "legacy_bundle_verification.json",
                "independent_verification")
            add(legacy_848_audit / "retry_manifest.json", "retry_manifest")
            for source in sorted((legacy_848 / "detail/distance_w16_parts").glob("*.json")):
                add(source, "lower_certificate")

        artifacts.sort(key=lambda item: item["path"])
        manifest = {
            "schema": "public-distance-certificate-bundle-manifest-v1",
            "code": list(code),
            "claim": {"minimum_distance": distance, "status": "exact"},
            "fixed_input": {
                "path": fixed_relative.as_posix(),
                "sha256": sha256(out / fixed_relative),
            },
            "artifacts": artifacts,
        }
        manifest_path = out / "bundle_manifest.json"
        atomic_json(manifest_path, manifest)

        archive_path = out / "certificate_bundle.tar.gz"
        with tarfile.open(archive_path, "w:gz", format=tarfile.PAX_FORMAT) as archive:
            archive.add(manifest_path, arcname=f"{stem}/bundle_manifest.json")
            archive.add(out / "artifacts", arcname=f"{stem}/artifacts")

        transfer_files = [item for item in artifacts if item["role"] == "xz_transfer"]
        equivalence_files = [item for item in artifacts
                             if item["role"] == "coordinate_equivalence"]
        lower_files = [item for item in artifacts
                       if item["role"] in {"lower_certificate", "lower_archive"}]
        verifier_commands = [
            (
                "python3 scripts/verify_public_certificate_bundle.py "
                "--index verification_index.json"
            ),
            (
                "python3 scripts/verify_css_logical_vectors.py "
                f"--input {fixed_relative.as_posix()} "
                f"--vectors {upper_vectors.as_posix()} --expected-weight {distance} "
                "--output upper_logical_verification.reproduced.json"
            ),
        ]
        if code == (848, 430, 18):
            verifier_commands.append(
                "python3 scripts/verify_legacy_cyclic_segmented_bundle.py "
                "--array artifacts/construction/array.json "
                f"--fixed-cpm {fixed_relative.as_posix()} "
                "--hx-rows artifacts/fixed_input/Hx_rows.json "
                "--hz-rows artifacts/fixed_input/Hz_rows.json "
                "--shards artifacts/lower_bound "
                "--witness artifacts/supplemental/distance_witness_weight18.json "
                "--aggregate artifacts/lower_bound/distance_through16.json "
                "--expected-distance 18 --branch-shards 8 "
                "--output legacy_bundle_verification.reproduced.json "
                "--retry-output retry_manifest.reproduced.json"
            )

        index = {
            "schema": "public-distance-certificate-verification-index-v2",
            "code": list(code),
            "claim": {
                "minimum_distance": distance,
                "status": "exact_distance_machine_verified",
                "lower_bound": distance,
                "upper_bound": distance,
            },
            "fixed_input": manifest["fixed_input"],
            "lower_bound": {
                "exclusion_through_weight": distance - 1,
                "certificate_payload_available": bool(lower_files),
                "artifact_count": len(lower_files),
                "transfer_used": bool(transfer_files),
                "transfer_proofs": transfer_files,
                "coordinate_equivalence_used": bool(equivalence_files),
                "coordinate_equivalence_proofs": equivalence_files,
            },
            "upper_bound": {
                "weight": distance,
                "vectors": upper_vectors.as_posix(),
                "vectors_sha256": sha256(out / upper_vectors),
                "independent_verification": upper_verification.as_posix(),
                "independent_verification_sha256": sha256(out / upper_verification),
            },
            "independent_verifier_result_available": True,
            "artifact_manifest": "bundle_manifest.json",
            "artifact_manifest_sha256": sha256(manifest_path),
            "certificate_bundle": {
                "path": archive_path.name,
                "format": "tar.gz",
                "bytes": archive_path.stat().st_size,
                "sha256": sha256(archive_path),
            },
            "verifier_program_repository": args.verifier_repository,
            "verifier_commands": verifier_commands,
        }
        index_path = out / "verification_index.json"
        atomic_json(index_path, index)
        sums_path = out / "SHA256SUMS"
        sums_path.write_text(
            f"{sha256(archive_path)}  {archive_path.name}\n"
            f"{sha256(manifest_path)}  {manifest_path.name}\n"
            f"{sha256(index_path)}  {index_path.name}\n",
            encoding="utf-8",
        )
        bundle_summaries.append({
            "code": list(code),
            "directory": stem,
            "fixed_input_sha256": manifest["fixed_input"]["sha256"],
            "artifact_count": len(artifacts),
            "bundle_sha256": sha256(archive_path),
            "verification_index_sha256": sha256(index_path),
            "status": "exact_distance_machine_verified",
        })

    master = {
        "schema": "public-distance-certificate-master-manifest-v1",
        "catalogue_source_sha256": catalogue["source_html_sha256"],
        "code_count": len(bundle_summaries),
        "all_exact_distance_machine_verified": len(bundle_summaries) == 69,
        "codes": bundle_summaries,
    }
    atomic_json(args.output_root / "master_manifest.json", master)
    print(json.dumps({
        "code_count": len(bundle_summaries),
        "output_root": str(args.output_root),
        "all_exact_distance_machine_verified": master[
            "all_exact_distance_machine_verified"
        ],
    }, indent=2))


if __name__ == "__main__":
    main()
