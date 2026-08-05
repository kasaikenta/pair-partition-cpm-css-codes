# Public exact-distance certificate verification

The public catalogue links one directory per CSS code containing:

- `verification_index.json`, with the fixed-input and artifact hashes;
- `bundle_manifest.json`, with every certificate payload and SHA-256 digest;
- `certificate_bundle.tar.gz`, a portable copy of the manifest and artifacts;
- `SHA256SUMS`.

The certificate data remain on the special website.  This repository contains
the construction, search, and verification programs only.

## Uniform verifier

Download or extract one code directory, then run from this repository root:

```sh
python3 scripts/verify_public_certificate_bundle.py \
  --index /path/to/qc_N_K_D/verification_index.json
```

The verifier independently checks:

1. all manifest, fixed-input, artifact, bundle, and `SHA256SUMS` hashes;
2. the fixed CSS matrices, orthogonality, ranks, and claimed dimension;
3. every loose or archived CPM lower-bound certificate and exact partition
   coverage, rejecting incomplete, timeout, and no-witness-only records;
4. deterministic parity extensions used to exclude the next odd weight;
5. randomized-representative coordinate equivalences and X/Z isomorphisms;
6. explicit upper logical vectors for zero syndrome and exclusion from the
   opposite stabilizer row space;
7. the internal members and hashes of the compressed public bundle.

NumPy is required only for fixed inputs distributed as `.npz` files.

## Specialized verifiers

- `scripts/verify_css_logical_vectors.py`: explicit CSS logical vectors.
- `scripts/verify_css_distance_through_one.py`: exhaustive weight-one
  exclusion certificates for distance-two codes.
- `scripts/verify_legacy_cyclic_segmented_bundle.py`: the converted legacy
  segmented bundle, including exact shard coverage and retry scope.
- `scripts/verify_randomized_cpm_equivalence.py`: randomized CPM coordinate
  equivalence and mapped logical supports.
- `scripts/find_xz_affine_cpm_isomorphism.py`: lifted affine X/Z isomorphisms.
- `software/cpm_distance/verify_{first_branch,hybrid_certificate,branch3_rectangular}_coverage.py`:
  deterministic shard-coverage auditors.

The catalogue and master manifest are available at:

<https://kasai.ict.eng.isct.ac.jp/pair_partition_cpm_css_codes_20260714.html>
