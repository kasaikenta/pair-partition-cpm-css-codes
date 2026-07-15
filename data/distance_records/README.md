# Distance Records

This directory contains the records used for the distance entries in the
accompanying paper.

For the column-weight-three instances, each directory contains four files:

- `distance_X_lower.json`
- `distance_Z_lower.json`
- `distance_X_witness.json`
- `distance_Z_witness.json`

The lower-bound files are exhaustive-search records.  They record completed
root ranges and `complete: true, found: false`; they are not independently
checkable proof traces by themselves.  The witness files contain explicit
non-stabilizer zero-syndrome representatives, which are checked by
`software/cpm_distance/verify_certificate.py`.

For the column-weight-four instances, the CI-checkable records use the same
`cpm-distance-certificate-v1` schema when an explicit fixed-matrix check is
available:

- `qc_276_98_14`: `distance_X_lower.json`, `distance_Z_lower.json`,
  `distance_X_witness.json`, and `distance_Z_witness.json`.
- `qc_372_130_16`, `qc_518_228_16`, and `qc_848_430_18`: retained summary,
  lower-bound, and witness records from the original construction audit.
- `qc_574_252_18`: `distance_X_lower.json`, `distance_Z_lower.json`, and
  `distance_X_witness.json`.  The X-side witness gives the matching upper
  bound once both CSS sides have the lower bound.
- `qc_944_478_ge20`: `distance_X_lower.json` proves the X-side lower bound
  through weight 18.  The separate `css_swap_audit.json` records the coordinate
  isometry used to transfer the lower bound to the other CSS side.  No
  upper-bound witness is claimed.

Some non-schema JSON files are retained as search logs.  Their
`prepublication_candidate_sha256` fields identify the search candidate used in
that log, not the public CPM file.  Fixed public CPM files are identified by
the `public_cpm_sha256` fields and by `data/manifest-sha256.txt`.

GitHub Actions validates construction data, explicit witnesses, record schema
consistency, and the verifier on small exhaustive test cases.  Full
lower-bound searches are reproduced by the separately documented commands and
are not rerun in routine CI.
