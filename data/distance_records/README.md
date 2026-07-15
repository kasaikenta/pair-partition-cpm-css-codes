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

For the column-weight-four instances, the public records are grouped as
`distance_summary.json`, `distance_lower.json`, and `distance_witnesses.json`.
The `qc_848_430_18` upper-bound record contains an X-side weight-18 witness;
the code distance is exact because both CSS sides have the recorded lower
bound and one side has this matching upper-bound witness.

GitHub Actions validates construction data, explicit witnesses, record schema
consistency, and the verifier on small exhaustive test cases.  Full
lower-bound searches are reproduced by the separately documented commands and
are not rerun in routine CI.
