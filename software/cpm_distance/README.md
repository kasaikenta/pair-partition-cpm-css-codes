# CPM minimum-distance search

`cpm_distance` performs the complete low-weight search used for the finite
CPM-based CSS instances.  It supports arbitrary binary CPM block-row counts;
no fixed column weight is built into the search.

For CSS mode, side `X` searches the quotient defined by `H_Z` checks modulo
the row space of `H_X`, and side `Z` searches the quotient with `X` and `Z`
interchanged.  Classical mode searches nonzero words in the kernel of the
selected matrix and does not perform a row-space quotient test.

Build:

```sh
make -C software/cpm_distance
```

First construct the `.cpm` files from the repository root:

```sh
python3 scripts/construct_pair_partition_cpm_css_codes.py
```

Example lower-bound and witness searches:

```sh
mkdir -p output/distance

software/cpm_distance/cpm_distance \
  --input output/constructed_instances/qc_590_240_12/qc_590_240_12.cpm \
  --mode css --side X --max-weight 11 --threads 10 \
  --output output/distance/qc_590_240_12_X_w11.json

software/cpm_distance/cpm_distance \
  --input output/constructed_instances/qc_590_240_12/qc_590_240_12.cpm \
  --mode css --side X --max-weight 12 --threads 10 \
  --output output/distance/qc_590_240_12_X_w12.json
```

A lower-bound run is conclusive only when the JSON output has
`"complete": true` and `"found": false`.  A run with `"found": true` gives a
non-stabilizer representative and therefore an upper bound at the reported
weight.

For prime-lift inputs, QC root reduction fixes one selected lift coordinate to
zero and searches one root per base-column type.  The program checks that `P`
is prime and that `max_weight < P` before enabling this reduction.  Use
`--no-qc-reduce` for a generic full-root search.
