# Pair-Partition CPM CSS Software

This repository provides construction, search, and verification software for
pair-partition circulant-permutation-matrix (CPM) based
Calderbank--Shor--Steane (CSS) quantum low-density parity-check codes.

Authors: Koki Okada and Kenta Kasai.

## Code data and software

The project webpage is the authoritative catalogue for the reported code
parameters, fixed exponent arrays, CPM matrices, distance records, logical
representatives, and SHA-256 manifests:

<https://kasai.ict.eng.isct.ac.jp/pair_partition_cpm_css_codes_20260714.html>

This GitHub repository is the software distribution.  Instance files retained
under `data/` are program inputs and regression fixtures; they are not a second
code catalogue.  Use the project webpage for the current list of reported
codes and their verified parameters.

If you use the software, cite the accompanying paper:

```bibtex
@unpublished{okadaKasaiPairPartitionCPM2026,
  author = {Koki Okada and Kenta Kasai},
  title  = {Pair-Partition Constructions for CPM-Based Quantum LDPC Codes},
  note   = {Manuscript},
  year   = {2026}
}
```

## Software

- `scripts/construct_pair_partition_cpm_css_codes.py`: constructs `H_X` and
  `H_Z` from `(M_ij)`, `(e_jl)`, and `(d_jl)`, then checks the construction
  conditions.
- `scripts/search_inequivalent_pair_partition_cpm_css_codes.py`: samples
  exponent assignments satisfying the paired-difference equations and screens
  them using rank, girth, and graph invariants.
- `software/cpm_distance/`: C++ low-weight search for CSS distance lower-bound
  verification and non-stabilizer representatives.
- `.github/workflows/smoke.yml`: reconstructs test fixtures, builds the distance
  verifier, runs small exhaustive tests, and checks schema-compatible records.

The workflow does not rerun the large lower-bound searches.

## Setup

Python 3.10 or later is recommended.  The construction script uses only the
standard library.  The candidate search additionally uses `numpy` and
`networkx`.

```sh
python3 -m pip install -r requirements.txt
```

Build the optional C++ distance verifier:

```sh
make -C software/cpm_distance
```

## Construct the test fixtures

From the repository root, run:

```sh
python3 scripts/construct_pair_partition_cpm_css_codes.py
```

This writes CPM files, sparse row lists, and audit records to
`output/constructed_instances/`.  The inputs under `data/` exist to exercise
the programs and reproduce software checks.  Their descriptive metadata is
maintained on the project webpage.

## Search for a candidate

The search script samples solutions of the paired-difference equations.  For
example:

```sh
python3 scripts/search_inequivalent_pair_partition_cpm_css_codes.py \
  --instances qc_590_240_12 \
  --samples 200 \
  --sampler near-source \
  --output output/search_qc_590_240_12
```

The output is a candidate record and a CPM file.  A distance claim requires a
separate complete low-weight search with `software/cpm_distance/`.

## License

The software and its regression fixtures are released under the MIT License;
see `LICENSE`.
