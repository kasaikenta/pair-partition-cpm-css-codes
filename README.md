# Pair-Partition CPM CSS Codes

This repository contains construction and verification utilities for the
pair-partition construction of circulant-permutation-matrix (CPM) based
Calderbank--Shor--Steane (CSS) quantum low-density parity-check codes.

Authors: Koki Okada and Kenta Kasai.

License: not yet specified.

If you use this code or the bundled instances, cite the accompanying paper:

```bibtex
@unpublished{okadaKasaiPairPartitionCPM2026,
  author = {Koki Okada and Kenta Kasai},
  title  = {Pair-Partition Constructions for CPM-Based Quantum LDPC Codes},
  note   = {Manuscript},
  year   = {2026}
}
```

The construction data are also summarized at:

<https://kasai.ict.eng.isct.ac.jp/pair_partition_cpm_css_codes_20260714.html>

## Contents

- `data/reconstructed_instances/`: pair-partition arrays and CPM exponent
  arrays for the finite instances discussed in the paper.
- `scripts/construct_pair_partition_cpm_css_codes.py`: builds `H_X` and `H_Z`
  from `(M_ij)`, `(e_jl)`, and `(d_jl)`, and checks the construction
  conditions.
- `scripts/search_inequivalent_pair_partition_cpm_css_codes.py`: samples new
  exponent assignments from the same paired-difference equations and screens
  them for rank, girth, and graph invariants.
- `software/cpm_distance/`: C++ low-weight search used to certify CSS distance
  lower bounds and to find non-stabilizer representatives.

## Setup

Python 3.10 or later is recommended.  The construction script uses only the
standard library.  The inequivalent-candidate search uses `numpy` and
`networkx`.

```sh
python3 -m pip install -r requirements.txt
```

Build the optional C++ distance verifier:

```sh
make -C software/cpm_distance
```

## Construct the Bundled Instances

From the repository root:

```sh
python3 scripts/construct_pair_partition_cpm_css_codes.py
```

This writes `.cpm` files, sparse row lists, and audit JSON files to
`output/constructed_instances/`.

## Search for a New Candidate

The search script keeps the same algebraic construction but samples new
solutions of the paired-difference equations.  A small example command is:

```sh
python3 scripts/search_inequivalent_pair_partition_cpm_css_codes.py \
  --instances qc_590_240_12 \
  --samples 200 \
  --sampler near-source \
  --output output/search_qc_590_240_12
```

The search output is a candidate record and a `.cpm` file.  A distance claim
requires a separate complete low-weight search; see `software/cpm_distance/`.

## Bundled Instances

| instance | [[n,k,d]] | girth | (J,L) | P |
| --- | ---: | ---: | ---: | ---: |
| `qc_424_110_12` | `[[424,110,12]]` | 6 | (3,8) | 53 |
| `qc_530_216_12` | `[[530,216,12]]` | 6 | (3,10) | 53 |
| `qc_590_240_12` | `[[590,240,12]]` | 6 | (3,10) | 59 |
| `qc_1524_766_14` | `[[1524,766,14]]` | 6 | (3,12) | 127 |
| `qc_3122_1788_16` | `[[3122,1788,16]]` | 6 | (3,14) | 223 |
| `qc_372_130_16` | `[[372,130,16]]` | 6 | (4,12) | 31 |
| `qc_518_228_16` | `[[518,228,16]]` | 6 | (4,14) | 37 |
| `qc_848_430_18` | `[[848,430,18]]` | 6 | (4,16) | 53 |

The values of `d` are the distances reported in the accompanying paper.  The
construction script checks the matrix construction data; the distance verifier
is provided separately so that distance searches can be rerun when needed.
