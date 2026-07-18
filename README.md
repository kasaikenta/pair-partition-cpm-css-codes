# Pair-Partition CPM CSS Codes

This repository contains construction and verification utilities for the
pair-partition construction of circulant-permutation-matrix (CPM) based
Calderbank--Shor--Steane (CSS) quantum low-density parity-check codes.

Authors: Koki Okada and Kenta Kasai.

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
- `data/distance_records/`: exhaustive-search records and explicit witness
  records used for the reported distances.
- `data/forbidden/`: retained forbidden relative-pattern banks used as search
  prefilters.  These are not distance certificates.
- `data/manifest-sha256.txt`: SHA-256 checksums for the public construction,
  distance-record, and retained forbidden-bank files.
- `scripts/construct_pair_partition_cpm_css_codes.py`: builds `H_X` and `H_Z`
  from `(M_ij)`, `(e_jl)`, and `(d_jl)`, and checks the construction
  conditions.
- `scripts/search_inequivalent_pair_partition_cpm_css_codes.py`: samples new
  exponent assignments from the same paired-difference equations and screens
  them for rank, girth, and graph invariants.
- `software/cpm_distance/`: C++ low-weight search used to certify CSS distance
  lower bounds and to find non-stabilizer representatives.
- `LICENSE`: MIT license for the software and associated data files in this
  repository.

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

The GitHub Actions smoke workflow reconstructs the bundled paper instances,
builds the C++ verifier, runs its small exhaustive tests, and checks every
schema-compatible public distance record against the reconstructed `.cpm`
input.  It does not rerun the large lower-bound searches.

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
| `qc_472_122_14` | `[[472,122,14]]` | 6 | (3,8) | 59 |
| `qc_488_126_14` | `[[488,126,14]]` | 6 | (3,8) | 61 |
| `qc_530_216_12` | `[[530,216,12]]` | 6 | (3,10) | 53 |
| `qc_590_240_12` | `[[590,240,12]]` | 6 | (3,10) | 59 |
| `qc_1524_766_14` | `[[1524,766,14]]` | 6 | (3,12) | 127 |
| `qc_3122_1788_16` | `[[3122,1788,16]]` | 6 | (3,14) | 223 |
| `qc_276_98_14` | `[[276,98,14]]` | 6 | (4,12) | 23 |
| `qc_372_130_16` | `[[372,130,16]]` | 6 | (4,12) | 31 |
| `qc_518_228_16` | `[[518,228,16]]` | 6 | (4,14) | 37 |
| `qc_574_252_18` | `[[574,252,18]]` | 6 | (4,14) | 41 |
| `qc_848_430_18` | `[[848,430,18]]` | 6 | (4,16) | 53 |
| `qc_944_478_ge20` | `[[944,478,>=20]]` | 6 | (4,16) | 59 |

The values of `d` are the distances reported in the accompanying paper, except
that `qc_944_478_ge20` is recorded with the certified lower bound `d >= 20`.
The construction script checks the matrix construction data; the distance
verifier is provided separately so that distance searches can be rerun when
needed.

Distance records for the paper instances are under `data/distance_records/`.
For the column-weight-three instances, the `distance_{X,Z}_lower.json` files
are exhaustive-search records and the `distance_{X,Z}_witness.json` files give
explicit non-stabilizer zero-syndrome representatives.  For the
column-weight-four instances, the corresponding summary, lower-bound, and
witness records are stored in the same directory.

## CSS-Side Isometries and Fold-Transversal Clifford Gates

The public records for `qc_574_252_18` and `qc_944_478_ge20` include verified
Hamming-isometric coordinate permutations `pi` satisfying

```text
pi(row(H_X)) = row(H_Z),    pi(row(H_Z)) = row(H_X).
```

The records use these isometries to transfer distance information between the
two CSS sides.  They also have a gate-level consequence: the physical
operation `P_pi H^{\otimes n}` normalizes the stabilizer group, so at the code
level it implements a logical Clifford operation using only single-qubit
Hadamards and a qubit permutation.  This is a Hadamard-type fold-transversal
gate in the sense of [Breuckmann and Burton](https://arxiv.org/abs/2202.06647).

For `qc_574_252_18`, the verified coordinate permutation is a fixed-point-free
involution consisting of 287 disjoint transpositions.  For
`qc_944_478_ge20`, it is likewise a fixed-point-free involution, with 472
disjoint transpositions.  The machine-readable witnesses are
[`qc_574_252_18/css_swap_audit.json`](data/distance_records/qc_574_252_18/css_swap_audit.json)
and
[`qc_944_478_ge20/css_swap_audit.json`](data/distance_records/qc_944_478_ge20/css_swap_audit.json).

This stabilizer-level statement does **not** identify the induced logical gate
with independent Hadamards on all encoded qubits.  The logical symplectic
action may permute or mix logical degrees of freedom and must be computed
separately.  The physical cost and fault-tolerance implications of realizing
the permutation also depend on the hardware connectivity and implementation.

The retained forbidden-pattern bank currently included in this repository is
`data/forbidden/qc_848_430_18_forbidden_patterns.json`, with 27 recorded
patterns for `qc_848_430_18` (one of weight 14 and 26 of weight 16).  These
patterns are search prefilters mined from rejected or neighboring candidates;
they are not used as distance certificates for the published matrix.  The
search-pattern banks for the other bundled paper instances were not retained,
so their bank contents are unknown.  Absence of a retained bank should not be
interpreted as a zero-pattern bank.

The legacy instance `qc_424_110_12` is kept in
`data/reconstructed_instances/qc_424_110_12/` for reproducibility, but it is
not part of Table 1 of the accompanying paper.

## License

This repository is released under the MIT License; see `LICENSE`.
