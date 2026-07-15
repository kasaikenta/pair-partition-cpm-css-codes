#!/bin/sh
set -eu

if [ "$#" -ne 4 ]; then
    echo "usage: $0 INPUT LOWER_LIMIT UPPER_LIMIT THREADS" >&2
    exit 2
fi

input=$1
lower=$2
upper=$3
threads=$4
name=$(basename "$input" .cpm)
mkdir -p results

for side in X Z; do
    for weight in "$lower" "$upper"; do
        output="results/${name}_${side}_w${weight}.json"
        ./cpm_distance --input "$input" --mode css --side "$side" \
            --max-weight "$weight" --threads "$threads" --quiet \
            --output "$output" >/dev/null
        ./verify_certificate.py --input "$input" --certificate "$output"
    done
done
