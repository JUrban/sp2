#!/usr/bin/env bash
# Run from any directory. The default tests the new inequalities and model evaluations.
# Use --all to include the preceding pair and obstruction calculations.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$(dirname "$0")"/..
check_band_files() {
    local k
    for k in "$@"; do
        python -B "$k.py" | diff -u "$k.log" -
        printf '%s passed\n' "$k"
    done
}
check_band_files joint/six joint/angles &
physical=$!
check_band_files joint/values arc/models &
integral=$!
check_band_files joint/dual &
second=$!
check_band_files arc/constants arc/band &
main=$!
other=()
if [[ ${1:-} == --all ]]; then
    bash verify_pairs.sh &
    other+=("$!")
    check_band_files levels/{waves,score,space} gauge/{sampling16,budget,peak,models} &
    other+=("$!")
    check_band_files gaps/{gaps,monomials,ripple,allfields,levels} &
    other+=("$!")
fi
status=0
for id in "$main" "$physical" "$integral" "$second" "${other[@]}"; do
    wait "$id" || status=1
done
if [[ $status != 0 ]]; then exit "$status"; fi
printf 'Wider band checks passed.\n'
