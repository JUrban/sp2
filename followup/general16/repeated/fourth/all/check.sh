#!/usr/bin/env bash
# Run from any directory in the source tree or the matching export.
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
count=0
compare_log() {
    local script="$1" log="$2" flags="${3:--ISB}"
    count=$((count+1))
    printf '%2d  %s/%s\n' "$count" "${PWD##*/}" "$script"
    python3 "$flags" "$script" | diff -u "$log" -
}
compare_log bounds.py bounds.log
compare_log eight.py eight.log -SB
compare_log audit.py audit.log
cd ../third
compare_log bounds.py bounds.log
compare_log again.py again.log
cd ../../anchor/phase
compare_log verify8.py verify8.log
compare_log verify16.py verify16.log
compare_log audit.py audit.log -B
compare_log coupled/check.py coupled/check.log
count=$((count+1))
printf '%2d  phase/audit.py with the coupled comparison\n' "$count"
python3 -B -c 'import audit; audit.check8(True)' | diff -u coupled/audit.log -
cd quarter
compare_log filter.py filter.log
compare_log audit.py audit.log
test "$count" = 12
printf 'All %s new logs matched. Checking the earlier 57 comparisons.\n' "$count"
bash ../../../mixed/twice/finish/check.sh
echo "All 69 comparisons passed."
