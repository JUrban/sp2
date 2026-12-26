#!/bin/bash
set -eu -o pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.
check_log() {
    venv/bin/python "$1.py" | cmp "$1.log" -
    printf 'Verified %s\n' "$1"
}
for file in contacts frames endpoints bounds faces incidence shape seven cap71 fastcuts; do
    check_log "sprint/a11/review/$file"
done
if [ "${FULL_FLOW:-0}" = "1" ]; then
    check_log sprint/a11/review/cuts
fi
for file in align5 nearest5 margins cross low propagate exceptional sources; do
    check_log "sprint/a48/$file"
done
venv/bin/python sprint/a48/triangle.py
for file in strong sixholes seven eleven; do
    check_log "sprint/a47/stars/$file"
done
