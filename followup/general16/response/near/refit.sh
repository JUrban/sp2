#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
p=$(cd "$(dirname "$0")" && pwd)
cd "$(mktemp -d)"
echo "$PWD"
for name in a276_01 a276_02 a276_10 a280_05 a280_10 near20;do
    m=${name:1:3}
    if [[ $name == near20 ]];then m=280;fi
    python -IB "$p/fit.py" "$name" "$m" 69 9 4 5 "0.${name: -2}" >"$name.log" 2>&1 &
done
wait
python -IB "$p/export.py" a276_01 a276_02 a276_10 a280_05 a280_10 near20
sha256sum -c "$p/SHA256SUMS"
