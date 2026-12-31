#!/usr/bin/env bash
# Reproduce the 57 exact arithmetic comparisons in the mixed band archive.
# Requires Python 3 and, for even_cross.py, SymPy. Run from any directory.
set -euo pipefail
cd "$(dirname "$0")/../../../../.."
unset PYTHONPATH PYTHONOPTIMIZE
count=0
check_log() {
    local script="$1" log="$2" flags="${3:--ISB}"
    printf '%2d  %s/%s\n' "$((count+1))" "${PWD##*/}" "$script"
    python3 "$flags" "$script" | diff -u "$log" -
    count=$((count+1))
}

cd solo16
check_log even_check.py even.log
check_log even_cross.py even-cross.log -B
cd ../general16/repeated/mixed/twice/integer
check_log torow.py torow.log
check_log repeat.py repeat.log
cd ../row
check_log row.py row.log
check_log padded.py padded.log
cd ../even
check_log reduce.py reduce.log
check_log scan.py scan.log
cd ..
check_log layers.py layers.log
check_log mesh.py mesh.log
cd ../../half/cover
check_log cover.py cover.log
check_log cross.py cross.log
cd ../rotations
check_log aligned.py aligned.log
check_log aligned_cross.py aligned.log
check_log twelve.py twelve.log
check_log repeat.py repeat.log
cd ../faces
check_log prices.py prices.log
check_log independent.py prices.log
check_log bounds.py bounds.log
cd ../pairs
check_log cross.py cross.log
check_log pairs.py pairs.log
cd ..
check_log roots.py roots.log
check_log half.py half.log
check_log verify.py verify.log
cd ../anchor
check_log anchor.py anchor.log
check_log large.py large.log
cd ../mixed/modules
check_log bands.py bands.log
check_log fixed.py fixed.log
check_log singular.py singular.log
cd ../field
check_log check.py check.log
check_log prime.py prime.log
check_log repeat.py repeat.log
cd ../planes
check_log penalty.py penalty.log
check_log layers.py layers.log
check_log independent.py independent.log
cd ..
check_log separated.py separated.log
check_log integer.py integer.log
check_log repeat.py repeat.log
check_log example.py example.log
cd ../oddall
check_log table.py table.log
check_log verify.py verify.log
cd ../oddorder
check_log check.py check.log
check_log independent.py independent.log
cd ../three
check_log check.py check.log
check_log reduce.py reduce.log
check_log independent.py independent.log
cd ../index
check_log table.py table.log
check_log indices.py indices.log
cd ../odd/integer
check_log table.py table.log
check_log crosscheck.py crosscheck.log
cd ../layers/slice
check_log gridcheck.py gridcheck.log
check_log verify.py verify.log
cd ..
check_log count.py count.log
check_log finish.py finish.log
cd ..
check_log stars.py stars.log
check_log labels.py labels.log
cd ../../defect/interpolate/full/even/quad/reverse/occupancy
check_log finite.py finite.log
test "$count" = 57
printf 'All %s logs matched.\n' "$count"
