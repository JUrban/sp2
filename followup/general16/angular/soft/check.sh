#!/usr/bin/env bash
# Execute the exact checks in this directory, flux, full, caps, whole, wedge, mean, slopes, signed and incidence. Run from a checkout or archive.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
verify_output() {
   local logfile=$1
   shift
   python -B "$@" | diff -u "$logfile.log" -
   printf 'Matched %s.log\n' "$logfile"
}
for f in annulus polar mesh separate perturb spectrum spectrum_cross hole_cost; do
    verify_output "$f" "$f.py"
done
verify_output hole_theta hole_cost.py theta
cd flux
for f in integrals certify grid caps; do
    verify_output "$f" "$f.py"
done
verify_output theta integrals.py theta
verify_output second certify.py second
verify_output grid2 grid.py second
cd ../full
for f in check independent laplace switch; do
    verify_output "$f" "$f.py"
done
verify_output theta laplace.py theta
verify_output complex switch.py theta
cd ../caps
for f in check independent; do
    verify_output "$f" "$f.py"
done
cd ../whole
for f in check other match scale laplace; do
    verify_output "$f" "$f.py"
done
verify_output theta laplace.py theta
cd ../wedge
for f in edge second; do
    verify_output "$f" "$f.py"
done
cd joint
for t in x570 x573;do
    bash run.sh "$t.txt" | diff -u "$t.log" -
    printf 'Matched %s.log\n' "$t"
done
bash compare.sh | diff -u compare.log -
echo "Matched compare.log"
bash verify-unit.sh | diff -u unit.log -
echo "Matched unit.log"
bash verify-unit.sh extended | diff -u extended.log -
echo "Matched extended.log"
verify_output discount discount.py
cd ../../mean
for f in test second match scale joint prices; do
    verify_output "$f" "$f.py"
done
cd ../slopes
for f in signed cross shells theta; do
    verify_output "$f" "$f.py"
done
cd ../signed
for f in direct interpolate rates; do
    verify_output "$f" "$f.py"
done
cd ../incidence
verify_output check -I check.py lines.json
verify_output lines -IS lines.py lines.json
cd star
verify_output certify -I certify.py star.json
verify_output diagonal diagonal.py star.json
verify_output values -IS values.py star.json
verify_output switch -I certify.py switch.json switch
verify_output slope diagonal.py switch.json switch
verify_output second -IS values.py switch.json switch
verify_output positive -I certify.py positive.json positive
verify_output gain diagonal.py positive.json positive
verify_output direct -IS values.py positive.json positive
cd ../score
verify_output direct -I direct.py
verify_output interpolate -IS interpolate.py
verify_output other -I direct.py other
verify_output second -IS interpolate.py other
verify_output rates -IS rates.py
verify_output shares -IS shares.py
verify_output other-shares -IS shares.py other
verify_output motion -I direct.py motion
verify_output motion-cross -IS interpolate.py motion
cd ../gap
verify_output base -I expand.py base.json
verify_output plain -IS plain.py base.json
verify_output interval -I expand.py interval.json interval
verify_output cross -IS plain.py interval.json interval
verify_output cost -I expand.py cost.json cost
verify_output exact -IS plain.py cost.json cost

cd ../score/strain
verify_output constants -IS constants.py

cd ../link
bash verify.sh "${BALANCE_WORKERS:-8}"
