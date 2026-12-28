# An affine dependence inequality for arbitrary packings

[Local proof](criterion.md) · [Constants](check.py) · [Search modifications](rank.patch) · [Certificate](claim.json)

The local lemma applies in any dimension. Its application here strengthens the common-neighbor count from the [last unrestricted result](../diamond/verification.md). The base certificate uses the same $T=1.61$, $e=.01$, the same overlap table with $\gamma=93017/10^{15}$ and the new options in the [criterion](criterion.md). The [interval verification](verify.log) passed for the base density bound 0.022439965615252. Two radial replacements passed [direct sign checks](checkrad.log) and [independent ball arithmetic](cross.log). The first gives the unrestricted density bound
\[
  \frac{514714546437816522376932623}{22937485362993716560994954250}
         <0.022439885553812.
\]
The second gives a volume per center greater than 10.4871431016428 in the union of balls of radius $\sqrt3$. The redundant [48-bit fixed-point check](crosscheck.log) also passed the local tests on the base certificate. This is a computer-assisted research result pending independent review.

## Search and a failed fit

The first proposal in revision `b00aeee` passed the sampled constraints. The long-edge verifier found a problem in a box with zero credit near an obtuse triangle. Local refinement then gave an explicit rational counterexample. At radii $1.006286$ and $1.030981$ and cosine $-.521510$ the pair kernel exceeds $5.996212\cdot10^{-7}$. Both the long-edge credit and the overlap term vanish there. See the [direct calculation](ridge.py), [first evaluation](first.log) and [second evaluation](second.log). This is a failure of a particular set of coefficients. The local mathematical inequality does not depend on them.

The revised search included this region, increased the grid density and refined starting points at the previously sampled near-equalities. A new search does not need to reproduce the history of the exchange method. [Re-solving on the stored grid](repeat.sh) reproduced the final export byte for byte in the original environment. The input digest is `c7577fb9977ec290bc012cf4d0cc7e0a13f3bede300369c3737cf963d10f43bd`.

## Reproduction

Use the software in the [earlier instructions](../../solo16/universal/README.md). Run from this directory. The radial programs test the [comparison inequalities](../radial/README.md) using the same two radial functions as in [the stored inputs](comparison.json).

~~~sh
python -B check.py
(
    cd ../../solo16/universal
    python -B weights.py
    python -B verify.py --jobs 5 ../../general16/rank/claim.json
    python -B crosscheck.py ../../general16/rank/claim.json
)
python -B ../radial/check.py .
python -B ../radial/cross.py .
~~~

The following steps are optional. The first two replay the failure and the correction, the next three replay the numerical search and the generation of numerical targets.

~~~sh
git show b00aeee:followup/general16/rank/claim.json >/tmp/first-rank.json
for proposal in /tmp/first-rank.json claim.json
do
    python -B ridge.py "$proposal"
done
bash repeat.sh
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 TARGET=. python -B ../radial/search.py
python -B ../radial/round_bounds.py .
~~~
