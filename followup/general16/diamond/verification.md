# Unrestricted upper bound with an overlap correction

For arbitrary packings of unit balls in sixteen dimensions the new bound gives the upper density
\[
  \frac{4632943884025473085937115718}{206437367434108037420956862925}
    <0.022442370495276.
\]
At the same time a different radial replacement gives a disjoint allocation of volume greater than 10.4859873350642 to each center inside distance $\sqrt3$. Both full local tests passed, with [interval subdivision](verify.log) and [fixed-point arithmetic](crosscheck.log), as did both radial comparisons. The fixed-point tests covered 2,614,999 nodes in case zero and 18,778,672 nodes in case one. These are research drafts subject to independent review.

## Certificate

Use the [unrestricted criterion](../../solo16/universal/criterion.md), the [obtuse share refinement](../obtuse/criterion.md) and [the overlap inequality](README.md) together. The [data file](claim.json) has SHA-256 digest `3af252dec537e1fd9401af0c5a72a616f014d2e30a5c4a4875ef95089a60cdce`. The parameter $e$ for the long-edge rule is $1/100$. For the four-point correction take
\[
 C=540,\quad f(r)=\left(1-((r-1)/.0045)^6\right)_+,\quad
 h(r)=\left(1-\frac{r-1}{T-1}\right)_+ f(r),
 \quad \gamma=62506167/10^{15}.
\]
All arguments in these formulas are squared distances divided by four for the unit balls. The corrections to the two kernels at the end of the [proof](README.md) have nonnegative total. The base quotient is
\[
    \frac{661844710844473610215696534}{29490750000000009851358495825}
       <0.022442450966642.
\]

For the final step apply the [radial comparison](../radial/README.md) using [z.json](z.json) for the density and [finite.json](finite.json) for the [volume conclusion](../volume/volume.pdf). The local terms are identical during this step. Both checks of the short diagonal add the new polynomial term on $[1,2009/2000]$. See [the rational comparison](check.log), [the root enclosure check](cross.log) and [the targets](comparison.json).

## Verification details

Introduce the extra term before verifying the short-triangle inequality. In the long-edge test its only contribution to the pair kernel is the nonnegative $2\gamma f(r) f(s) K(d)$ since $d\ge T$. The primary check subtracts an upper bound on this from the credit, even when a box might otherwise have passed with zero credit. In the affine enclosure it subtracts the full function using the centered value and derivative ranges. The maximum subtracted integer is checked against $2^{58}$. The second check adds the term to the kernel before its sign test.

[The floating interval extension](../../solo16/universal/diamond.h) uses intersected knot intervals and encloses the slopes of all active segments. [The fixed-point extension](../../solo16/universal/diamond_fixed.h) uses both endpoints and all enclosed knots. In both tests the function is continuous, and the same directional derivative argument as for the long-edge rule handles crossings. The physical and spectral tests of the radial base, the projected kernels and the semidefinite matrices are unchanged.

Run in this directory using the [software for the unrestricted proof](../../solo16/universal/README.md).

~~~sh
python -B table.py /tmp/diamond.json
cmp table.json /tmp/diamond.json
python -B check.py
(
  cd ../../solo16/universal
  python -B weights.py
  python -B verify.py --jobs 5 ../../general16/diamond/claim.json
  python -B crosscheck.py ../../general16/diamond/claim.json
)
python -B ../radial/check.py .
python -B ../radial/cross.py .
~~~

[The fit](fit.npz) · [Exchange log](fit.log) · [Radial search](search.log). The optional numerical replay uses the earlier software and applies the two search patches in a temporary directory. Re-solving on the stored grid produced byte-identical exported data here. This can depend on numerical libraries.

~~~sh
bash repeat.sh
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 TARGET=. python -B ../radial/search.py
python -B ../radial/round_bounds.py .
~~~

A different fit with $e=.0095$ failed the primary and fixed-point checks. With normalized squared lengths $1,1,1.0045$ its sampled short-triangle value is positive, about $9.35\cdot10^{-7}$. The retained fit is negative there and passed the primary subdivision of the whole domain. The discovery script alone is not a test of the signs.
