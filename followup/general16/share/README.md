# A narrower weight in the unrestricted bound

For arbitrary packings in dimension sixteen the occupied fraction has upper density at most **0.022454232096732**. This improves the [previous taper certificate](../taper/README.md) by about $4.98\cdot10^{-7}$. It also gives a base for a separate, local allocation of more than **10.4804543849323** units of volume per center inside radius $\sqrt3$. Sharpness would require 16. The density target is about 0.014708.

## Base inequality

Use the [unrestricted criterion](../../solo16/universal/criterion.md) with the [certificate](claim.json) in this directory. The fitted data have share parameter $e=.0071$, threshold $T=1.61$, ten radial coordinates per block before augmentation and a quadratic taper with slope 1.684 on the rescaled interval. The base quotient is
\[
  \frac{201537461375415142780287857}{8975445652173904114719286800}
        <0.022454312486044.
\]
Both [the primary implementation](verify.log) and [the other implementation](crosscheck.log) checked the input with SHA-256 digest
`cb74ee35975af2752cda0210d03d8cae382f1f609003f598cc59012ef1a65adc`.

The second implementation uses shorter tables in this parameter range. For $T\le1.64$ the largest shifted radial argument $32(\sqrt T-1)$ is below 9. There is no need to evaluate the high-degree coefficients with origin 10. The integer checker still checks the allowed shift of each argument before using any table. Also, the reciprocal of $e$ is constant with respect to the box coordinates. Multiplying by its interval enclosure avoids the intermediate square of a large reciprocal when differentiating a quotient. The tested inequalities are unchanged.

## Comparison

Apply the [radial comparison](../radial/README.md) to this base using [z.json](z.json) for the radial coefficients. This gives
\[
 \frac{662193519628035037389341833}{29490811209901934560592651250}
       <0.022454232096732 .
\]
Instead using [finite.json](finite.json) gives the volume allocation by the [finite volume argument](../volume/volume.pdf). The [comparison file](comparison.json) records the exact input digest, density bounds for the two replacements and a lower bound for the volume.

## Reproduction

Follow the [earlier verifier instructions](../../solo16/universal/README.md) for software, pinned sources and arithmetic assumptions. From this directory run

~~~sh
(
  cd ../../solo16/universal
  python -B weights.py
  python -B verify.py --jobs 8 ../../general16/share/claim.json
  python -B crosscheck.py ../../general16/share/claim.json
)
python -B ../radial/check.py .
python -B ../radial/cross.py .
~~~

See [the first radial calculation](check.log) and [the second radial calculation](cross.log). The full second base check is slow. For this certificate the two integer subdivisions examined 2,667,144 and 40,748,528 nodes.

The optional numerical search gave [fit.npz](fit.npz) and [this log](fit.log). Running [repeat.sh](repeat.sh) on the retained sample grid reproduced the full exported base certificate byte for byte here. The optimization can depend on numerical libraries. To repeat only the export use

~~~sh
python -B ../../solo16/universal/search/export.py fit fresh.json
cmp fresh.json claim.json
~~~

For the degree 103 radial refit run

~~~sh
OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 TARGET=. python -B ../radial/search.py
~~~
