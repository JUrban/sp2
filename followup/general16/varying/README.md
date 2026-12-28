# An unrestricted upper bound with a variable width

[Local proof](criterion.md) · [Certificate](claim.json) · [Search modifications](fit.patch) · [Previous bound](../rank/README.md)

For arbitrary packings of unit balls in sixteen dimensions the new computer-assisted upper density bound is
\[
  \frac{661525283130932947014466714}{29491397730266108339873207475}
                 < 0.022431126838456.
\]
A second radial polynomial proves that balls of radius $\sqrt3$ about any finite set of centers cover a volume greater than **10.4912405805197** times the number of centers for a nonempty set. The sharp targets are $\pi^8/(16\cdot8!)$ and 16. The two results are research drafts awaiting independent review.

## Proof and checks

Use the [unrestricted criterion](../../solo16/universal/criterion.md) with $T=1.61$, $a=.009$ and $e=.022$ and the new [common-neighbor calculation](criterion.md). In particular $E$ in that calculation is a function only of the length of the edge on which we total the shares. The [constant checks](check.log) and [interval verification](verify.log) passed for the input with SHA-256 digest `2551eb7d87de7ebe00de1da5c9275374e3f4f08690ee4f6b1cbab16a9e5cf9e4`. The base bound before changing the radial polynomial is 0.022431206747101. The [separate fixed-point check](crosscheck.log) also passed. Its second case visited 77,183,182 nodes and reached depth 47.

Apply [the radial comparison proof](../radial/README.md) with the present input in place of its original example. The key observation still holds since the largest possible width is $e$, so a nonzero share on a long edge forces $d<4+2e$. The [two replacements](comparison.json) passed both [rational sign tests](checkrad.log) and [independent ball arithmetic](cross.log). The finite volume assertion follows by the [multiplier argument](../volume/README.md). Here the upper guard on the width for this share rule is $1/25$, as required by the local proof.

## Reproduction

Use the dependencies of the [earlier checks](../../solo16/universal/README.md) and run from this directory.

~~~sh
python -B check.py
(
    cd ../../solo16/universal
    python -B verify.py --jobs 5 ../../general16/varying/claim.json
    python -B crosscheck.py ../../general16/varying/claim.json
)
python -B ../radial/check.py .
python -B ../radial/cross.py .
~~~

The following optional commands repeat the numerical solution from the final sampled constraints and regenerate the radial inputs. The numerical fit and rounding are separate from verification. In the development environment the [repeated export](repeat.log) reproduced the base input byte for byte.

~~~sh
bash repeat.sh
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 TARGET=. python -B ../radial/search.py
python -B ../radial/round_bounds.py .
~~~
