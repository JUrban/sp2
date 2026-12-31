# Quadratic weights in harmonic sampling

The main peak of the high density pair models is very narrow. The earlier wave proof has a substantial penalty even for that small width. This directory tests whether the restriction survives broadening.

## Sampling lemma

Use the notation of [the profile proof](../profilewave.pdf), equations in the proof of its harmonic sampling lemma, with the same $I,q,\delta,r$. On this band one may use
\[
  K_9=8.952,\qquad K_{10}=9.399,\qquad
  K_d\le12.385\quad(5\le d\le192).
\]
The bounds at degrees 9 and 10 in [the previous calculation](../genuine/test_inputs.py) were 237 and 238.

To verify, replace the unit ball in the proof by the weight $(1-y^2/2)_+$ at distance $y$. Its sum over every packing is at most one by the elementary squared-distance sum in [the low frequency note](../levels/levels.pdf). Integrate up to $\sqrt2$, using degrees $0\le i\le22$ in physical space. Include the factor $r$ in $C_{jd}$, so the resulting bound is $h/l^2$. Changes of normalization cancel if made in both the Cauchy estimate and the integral.

In [sampling16.py](sampling16.py), $y=\sqrt2\,u$ gives a volume factor $256$ and the changed moment at order $2a$ is
\[
 16\int_0^1 u^{15+2a}(1-u^2)\,du=\frac{8}{(8+a)(9+a)}.
\]
Use the first 64 Bessel terms. The ratio of successive absolute terms past that truncation is below one half. Each exact spherical coefficient has absolute value at most one, so two truncated series in a product cost at most $\tau(2+\tau)$ if each tail is bounded by $\tau$. The sum of the absolute nonconstant coefficients bounds the polynomial variation for $|x_s|\le 1$. The search over the shift $j$ needs just one successful choice for each $d$. For any $d$ the scalar bound also applies coordinate by coordinate.

Recheck with assertions and python-flint 0.9.0, using the [previous data](../genuine) and [recurrences](../lens).

    python -B sampling16.py | diff -u sampling16.log -

[Log](sampling16.log). Entries are integer thousandths rounded up, followed by the auxiliary degree.
