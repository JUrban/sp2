# How much a chord can pay for shared contacts

[Four-page proof](shared.pdf) · [LaTeX](shared.tex) · [Plan](plan.md) · [Band switch and kernel](../README.md)

A pair of centers at squared distance $s$ between six and eight has a role in each contact sphere containing it. We charge $P(4-s/2)$ per such occurrence with $P(x)=x^2(x^2-1)(x^2-4)/5760$. The negative contribution of the chord to the reversed modular bound covers more than **10.9 occurrences** on the whole open interval.

* For the complementary distance bands the sharp density bound follows when the weighted mean number of common contacts in this interval is at most 10.9, with the precise convention in (1.2). With a switch back to the original bands at any squared radius at least sixteen, 10.05 suffices. Either test allows ten shared contacts at each pair. The earlier test on seven points can then be omitted. Periodic equality still forces all squared distances even.
* Formula (2.1) is valid without **any** hypotheses beyond separation. It includes a deficit for every direction with two through seven members in the opposite cap. We do not know that the required pair cost is always covered.

## Verification

Run with Python 3.10+ and python-flint 0.9.0. The polynomial check uses only the standard library.

~~~sh
set -eo pipefail
python -ISB caps.py | diff -u caps.log -
python -B prices.py | diff -u prices.log -
python -B prices.py extended | diff -u cross.log -
~~~

The main enclosure uses elementary theta series with explicit tails at height $2y$ and a finite monotone integration bound with step $1/16384$. The second computes the complex theta function at $1/2+iy$ with step $1/32768$. The two use the same monotonicity and logarithmic tangent argument. Neither requires enclosing any quadrature error from a high order method. Each ball arithmetic comparison is strictly one-sided.
