# Two shells and the tenth harmonic

[Nine-page proof](tenth.pdf) · [LaTeX](tenth.tex) · [Rational check](audit.py) · [Output](audit.log) · [Numerical motivation](../README.md) · [Finite model](../../README.md)

**A limit on methods for arbitrary Euclidean packings.** Allow all the marked tests through six points and add squares of sums over pairs. Even allowing arbitrary dependence on the first endpoint and on the distance, if the dependence on the direction of the displacement has degree at most nine, formal data at **1.001129150390625 times Barnes–Wall** pass. With marked tests through four or five sites, the lower limit is **1.0062699** times Barnes–Wall. The restriction on direction applies only to the extra unmarked squares. This does not produce a denser packing.

At four sites we get an exact comparison on the [256-label example](../../README.md) in fixed orientation, with all marks permitted at this order. The target there is $65536/6561=9.98872\ldots$ labels.

| Maximum angular degree from an endpoint | Exact maximum mean size |
|---|---:|
| 0 through 5 | 12 |
| 6 through 9 | $(59-\sqrt{1513})/2=10.0513496\ldots$ |
| 10 or more | $(7+\sqrt{145})/2=9.5207972\ldots$ |

The last row stays exact under arbitrary mixtures of the orientations, with positivity only on the mixture. The second row's **lower bound** survives mixing as well. A polynomial in direction measured at a **midpoint**, with arbitrary dependence on midpoint location, need not have low angular degree measured from an endpoint.

## What changes at ten?

Scale to minimum distance $\sqrt3$. Take the global sum of degree-ten harmonic polynomials on pair displacements of squared length five, minus 220 times the corresponding sum on squared length three. Two modular forms have coefficient ratios $220$ and $-36$. The difference isolates exactly the missing 35-dimensional space in the finite calculation. A second square uses only contacts and squared spatial frequency three. It can be implemented at degree six from an endpoint, or degree two from a midpoint. On the first shell alone the tenth harmonic already scores $-70/97$ after normalization on the six-site witness, violating a square.

This gives a calibration test for wider numerical searches. It leaves unrestricted angular degrees, and the general packing problem, open. The [older exact detection](../../rotate/README.md) used unrestricted Fourier operations on displacements.

## Review

* Pages 2–4 derive the shell selector and Gram matrices. The two cusp orders in the quotient by $\eta^{12}$ and the sign of the projected Walsh transform are important.
* Pages 5–7 give the lower tables and the new middle upper bound. The upper bound needs a quadratic count of a character times the population. Mean size alone does not determine the fourth population moment.
* Pages 7–9 average the two measured squares and give an optional correction to make both vanish on even reference packings. The degree restriction at the endpoint is preserved by writing the squared population as an anchored sum.

Run from this directory with Python 3.10+ and assertions enabled.

~~~sh
python3 -ISB audit.py | diff -u audit.log -
python3 -ISB ../../audit.py | diff -u ../../audit.log -
~~~

The first script also counts all vectors on the two shells by parity, syndrome and product with each of three test vectors. It checks the selector on those probes. The modular argument establishes it in every direction. The second script is the independent finite calculation from the parent paper. Independent mathematical review is still needed.
