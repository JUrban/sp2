# An exact Euclidean four-point value on integral shells

[Ten-page proof](wave.pdf) · [LaTeX](wave.tex) · [Plan](plan.md) · [Arithmetic audit](audit.py) · [Output](audit.log)

**Main result.** Use minimum distance $\sqrt3$. Take stationary packing moments through degree four. Require both the mean pair measure and its Fourier transform to be supported on integer squared lengths. No period, graph or realizability assumption enters. With positive squares of arbitrary quadratic counts and positive linear squares with two marks, the exact maximum number density is
$$
                  \frac{7+\sqrt{145}}{32}.
$$
This is less than **95.32% of Barnes–Wall**. A [256-label table](../../README.md) attains it as formal moment data. In units of minimum distance two the restrictions are squared distances in $\frac43\mathbb Z$ and squared frequencies in $\frac34\mathbb Z$.

With linear squares after up to four marks and nonnegative moments through six sites the **same supports** permit a density at least **100.1129%** of Barnes–Wall. This is a distinction between the Euclidean tests themselves. An obstruction to the full quadratic test would need other pair data, with a definite error on a fixed ball by Corollary 5. The unrestricted four-point problem is still open.

### Review route

1. **Pages 2–4.** A null linear count times any linear count is null by the small-cell argument. This puts each individual slot of the fourth measure on spectral shells. Multiplication by any graph of parity signs leaves a frequency gap. The broad means of all the resulting counts can be written with a single weight. The third cusp gives the sign of the even-pair mass also when a square of an affine population count is inserted.
2. **Pages 5–7.** The two key tests use different operators. The first is a unitary Fourier operator whose cube on even functions is one. The second matches displacement and frequency. Check in particular the half phase in the first operator, the choice of midpoint, the three translated Gaussians in the mixed term, and the factor in (4.6). The limits in the anchor width and Gaussian scale are successive.
3. **Page 8.** The two diagonals impose the same parallelogram. Their relative sign selects one even and one odd cross distance. The four-site measure on this diagonal is bounded by the mean of two triple measures, via a square with the first two sites marked. No monotonicity of an arbitrary quadruple weight under deleting one vertex is used.
4. **Page 9.** The reduction to totals uses the same identities as the [finite calculation](../README.md). Every multiplication by the possibly fluctuating population must be justified within the available degrees. For genuine configurations there is a separate [five-page argument](../spectral/README.md) using an embedding into a binary quadratic space instead of the Euclidean operator.

Run `python3 -B audit.py` with SymPy. This checks the small transformation matrices, Gaussian powers, phases, the exact equality of the combined test on the attaining table, and the [parent algebra](../check.py). It does not check the analytic limiting arguments. Independent mathematical review is needed.
