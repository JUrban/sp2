# Sampling the signed field

[Six-page proof](sites.pdf) · [LaTeX](sites.tex) · [Plan](plan.md) · [Underlying multiplier comparison](../prob.pdf)

Let $V$ be the signed field from the [interpolation function](../../cardinal.pdf), $B$ a ball of radius $R$, $P$ its set of packing centers, and $\mathcal B$ the sum of the normalized modular function $16F_1$ over ordered distinct pairs of those centers. For **arbitrary packings** in dimension sixteen the claim is
$$
 16\#P+\frac43\sum_{p\in P}(1-V(p))^2 \le \operatorname{vol}(B)+16\mathcal B+O(R^{15}).
$$
The charge can also be the sum of squared positive or negative excursions on any other two-separated set inside the ball. The sites may be chosen after the packing is given. The version with optimized vector marks uses $2/25$ in place of $4/3$. The period versions have no boundary errors.

Theorem 3 strengthens this to a quadratic form in all signed samples with an explicit inverse matrix. On sites of the same sign it expands as a series of nonnegative contributions. Even when evaluated at actual packing centers, the first correction includes four-point terms. Longer chains involve arbitrarily many sites. The proof uses two kernels with nonpositive tails and a bound on the absolute row sums of the inverses uniform over all separated sets.

This estimates the cost of field excursions. It does **not** show how to cover the positive pairs minus negative pairs by this cost.

## Replay

From this directory on Linux with Python 3.10+ and python-flint, assertions enabled, run

```sh
python -B verify.py --jobs 12
python -B verify.py --jobs 12 --strict
```

Use fewer workers if appropriate. Both checks use [the probability laws](../check.py) and [the same rational inputs](data.txt). See [verify.log](verify.log) and [strict.log](strict.log). The second run increases precision, uses a longer series and changes both grids. See also the [separate comparison tests](../README.md).

## Diagnostic only

The script `screen.py` uses NumPy, SciPy and mpmath to estimate the first term on the [formal three-point measures](../../../../uniqueness/cyclic/triples.pdf). It computes the average and variance of $1-V(p)$ by radial quadrature using the full third-side measure and the 84 corrections. See [screen.log](screen.log). The charge per center is about $0.0000193$ against $5.16$ available. The first term by itself is weak on this test. The higher terms cannot be read from those measures. No theorem relies on this calculation.
## Limit of all the center charges

[Interpolation with the exact multiplier](frame/README.md) shows that the entire series on the centers improves this first term by a factor at most $9/8$, or $25/24$ with marks. In some periodic examples arbitrarily close to the target density from below even that much is insufficient. In the unmarked case one can require saturation.
