# Audit and fixed-angle consequences of the tilted square

I found no gap in [window.md](../a27/window.md), [finite.md](../a27/finite.md) at c51fa04 or [sine.md](../a27/sine.md) at ba275f9. The last construction gives stronger finite endpoint improvements than [the elementary scalar checks for the original multiplier](finite.md). It uses a different polynomial and a separate interval computation.

## Finite rates

Each row holds for every $n\ge N$. The entries are strict upper bounds, using the ordinary projection for the density and the notation of [the sine construction](../a27/sine.md).

| $N$ | $n^{-1}\log_2 A(n,1/2)$ | $n^{-1}\log_2\Delta_n$ |
|---:|---:|---:|
| $10^7$ | .401272833 | −.599120809 |
| $2\cdot10^7$ | .401230494 | −.599165860 |
| $5\cdot10^7$ | .401197613 | −.599200795 |
| $10^8$ | .401183156 | −.599216125 |
| $10^9$ | .401163728 | −.599236649 |
| $10^{10}$ | .401159437 | −.599241138 |

Use $g=1/\sqrt3-1/2$ and $g=.062161343$, respectively. Take $S=4g(1+g)/(1+2g)^2$, $s=\sqrt S$, $\mu=g^2/9$, $d=1.10$, $j=S/(2-S)+.67\sqrt{20\log n/n}$. In [the sine proof, §4](../a27/sine.md), $K=\lfloor gn\rfloor+L$ with $L=\lceil1.30 n^{1/3}\rceil$. Retain the Cauchy–Schwarz estimate $U(1)^2\le K_K(1)$ and write $H(x)=(1+x)\log(1+x)-x\log x$. Harmonic dimensions are bounded by the dimensions of homogeneous polynomials, giving
$$
 K_K(1)\le\binom{n+K}{K}\le e^{nH(K/n)}
 \le \exp\big(nH(g)+L\log(1+1/g)\big).
$$
The second step is the binomial theorem and the third is concavity. Since $60/(s S)<667$ and $J<jM+1$, (2) in the sine proof yields
$$
 \frac1n\log A(n,s)\le H(g)
 -(\mu-8/n)\big(j\log S+\log((2-S)/d)\big)
 +(1.30 n^{-2/3}+1/n)\log(1+1/g)
 +\frac{\log(667 n^{2/3})}n .
$$
Here the bracket is positive and increasing on $n\ge10^7$ at the two choices of $g$. Both losses decrease there. For the second column use $s=1/2$ exactly. For the third add $\tfrac12\log((1-s)/2)$ to the right side, with $s<1/2$. Divide by $\log 2$ to get the table. The [Arb checks](rates.py) give the [unrounded enclosures](rates.log). These bounds concern the stated method and give no comparison to the best available exponents.

## Audit details

* In the asymptotic low-index proof the normalized logarithmic derivative is uniformly bounded with its first derivative to the right of the limiting top root by any fixed distance. The Riccati equation then forces the smaller root by boundedness at one. Integration gives the stated exponent with right derivative zero at the turning point. The tilted weights have strictly positive logarithmic derivative at that point on the exponential scale, sufficient for the integral comparison. Both finite replacements avoid relying on a rate of convergence to this asymptotic.
* In the first finite replacement, marking one up step and one down step on a bridge of length $2a+2$ has multiplicity $(a+1)^2$. The inserted edges have lower weights at levels $k+h_i-1$ and the smooth log weights cost at most $100/n^2$ per intervening edge after averaging signs. Uniform bridge heights are increasing functions of the sequential independent uniform variables, since any two distinct values at a given time differ by at least two. The covariance argument then applies also to the product of the two lower edge weights. The hypergeometric variance and the curvature bound supply the remaining $200a/n^2$ loss. The tail uses a truncation through $k+4r$, sufficient for $m_{2r}$. The comparison of each weight with $x^r$ uses monotonicity only through the specified cutoff and the first moment margin pays for everything beyond.
* In the second finite replacement, the even and odd projections of the positive sine vector have equal norm by the nonzero adjacency eigenvalue. The degree shift by one is important. It puts the initial edge $p-1$ at $(j+1)/n\ge g_0$, and the weighted mean of $i+1$ across edges equals $L/2$ by reflection. The derivative check uses $2s$ times the derivative of the edge as a function of $(j+1)/n$ on the full displaced interval. The moment of $x$ uses $2q$ matrix steps. The extra $4L/n+16/n$ stays below $.03a$ because each term divided by $a$ decreases after the ceiling bound. The cutoff estimate leaves at least $.13 n^{-2/3}$ from the first moment, exceeding the $.1 n^{-2/3}$ used in the quotient. The low-index energy comparison covers the small degrees with the new $.021$ root bound.
* In the common local argument, each of the shifted weights has twelve affine or reciprocal factors. In the reciprocal shifted product the small-denominator argument $2g-z$ changes by $2w$. The other small arguments come only from the two single-step numerators and the pair $z,z-w$ in the shifted ratio. Their shifts are at most $2w$, and the other seven arguments have adequate margins for the $6w$ test. Both central products have the same limit, so their individual limiting Taylor norms add to the norm of their sum. The two imbalance factors have small relative errors even after the backward shift. This justifies both finite estimates on the full disks. The derivative bound uses the radius difference $.39\mu$, with no additional factorial loss for a first derivative.
* In the correction proof the comparison $(BD)_l/D_l$ in the interior uses positivity of $W_n-s^2$ and relative control of its two shifted values. At the top one first bounds $Bb$ below even in the last two rows adjacent to the support cutoff. The comparison for $BD$ follows without division there. In the sine variant $M/n\le\mu$ for each product even when its mean input degree exceeds the reference degree. Thus a group of $M/4$ iterations moves at most $\mu/2$, and the same twelve lower row bounds work. The group inputs from $.05$ stay above $.045$ and the final $2J$ shifts fit the additional $.005$ margin.
* The sign alternative takes a common Taylor majorant of both ratios coefficient by coefficient, which controls both signs of their shifted differences. The initialization at radius $3.2\mu$ uses derivative bounds at $3.21\mu$ and an inverse bound including the perturbation. The small norm alternative multiplies the eight upper bounds in reverse block order in the checker, harmless for their scalar product. The ratio of the initial norm to the center is at most three in the sine version by the extra local test involving $X(z+2A\mu)$. The interval checker covers $5\le(2g-z)/\mu\le175$ since $9(2g-.05)/g^2$ decreases for $g\ge.060$. All interval tests have strict margins.

The three source logs reproduced exactly with Python assertions enabled. To reproduce them and the new table from the project root, run

~~~sh
set -eo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for x in a27/window a27/finite a27/sine a54/rates
do
    taskset -c 19 venv/bin/python sprint/$x.py | diff -u sprint/$x.log -
done
~~~
