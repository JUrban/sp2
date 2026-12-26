# Angular multipliers for spherical codes and unrestricted packings

Multiply a spherical code polynomial by a polynomial whose Gegenbauer coefficients can have either sign. Three applications use different choices of this multiplier.

* In the [asymptotic construction](exponential.md) this gives a factor $e^{-c_\gamma n}$ relative to the Jacobi endpoint bounds for every positive limiting degree ratio $\gamma$. The [explicit estimate](explicit.md) gives $c_\gamma=10^{-9}$ in natural logarithms on $[.060,.078]$, a range covering both the classical projection optimum and the kissing angle. The [finite threshold proof](threshold.md) and [weighted ratio induction](sharper.md) strengthen the factor to $e^{-10^{-8}n}$ for every $n\ge10^{10}$ with $.060\le k/n\le.078$. For the kissing angle this gives a limsup below $.401413531659$ in bits. The [fixed powers proof](powers.md) includes the elementary linearization identities used in both constructions.
* For **every** $n\ge4096$ the [effective tail](quadratic.md) gives a factor $\min(1/20,300/n,30000000/n^2)$ relative to the ordinary endpoint for every degree $.060n\le k\le.06125n$. The [quintic](tail.md) and [inverse-dimension proof](rate.md) give the first and second terms.
* In the [finite table](certificates.csv) we certify strict upper bounds on the occupied fraction of **arbitrary** congruent ball packings for $97\le n\le4096$. Every entry improves the corresponding [a03 weighted bound](../a03/certificates.csv). The table and inverse-square arguments are independent of the asymptotic theorem.

See the [independent finite verification](../a28/README.md), the [asymptotic audit](../a27/README.md) and the [prior-work comparison](../a23/README.md). These are comparisons to specified bounds. No claim is made about priority or the best available asymptotic exponent. In particular the packing exponent here is weaker than that of the separate [Gaussian operator approach](../lead/exponent/).

## Finite proof

Take the odd branch $b=0$ of [the a03 proof](../a03/README.md). Recall that
$$
 R=K_k+uK_{k-1},\quad s=\max\{x:R(x)=0\},\quad
 F(t)=R(t)^2/(t-s),\quad
 F(1)/[F]_0=(K_k(1)+uK_{k-1}(1))/(1+u).
$$
Here $[P]_l$ denotes expansion coefficients in the addition-kernel basis $H_l=h_lG_l$ in dimension $n$. The table's multiplier field lists coefficients of a polynomial $G(t)$ in **increasing monomial order**, separated by spaces. It is unrelated to the normalized Gegenbauer polynomials $G_l$. Each row satisfies:

1. All inequalities of the a03 finite radial certificate with the listed $T,D$. That proof applies for any $T>4$ passing the checks. The adaptive cutoff also helps at small dimensions where we use $G=1$.
2. $G>0$ on $[-1,s]$, $G(1)>0$, and $G$ is nonincreasing on $[s-cT(1+CT),s+cD]$, with $c=(1-s)/(n-1)$ and $C=(2(n-1)(1-T/(3(n-1))))^{-1}$.
3. $[GF]_l>0$ for every $0\le l\le\deg(GF)$.

To check the off-diagonal integral, contributions at $v\le0$ or $x\ge T$ in the [radial variables](../../weighted/README.md) stay nonpositive by condition 2. On the retained triangle $s-cT(1+CT)\le t\le s+cD$. As $F(t)$ has the sign of $t-s$ or is zero,
$$
 G(t)F(t)\le G(s)F(t).
$$
Thus the same upper estimate as in a03, multiplied by $G(s)>0$, proves the sign. By condition 3 the spherical addition formula applies to $GF$ with positive constant coefficient. With the same logarithmic radial weight the proof gives
$$
 \boxed{\displaystyle
 \Delta_n\le 2 e^{-Dn/(2(n-1))}\left(\frac{1-s}2\right)^{n/2}
 \frac{K_k(1)+uK_{k-1}(1)}{1+u}\,
 \frac{G(1)[F]_0}{[GF]_0}.}
$$

## Computation

[angles.py](angles.py) obtains the coefficient vector of $F$ in linear time in $k$ measured in scalar operations. Let $C_j$ have generating series $(1-2tz+z^2)^{-n/2}$. Then $C_j=\sum_{a\ge0} H_{j-2a}$ through the nonnegative indices as in a03, and $R=C_k+(1+u)C_{k-1}+u C_{k-2}$. In dimension $n+2$, $C_j$ is a scalar multiple of the corresponding addition kernel. Thus (4) in [the linearization proof](powers.md) with $\lambda=n/2$ gives the coefficient of $C_l$ in $C_i C_j$ as
$$
 \frac{(n)_q}{(n/2+1)_q}
 \frac{(n+2l)l!}{n(n)_l}
 \prod_{v\in(i,j,l)}\frac{(n/2)_{q-v}}{(q-v)!},
 \qquad q=(i+j+l)/2,
$$
zero unless $q$ is integral and $q\ge\max(i,j,l)$. The three types of factors are tabulated by ratios. Convert $R^2$ to the $H$ basis by summing each parity downwards. Starting at the highest degree, solve $(t-s)F=R^2$ by (1) of the same proof. The triangular equations for positive degrees uniquely determine $F$, since $s$ is a root. The same tridiagonal matrix multiplies by $G$ via Horner's rule.

The CSV field left supplies only a starting value for Newton iteration. A new small bracket around the resulting midpoint is verified by [the a03 leading minor test](../a03/verify.py). No accuracy assumption on Newton iteration enters the proof. [verify.py](verify.py) checks all inequalities in Arb interval arithmetic. The continuous tests on $G$ and $-G'$ use dyadic subdivision, checking that on each piece the constant Taylor coefficient exceeds the sum of the absolute values of the others after scaling the piece to $[-1,1]$.

[search.py](search.py) is heuristic. The LP uses the basis $(1-t^2)^j,t(1-t^2)^j$, normalizes $[GF]_0=[F]_0$ and minimizes $G(1)$ subject to selected coefficient and grid constraints. It then tests all required inequalities. A small additive constant can repair a missed negative interval while preserving the derivative and positive definiteness. No optimality of the polynomial or degree is assumed.

## Results and replay

For $97\le n\le167$ the only change from a03 is the tighter radial test. All 3,929 remaining witnesses have a nonconstant multiplier, of degree at most 73. The [comparisons](comparison.log) give the following bounds through the end of the table. The first column means all dimensions from there to 4096 inclusive. The a03 ratio compares printed upper decimals. The endpoint comparison uses the exact unweighted formula with the degrees in [weighted/certificates.csv](../../weighted/certificates.csv).

| From dimension | Ratio to a03 below | Ratio to endpoint below |
|---:|---:|---:|
| 97 | 1 | .265 |
| 557 | .5 | .125 |
| 1257 | .1 | .025 |
| 2136 | .01 | .0025 |
| 3069 | .001 | .00025 |
| 3808 | .0002 | .00005 |

At $n=4096$ the occupied density is strictly below $1.19209723889\cdot10^{-726}$. This is less than $0.000116$ times the a03 upper decimal and less than $0.000029$ times the exact endpoint bound. Comparing with the earlier project inventory at 59c8f90, 3,880 upper decimals improve, including all dimensions from 225 through 4096.

Run from the project root using python-flint.

```sh
venv/bin/python sprint/a06/verify.py
venv/bin/python sprint/a06/compare.py
venv/bin/python sprint/a06/audit.py
venv/bin/python sprint/a06/explicit.py
venv/bin/python sprint/a06/threshold.py
venv/bin/python sprint/a06/sharper.py
venv/bin/python sprint/a06/threshold_audit.py
venv/bin/python sprint/a06/tail.py
venv/bin/python sprint/a06/rate.py
venv/bin/python sprint/a06/quadratic.py
venv/bin/python sprint/a06/tail_audit.py
```

The [sample audit](audit.py) constructs Gegenbauer polynomials directly in monomials, isolates the zero using their values, multiplies the angular polynomials, removes leading terms successively to recheck all harmonic coefficients, and independently integrates the constant term from spherical moments. It uses the same witness parameters and does not retest the radial argument. The search requires SciPy and NumPy as well. A fresh search can choose different polynomials depending on solver version.

The [full replay](replay.log) passed all 4,000 rows. The [monomial audit output](audit.log) includes 16 independent angular recalculations, ending at dimension 4096.

The [tail sample audit](tail_audit.py) also checks 48 local calculations with exact binomial coefficients and rational power series, including the derivatives in the inverse-square comparison. The [uniform arithmetic checks](quadratic.log) themselves cover all dimensions in the theorem.

The [threshold audit](threshold_audit.py) recomputes 564 sample comparisons by cancelling rising factorials in the symmetric triple product in exact rational arithmetic. It checks both even and odd dimensions from $10^{10}$ through $10^{20}+1$. These samples supplement the uniform bounds above.
