# Exact one-sided interpolation in the logarithm of dimension

The [graph block method](../lead/paths/README.md) admits a stronger
interpolation with **no additive remainders**. This changes neither
the endpoint certificates nor their checker. Retain all notation,
in particular $B=\max(i+j+4)$. On a block $[l,h]$ require

$$
4B\le l-5.
$$

Put $x=n-5$, $z=\log x$ and

$$
 t=\frac{\log((n-5)/(l-5))}{\log((h-5)/(l-5))}.
$$

Then the log cost $A$ is convex and the log Rayleigh quotient $Q$ is
concave in $z$, so the bounds are

$$
 A(n)\le(1-t)A(l)+tA(h),\qquad
 Q(n)\ge(1-t)Q(l)+tQ(h).
$$

The bounds also hold with endpoint upper estimates for $A$ and lower
estimates for $Q$. The radial theorem then applies unchanged.
For example, the following replaces the interpolation lines of
[blocks.py](../lead/paths/blocks.py), with all quantities evaluated by Arb.

```python
    assert lo >= 2000 and 4*L <= lo-5
    scale = (A(hi-5)/(lo-5)).log()
    for n in range(lo, hi+1):
        t = (A(n-5)/(lo-5)).log()/scale
        cost = (1-t)*a+t*b
        lam = ((1-t)*q+t*r).exp()
```

## Factors in $D_{ij}/d$

Each linear factor $x+c$ used below has $0\le c\le 2B$.
For its log the first and second derivatives in $z$ are

$$
 X_c=\frac{x}{x+c},\qquad Y_c=X_c(1-X_c).
$$

Since $2/3\le X_c\le1$, the $Y_c$ are nondecreasing in $c$.
Hence each log linear factor is convex and so is
$\log((x+b)/(x+a))$ for $b\ge a$.

For $i\ge1$,

$$
 h_i(n)=\frac{n+2i-2}{i!}\prod_{c=-1}^{i-3}(n+c).
$$

Use the translated identity for $h_j(n-2)$ and $h_k(n-1)$, with
degree zero giving 1. In $h_i(n)/h_k(n-1)$, pair each denominator
factor with the corresponding numerator factor of at least as large
a shift. This is possible since $i\ge k$. The correction factor
$(n+i+j-3)/(n+i-3)$ is also log convex, and $h_j(n-2)$ only
contributes numerator factors. Thus every $D_{ij}/d$ is log convex.
Positive sums of log convex functions are log convex by Hölder,
so $\sum_{ij}v_{ij}\sqrt{D_{ij}/d}$ is log convex and $A$ is convex.

## Edge weights

Write $u=(\log J_e)'$ for an undirected edge weight, taking its
endpoint with smaller coordinate $(i,j)$. By multiplying the two
directed probabilities in (81), the horizontal and vertical log
derivatives are

$$
\begin{aligned}
 u_H&=X_{i+k+3}+\tfrac12 X_{i+2}
 -\tfrac12(X_{i+j+2}+X_{i+j+3}+X_{2i+3}+X_{2i+5}),\\
 u_V&=X_{j+k+2}+\tfrac12 X_{j+1}
 -\tfrac12(X_{i+j+2}+X_{i+j+3}+X_{2j+1}+X_{2j+3}).
\end{aligned}
$$

For $u_H$ the first term is at most the mean of the first pair of
subtracted $X$'s. For $u_V$ the first term is at most $X_{2j+2}$,
which is at most the mean of the last pair by convexity in the
subscript. Thus $u\le1/2-2/3=-1/6$ in both cases.

On the other hand $u+1/2$ is a nonnegative combination of terms
$X_a-X_b$ for $a\le b$ and $1-X_c$. Horizontally pair $X_{i+k+3}$
with the last two subtractions, then $X_{i+2}/2$ with the first.
Vertically pair $X_{j+k+2}$ with the first two subtractions, then
$X_{j+1}/2$ with the third. In each case a single half difference
$(1-X_c)/2$ remains. These terms satisfy

$$
 (X_a-X_b)'=-(X_a-X_b)(X_a+X_b-1)\le -(X_a-X_b)/3,
 \qquad(1-X_c)'=-X_c(1-X_c)\le -(1-X_c)/3.
$$

Therefore $0\le u+1/2\le1/3$ and

$$
 u'+(u+1/2)^2\le -(u+1/2)/3+(u+1/2)^2\le0.
$$

In particular $\sqrt{x}\,J_e$ is concave in $z$. Its positive
weighted sum $\sqrt{x}\,v^TJv$ is concave and positive on any
nontrivial witness. Taking the log preserves concavity, and subtracting
$z/2+\log\|v\|^2$ gives the claim for $Q$.

The endpoint estimates give a slightly stronger Rayleigh bound
by interpolating $\sqrt{x}\,v^TJv$ directly. With $q,r$ the lower
estimates on $Q(l),Q(h)$, one may take

$$
 \lambda=\frac{(1-t)\sqrt{l-5}\,e^q+t\sqrt{h-5}\,e^r}{\sqrt{n-5}}.
$$

This dominates geometric interpolation by weighted AM–GM.
