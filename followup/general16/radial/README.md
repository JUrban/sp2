# Replacing the radial part of the center inequality

For arbitrary packings of unit balls in $\mathbb R^{16}$ the occupied fraction has upper density at most
**0.022455112759**. This improves the previous 0.022455192541221. A second choice of radial coefficients gives **10.4800422696859** units of volume per point in a finite union of balls of radius $\sqrt3$, an improvement on 10.4800094644878. The sharp targets are $\pi^8/(16\cdot8!)$ and 16. The two new conclusions have different witnesses.

## Proof

Use the [local criterion](../../solo16/universal/criterion.md) and its [weighted9 certificate](../../solo16/universal/weighted9/claim.json). All the local matrices and their scales, the projected term, shares, $N=65535$, parameter $r=|x-y|^2/4$, $T=1.61$ and $e=.008$ are unchanged. The only change is the sequence $z$, with the same denominator $10^{22}$. Write
\[
  P(x)=\sum_j z_j \frac{L_j^7(x)}{\binom{7+j}7},\quad
  Q(x)=\sum_j(-1)^j z_j\frac{L_j^7(x)}{\binom{7+j}7},
  \qquad H(r)=N e^{-8r}P(16r).
\]
Use the subscript $*$ for the old witness. The point of the replacement is that **the long-edge charge has bounded support**. If the share $S(r,s,d)$ is positive then $r+s<2+e$ and the squared distance parameter satisfies
\[
     d\le(\sqrt r+\sqrt s)^2\le2(r+s)<4+2e .
\]
Thus the old proof applies if
1. $Q(0)>0$ and $Q(x)\ge0$ on $x\ge0$,
2. $H(r)+D((r-1)/(T-1))\le0$ on $[1,T]$ with the original diagonal including the projection,
3. $H(d)\le H_*(d)$ on $[T,4+2e]$ and $H(d)\le0$ on $[4+2e,\infty)$.

Indeed $H_*(d)\le0$ for all long edges. The complete short triangle test is unchanged. For the long triangle test the only $H$ term is $2S(r,s,d)H(d)$ so that test remains true as well. This works for finite configurations and for arbitrary periodic packings.

For [z.json](z.json) all tests hold and the bound in the original criterion is
\[
 \frac{256(P(0)+g/(2N))}{8!\,Q(0)}
   =\frac{4635530803865470910286920501}{206435427584971374327651518475}
   <0.022455112759 .
\]
Periodic approximation gives the general statement. Here $g$ is the upper left entry of the degree-zero Gram matrix.

For [finite.json](finite.json) the quotient is
\[
 b=\frac{4635543826306423608311462381}{206435920256468786834301674925}
   <0.022455122251 .
\]
For the [same multiplier as before](../volume/radius3.json), write $S_0$ for the polynomial in the $P$ basis with that coefficient list. We also check
\[
            \frac{Q(x)}{Q(0)}
             \ \ge\ \left(\frac{S_0(x/2)}{S_0(0)}\right)^2
                  \qquad(x\ge0).
\]
The alternating version of $S_0$ is nonpositive on $[24,\infty)$. Now the [finite volume proof](../volume/volume.pdf), including the assignment and mixed estimate, applies with $m=\pi^8/(8!\,b)>10.4800422696859$. This gives a simultaneous disjoint allocation in radius $\sqrt3$ about any set of centers with minimum separation two. The smaller first density quotient alone does not furnish this multiplier inequality.

## Verification

First check the [local input](../../solo16/universal/README.md), whose digest is pinned. In this directory run with Python and python-flint

~~~sh
python -B check.py
python -B cross.py
~~~

[First check](check.py) · [Log](check.log). The Laguerre recurrence and the polynomial tests use rational arithmetic. The diagonal test uses the degree 133 and 134 Taylor polynomials bounding $\exp(-8r)$ by Taylor's theorem. For each fixed sign of $P$ one of the polynomials gives the upper bound. Both are tested. Nonnegative coefficients suffice on a ray. Otherwise split the ray at one and use $1+2x$ and $1/(1+2x)$, clearing denominators positively.

[Second check](cross.py) · [Log](cross.log). It uses the binomial formula for both polynomial bases, multiplies the diagonal inequality through by $\exp(8r)$ and brackets it between the degree 108 Taylor polynomial and that polynomial plus a geometric bound on the tail at 16. All signs are proved by testing an endpoint and accounting for every complex root with certified enclosures. The multiplier comparison has a known factor $x$ which both checks remove. Both scripts multiply the diagonal inequality by the positive common denominator, so its entries are integers before the polynomial evaluation.
## Sampled search

The [optional script](search.py) uses the old numerical fit, NumPy, SciPy, CVXPY via the helper imports and a linear program with constraints added at candidate maxima. With one BLAS thread the [repeated search](search.log) reproduced both integer lists exactly on the development machine.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B search.py
~~~

An optional filename prefix saves new proposals. Only the exact checks determine acceptance.
