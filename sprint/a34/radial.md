# A radial improvement for nonnegative graph witnesses

Let $v\ge0$ be nonzero and assume $Jv\ge\lambda v$ for
$0<\lambda<1$. Equality is permitted, so the exact Perron vector works.
Define
$$
 P=\frac{(\sum_i\sqrt{D_i}v_i)^2}{d\,\sum_i v_i^2},\qquad
 R=\sqrt{2/(1-\lambda)} .
$$
Then the occupied density of **any** unit ball packing satisfies
$$
 \boxed{\displaystyle
 \Delta_n\le
 P\left(\frac{1-\lambda}{2}\right)^{n/2}
 \frac{n+2}{2-\lambda^{n/2}(2+n(1-\lambda))}.}
$$

This replaces the angular parameter optimization for a fixed Perron
vector. In particular for $\lambda$ bounded away from 1 the gain factor
in the bound tends to $1/e$ compared with using that same vector in
(1) and (2) of [the graph proof](../lead/paths/README.md) at
$s=\lambda-2(1-\lambda)/n$. It does not assume special formulas for the
scalar spherical polynomial or use derivatives of that polynomial.

## Proof

Write $b=1-\lambda$. As in [the finite proof](README.md), take
$K=\sum_i\sqrt{D_i}v_i K_i$. Then the scalar kernel
$G=\|K\|_{HS}^2$ is pointwise nonnegative and $(t-\lambda)G$
is positive semidefinite by $Jv\ge\lambda v$. The kernel $G$
dominates the constant kernel $g=d^2\sum_i v_i^2$ in positive
semidefinite order. Indeed expand the squared norm as in the direct
proof and apply trace Cauchy–Schwarz on the diagonal blocks with
arbitrary real weights at the code points. The constant diagonal of
$G$ is $gP$.

Take any observation point and all packing centers with distance
$r\in(\sqrt\lambda R,R)$ from it. Use the center directions in $G$.
Write
$$
 f(r)=\sqrt{2-br^2},\qquad q(r)=f(r)/r.
$$
Since $|f'(r)|=br/\sqrt{2-br^2}\ge\sqrt\lambda$ throughout the
annulus, $(f(r)-f(r'))^2\ge\lambda(r-r')^2$. Expanding gives
$$
 2f(r)f(r')\le 4-r^2-r'^2+2\lambda rr'.
$$
The cosine law at separation at least two now gives
$t\le\lambda-q(r)q(r')$ for every distinct pair.

Consequently $F=(t-\lambda)G+q(r)q(r')G$ has nonpositive
off-diagonal entries and dominates $g\,q q^T$. Weighting by
$c(r)=q(r)/(b+q(r)^2)$ gives
$$
 g\left(\sum_r c(r)q(r)\right)^2
 \le \sum_{r,r'} c(r)c(r') F_{r,r'}
 \le gP \sum_r c(r)^2(b+q(r)^2).
$$
The sums are over centers with multiplicity. Since
$c(r)q(r)=c(r)^2(b+q(r)^2)=1-r^2/R^2$, this proves the pointwise
packing inequality
$$
 \sum_{\sqrt\lambda R<r<R}(1-r^2/R^2)\le P.
$$
Averaging over observation points as in the finite proof gives the
claimed density bound by dividing $P$ by
$$
 nR^n\int_{\sqrt\lambda}^1(1-u^2)u^{n-1}\,du
 =R^n\frac{2-\lambda^{n/2}(2+n(1-\lambda))}{n+2}.
$$
Boundary effects disappear for arbitrary packings by applying this to
centers in a radius-$L$ ball and integrating over the concentric
radius-$(L+R)$ ball, then taking the upper density limit.

For comparison, the one-annulus argument with that same Perron vector
at the stated $s$ gives the factor
$\frac{n+2}{2}(1+2/n)^{n/2}$ multiplying $P/R^n$, before correction
for any excluded inner radius. This proves the claimed limiting ratio.
