# A consistency test for signed matching

29 December 2026, 14:36 UTC. This returns to the [matching problem](../plan.md). The [angular calibration](../../../angular/plan.md) indicates that even a sharp near-contact count under an optimistic taper would leave a large unrestricted gap. Seek a way to charge deficits throughout a region instead.

## The target

Use $Y=L$ the Barnes–Wall lattice of minimum separation two. Let $X$ be any periodic packing with even squared distances and density $1/16$, including a different orientation. Write $c_y(z)=C(z-y)$ using [the signed partition of unity](../cardinal.pdf). For each $y\ne t$ seek real symmetric edge entries $b_{yt}(z)$, with $\sum_{x\in X} b_{yt}(x)=0$ for every placement of $X$. Set $M_{yt}=b_{yt}$ off diagonal and
$$
 M_{yy}=c_y-\sum_{t\ne y} b_{yt}.
$$
If $M(z)$ is positive semidefinite for every $z$, then $M(z)\succeq cc^T$ because $M\mathbf 1=c$ and $\sum c_y=1$. Sum over $X$ to get the contraction
$$
 \sum_{x\in X}\left(\sum_{y\in S} c_y(x)\right)^2\le |S|
$$
for every finite $S\subset Y$. Cauchy–Schwarz on the terms where the inner sum is positive gives at least $|S|$ distinct points in $X$ of distance strictly below two from $S$. This suffices for the two-copy density comparison. Absolute convergence is required throughout.

More weakly, for all such $S$ write $v=\sum_{y\in S}c_y$. A sufficient pointwise inequality is
$$
 \sum_{y\in S,t\notin S} b_{yt}(z)\le\min(v,1-v).
$$
Indeed when $\mathrm{dist}(z,S)\ge 2$ we have $v\le0$, and otherwise use $1-v$. Add $v$ and sum over $X$. Positive semidefiniteness would give the stronger right side $v-v^2$.

## Interpolation

A sufficient condition for zero sums is Fourier vanishing at zero and at all integral squared radii starting at two. Both proposed inequalities with equality on summing at $X=Y$ require value zero at every $w\in Y$ for all edges. For the weaker one, use the inequalities for singletons and pairs. Differentiating at these maxima forces
$$
 \nabla b_{y,y+p}(w)=\frac{p}{3072}
  (\mathbf1_{w=y}-\mathbf1_{w=y+p})
$$
for each contact $p$. All other edges have vanishing gradients there. One cannot just force the Fourier zero at squared radius one as well. A twist by a character of order two in the lattice Poisson identity would then annihilate a nonzero derivative.

A possible way to interpolate these gradients is to use the gradient of $A=G(\cdot/\sqrt 2)$ from the signed construction. Its Hessian stencil on $Y$ has a quadratic zero and is negative definite off zero on the dual torus. Before inversion match the linear term using the radial $K$ and an angular kernel of degree two whose theta quotient should be
$$
  \frac{(b^2-a^2)/2-ab\log(b/a)}{a^2 b^2 c^2}.
$$
This has weight $-8$ and changes sign under the required interchange. Verify decay, spectral conditions and normalization. Even after solving interpolation the inequalities away from lattice points constitute the main obstruction. In particular a kernel with a slowly decaying inverse correction might have the wrong signs at great distances. Investigate faster decay and a comparison using only finite cuts. A proof for two copies alone would still leave arbitrary packings open.
