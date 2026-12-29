# Quadratic weights on caps and in Euclidean space

29 December 2026, 16:26 UTC. Motivation from pricing projected neighbors of pairs in the [6999 bound](../record/README.md) and the [weighted count of thirty](../../flat/criterion.md). The numeric tests of joint diagonal charges changed the unrestricted objective very little. For the cap go below height $1/\sqrt2$, keeping a sharp weight instead of a cardinality bound. This gave a very short direct proof below.

Take $m$ points $x_i$ of mutual distances at least $\sqrt2$, write $u_i=|x_i|^2$, $M=\sum u_i$, $W=\sum1/u_i$, in dimension $d$. For positive $u_i$ use the Gram matrix divided on both sides by the square roots of its diagonal. The lower bound on its squared trace norm is $m^2/d$. In terms of the original Gram entries $q$ we have

$$
 q^2+q\le h^2-h,\qquad h=(u_i+u_j)/2
$$

off the diagonal. Summing with weights $1/(u_i u_j)$ and adding the diagonal cost $2W$ gives

$$
 m^2/d \le m^2/2+(M/2+2-m)W .
$$

Thus $M\ge d(m-2)/(d-1)$ for $d\ge2$ by $MW\ge m^2$. The loss terms force a simplex or a cross-polytope at equality. For balls at separation two this yields an upper bound of two on the sum of $(1-|x|^2(d-1)/(2d))_+$ about any test point. Integrating gives a weak density estimate. The force here is as a **local** cap or projection estimate.

Now allow actual points $(x_i,z_i)$ separated by $\sqrt2$, with $z_i$ in any Euclidean space. The upper endpoint for $q$ increases by $|z_i-z_j|^2/2$. The extra cost is this quantity times $q+h$, still divided by $u_i u_j$. On the cap $z_i=\sqrt{2-u_i}>\sqrt a$ for $a=(d-2)/(d-1)$, one has $q+h\le3-2a$ off the diagonal. Also $(z_i-z_j)^2\le(u_i-u_j)^2/(4a)$. Total extra cost at most

$$
 \frac{3-2a}{4a}(MW-m^2).
$$

This is covered by the slack whenever $(d+1)/(4(d-2)) \le (d-2)/(2d)$, hence for $d\ge8$. Equality in the nontrivial range still requires equal heights, by the strict cap cutoff. This argument needs neither stationarity nor a bound for the number of contributors. Try a sharper comparison using the actual negative endpoint $-\sqrt{u_i u_j}$.

For the 16-dimensional edge count let $u_i$ be squared transverse norms after scaling by $\sqrt2$, and $z_i$ axial coordinates. Here height changes can be large relative to radial differences. Instead use the extra term in the normalized Gram matrix with its original axial contribution retained. The axial trace is small and gives a quadratic error. For 30 contributors this should approach the exact slope 30. Determine what happens at smaller populations.
