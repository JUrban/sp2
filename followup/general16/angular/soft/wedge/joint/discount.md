# Common neighbors as the fixed edge stretches

[Angular weights](split.md) · [Code](discount.py) · [Checks](discount.log)

Fix any pair $p,q$ at distance at least two in a packing as in the other notes. Put $D=|p-q|^2/4-1$. For a third site $r$ use
$$
 v_r=\frac{|p-r|^2+|q-r|^2-8}{2},\qquad
 X_r=(v_r-\lambda D)_+.
$$
Both estimates
$$
 \sum_r(1-5X_r/2)_+^2<570,\qquad
 \sum_r(1-5X_r/3)_+^2<573
$$
hold with $\lambda=17/25$. On $D\le1/2$ one may take $\lambda=39/50$. This improves both estimates of the mixed proof at every positive $D$. For example, when $|p-q|^2=6$ all $r$ for which $|p-r|^2+|q-r|^2\le8.78$ carry weight one.

## Projecting to fifteen dimensions

Divide the coordinates by two and take the midpoint as origin. The axial coordinate $a$ of a contributing site satisfies $|a|\le v_r/(4\sqrt{1+D})$ by subtracting its two squared distances. Its **total** squared radius is $(3+v_r-D)/4$ by adding them. Take $X=X_r$, $h=3/5$ and
$$
 Q_X=(3+X-(1-\lambda)D)/4,\qquad
 A_X=(X+\lambda D)/(4\sqrt{1+D}).
$$
The squared radius is at most $Q_X$ and $|a|\le A_X$. Contributions require $X<h$.

For $D\ge5$ at $\lambda=17/25$ we have $Q_X<1/2$. Distinct sites have strictly negative products relative to the midpoint, so at most 17 contribute. Indeed, any affine dependence would exhibit coincident convex combinations on two disjoint supports, contradicting negativity of their product. In the rest take $D<5$ or $D\le1/2$ respectively.

For two sites with labels $X,Y$ put
$$
 m=\frac13+\frac{X+Y}9+\frac{(X+Y)^2}{36}.
$$
We will bound the cosine of their projected directions by $m$. Let $u,w$ be their projected radii. Then
$$
 u^2+w^2-2muw+(a-b)^2\le1,\quad
 0\le u\le\sqrt{Q_X-a^2},\quad
 0\le w\le\sqrt{Q_Y-b^2},
$$
where $b$ is the second axial coordinate. To see the asserted inequality, maximize on this rectangle by separate convexity. At any vertex with a zero radius the value is at most $Q_h+3A_h^2<1$. This upper bound is convex in $D$ since $(h+\lambda D)^2/(1+D)$ is convex. Check the endpoints, with equality only at $D=5$ in the first case. It follows also that when two or more sites contribute the projected radii are positive by separation.

At the remaining vertex the upper bound is
$$
 Q_X+Q_Y+2A_XA_Y - 2m\sqrt{(Q_X-A_X^2)(Q_Y-A_Y^2)}.
$$
Write $R_X=4(1+D)(Q_X-A_X^2)$ and $S=4(1+D)(Q_X+Q_Y+2A_XA_Y-1)$. The checks are $R_X>0$ and $4(3m)^2R_XR_Y-9S^2\ge0$. This proves the claimed inequality. Separation then gives the cosine bound. For either width $H=2/5,3/5$ use labels $X/H$ on $X<H$. The hypotheses of the [two tests](split.md) are exactly satisfied.

## Small polynomial check

Run `python -IB discount.py | diff -u discount.log -` with pipe error checking and python-flint. Parametrize $(D,X,Y)$ on the unit cube in that order over $[0,5]\times[0,3/5]^2$ or $[0,1/2]\times[0,3/5]^2$. The two polynomials have degrees at most $(2,2,0)$ and $(4,6,6)$. All Bernstein coefficients in the first box and all in the second are nonnegative, with minimum 3 for the radius polynomial. There are three zero coefficients per box for the other polynomial. The direct calculation converts monomials by binomial coefficients. The second solves for all coefficients from exact scalar values by interpolation. The two calculations agree on all 508 entries.
