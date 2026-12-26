# A larger four-dimensional cubic-count surplus

Let $X\subset\mathbb R^4$ be finite with interpoint distances at least two. Write
$$
 W(x)=\sum_{y\in X\setminus\{x\}}\left(
 \frac{(2\sqrt2-|x-y|)_+}{2\sqrt2-2}
 \right)^3 .
$$
Then
$$
 \boxed{\displaystyle
 \left|\bigcup_{x\in X} B(x,\sqrt2)\right|
 \ge8|X|+B\sum_{x\in X}(24-W(x)),\qquad B=0.181.}
 \tag{G}
$$
This strengthens the coefficient $1/6$ in [Li's Theorem 1.1(a)][li] by 8.6%. The proof of (G) does not assume any count theorem. To interpret this as a surplus use $W(x)\le24$, [Li's Proposition 2.1][count]. We have not replayed his counting proof. The global density endpoint $\pi^2/16$ is already sharp. We make no priority claim.

For example, in a periodic packing with mean cubic count $\bar W$, apply (G) to the centers in a large cube. Its union fits in the cube expanded by $\sqrt2$ per side and end effects in the finite sum are of order the surface area. The occupied fraction is bounded by
$$
 \frac{\pi^2/2}{8+B(24-\bar W)}.
$$
The coefficient matters for every nonzero mean deficit. For arbitrary packings the same estimate with the arithmetic mean for a finite window, and the inflated volume on the left, works before taking limits.

There is an elementary upper limit for the coefficient in (G). Dilate $\sqrt2D_4$ by $1+h$ with $0<h<\sqrt2-1$. Its volume per center is $8(1+h)^4$. Its only neighbors with positive weight are its first 24, of weight $(1-h/(\sqrt2-1))^3$ each. The same cube argument forces
$$
 8(1+h)^4\ge8+24B\left(1-(1-h/(\sqrt2-1))^3\right).
$$
Subtracting 8, dividing by $h$ and letting $h$ decrease to zero gives $B\le4(\sqrt2-1)/9=0.1840949\ldots$. Thus (G) achieves over 98% of the largest coefficient possible in this form. A [separate derivative bound](barrier.md) caps the independent pyramid method at about 0.18200422.

Run from the root with Python, python-flint and NumPy.

```sh
venv/bin/python sprint/a08/verify_global.py
```

[Replay log](global.log). The optional [coefficient search](search.py) uses SciPy's HiGHS interior point solver to fit the radial and price polynomials jointly. It adds constraints at failed Bernstein coefficients, then freezes the radial polynomial and minimizes the change in the prices. Running `venv/bin/python sprint/a08/search.py` reproduced [the certificate](certificate.json) byte for byte as `candidate.json` in this directory. The SciPy warning that the option `run_crossover` is passed to HiGHS verbatim is expected. Search iterates may vary by platform. Verification is separate and exact.

The proof below follows [Li's flag comparison][signs] and [his angular calculation][cells]. The change is a stronger reciprocal estimate for the deletion probabilities, used at all three stages, together with a new angular polynomial bound and fitted prices. We work directly in cropped Voronoi cells, which also gives one formula for all sizes of sphere-terminated flags.

## From volumes to flags

Apply [§1 of the pointwise argument](README.md#1-partition-and-angles) separately to each center, with $V=8$, $A=8+24B$, and the new $B$ of (G). The score for a flag in a facet, divided by its volume, remains $\phi=\mathbb E K(s,q)$ with these constants. The truncated cells partition the union up to null sets. Their scores sum to the left side minus the right side of (G). Initial spherical pieces already have nonnegative score.

For a terminal vertex in the open ball the $5!$ flags at that vertex in all cells form the circumcentric subdivision of the five-site Delaunay simplex. To see the volume weights, cone that simplex from its circumcenter, then each facet from its own center, and continue. At each step the relative weights of deleting a site are the barycentric coordinates of the circumcenter by the pyramid formula. The same issue for a flag ending on the sphere after a tetrahedron is simpler. The two possible endpoints are on the perpendicular to the tetrahedron through its center. For each endpoint belonging to the truncated cells of these four sites, every order of their flags occurs by the interior-pivot argument of §1. They are exactly the cones to that endpoint on the circumcentric subdivision of the tetrahedron. Hence the same successive deletion weights apply, starting at four sites. Extra ties at the spherical endpoint affect none of the flags before that step. For flags with at most three sites we will use a direct sign.

**A further positive term.** Put $\eta=10^{-6}$. In fact we may add $\eta\sum_f |f|\,D_f$ to the right of (G), where $f$ ranges over the branches of this partition. For an initial spherical branch take $D_f=1$, since its score ratio $1-A/(2\pi^2)$ exceeds $\eta$. For a facet branch take $D_f=s+m+t+r$ with the four nonnegative variables defined below. This gives a volume-weighted error bound for the radii, even without any assumption about the number of neighboring sites.

## A stronger deletion estimate

Let $S$ have $n=3,4,5$ sites, squared circumradius $x<2$, and write $j=n-1$, $a=2-x$. Denote by $y$ the squared circumradius after deleting $i$, and by $\beta_i$ the current circumcenter weight of $i$. Use the notation $U_S,\kappa_n(x)=1-n(2-x)/2$ of the [local argument](README.md#3-averaging-at-one-center), with $U_S$ the sum of all unordered squared edge excesses in units of four. Now allow **all** sites to be deleted. In particular
$$
 \sum_i\beta_i U_{S-i}=U_S-\kappa_n(x),\qquad
 \sum_i U_{S-i}=(n-2)U_S.
 \tag{2}
$$

The displacement $\sqrt{x-y}$ of the two circumcenters is the perpendicular distance from the current center to the opposite facet. Dividing by the altitude of $i$, which is at most $\sqrt x+\sqrt{x-y}$, gives
$$
 \frac a{\beta_i}\le a+a\sqrt{\frac{x}{x-y}}
 =2-\frac{x}{z(z+a)}(4x-4-xy),\qquad z=\sqrt{x(x-y)} .
$$
The last factor $4x-4-xy$ is nonnegative by the face inequality of §1. Use $p_2=0.708$, $p_3=0.578$, $p_4=1/2$. Since $y\ge2-2/j$ and $x\le2$, we have $z/x\le1/\sqrt j\le p_j$. Hence
$$
 \frac{x}{z(z+a)}=\frac1{x-y+a z/x}\ge\frac{j/2}{1-u}\ge H_j(x,y),
 \quad
 u=\frac j2\big(a(1-p_j)+y-(2-2/j)\big),\quad
 H_j=\frac j2(1+u+u^2).
$$
Indeed $0\le u<1$ since $x-y+a p_j>0$. Put
$$
 L_n(x,y)=2-(n-2)a-H_j(x,y)(4x-4-xy).
$$
The uncorrected choice $H_j=j/2$ recovers [Li's opposite-facet estimate][signs]. With this larger choice we still have $L_n\ge a/\beta_i-(n-2)a$. Thus by (2)
$$
 \sum_i\beta_i\big[L_n(x,y)U_{S-i}-(n-2)a\kappa_n(x)\big]\ge0.
 \tag{3}
$$

## The joint inequality

With squared radii $(1+s,b,c,d)$ put
$$
 m=3b/2-2,\qquad t=2c-3,\qquad r=5(2-d)/2 .
$$
All four variables $s,m,t,r$ lie in $[0,1]$. Define
$$
 \begin{aligned}
 \delta_1 &= L_3(b,1+s)s-(2-b)m,\\
 \delta_2 &= L_4(c,b)(s+m)-2(2-c)t,\\
 \delta_3 &= L_5(d,c)(s+m+t)-3(2-d)(1-r).
 \end{aligned}
$$
The certificate below proves, for nonnegative polynomials $\lambda,\mu,\nu$,
$$
 \phi-\eta(s+m+t+r)\ge \lambda(m,t,r)\delta_1 + \mu(t,r)\delta_2 + \nu(r)\delta_3.\tag{4}
$$
This is used for four or five sites. On deleting a site from a triangle $F$, $s$ is precisely the remaining edge excess. Thus (3) discards the first term in the average, while (2) replaces $s+m$ by $U_F$ in the other two. Now average over deletions from the tetrahedron $T$. Equation (3) discards the second term while (2) replaces $U_F+t$ by $U_T$. For five sites the remaining term has nonnegative mean by (3) again, since $1-r=\kappa_5(d)$. For four sites $d=2$, so $L_5(2,c)=2t^3\ge0$ and the remaining term is nonnegative outright. This proves the required average sign in each group.

## Exact angular checks

The [checker](verify_global.py) reads terminating decimals as rational numbers. The tensor Bernstein sign algorithm is described in the [local arithmetic certificate](README.md#5-arithmetic-certificate). Here are all the inequalities used to replace the angular integrals.

Set $q_0=1/3+u^2/6+u^2v^2/2$ in the notation of §1. Then $\mathbb E K(0,q_0)=0$. This also follows from the reference packing $\sqrt2D_4$. Its Voronoi cell is cut out by $|x_i|+|x_j|\le\sqrt2$ for all pairs, with vertices $\pm\sqrt2 e_i$ and $(\pm1,\pm1,\pm1,\pm1)/\sqrt2$. These follow by maximizing a linear functional after sorting and making the coordinates nonnegative. It lies in the ball of radius $\sqrt2$, and all longer lattice vectors have norm at least $2\sqrt2$, so no other cuts matter. Its volume is the covolume $8$ and its cubic count is $24$. All flags have $(1,b,c,d)=(1,4/3,3/2,2)$. Indeed at an axis vertex every active neighbor differs by $\sqrt2$ times a signed coordinate vector from that vertex, as does the origin. At a sign vertex they differ by sign vectors scaled by $1/\sqrt2$ having two signs reversed relative to the displacement to the origin, or all four reversed at a tangency to a longer neighbor. In both cases the displacement vectors are mutually orthogonal or antipodal, and any subset retained at an interior pivot has no antipodal pair. Thus each subset is regular. The score is zero in total and its ratio is common to all flags, proving the identity.

Let $P$ denote the polynomial with coefficient list `P` in the data, $G(s,q)=\sum_i s^iG_i(3q-2)$ using the successive lists in `G`, and $\varepsilon=0.000125$. The first two checks bound
$$
 \left|\frac{d}{dq}(K(0,q)-P(3q-2))\right|\le\varepsilon.
$$
The derivative of the angular term $-J(0,q)$ is $2\int_0^1z^4/(1+qz^2)^3\,dz$. Use the expansion $(1+qz^2)^{-3}=(8/27)\sum_{i\ge0}\binom{i+2}2 ((1-2qz^2)/3)^i$ through order 15. The absolute tail for the integrated derivative is bounded by twice the first omitted upper bound using ratio argument $1/3$, since successive bounds have ratio below $1/2$. Substituting $q=y^2$ and clearing the positive power $y^5$ verifies both signs.

The next checks give
$$
 K(s,q)-K(0,q)\ge sG(s,q),\qquad G(s,q)\ge\eta.
$$
Use the scalar envelopes $B_5,W_5$ from [Li's Table 1][cells]. The checker verifies $(1+x)^3 B_5(x)\le2$ on $[0,1]$ and $(1+x)(1+h x)^3 W_5(x(2+x))\le1$ on $[0,h]$ with $h=0.414214>\sqrt2-1$. Thus $W_1(s)\ge (1-s)^3W_5(s)$ by the rationalization in the local certificate. Moreover
$$
 J(0,q)-J(s,q)\ge s\int_0^1\!\int_0^1 z^2(1-z^2) B_5(qz^2+as(1-z^2))\,da\,dz .
$$
The double integral is evaluated as a polynomial. Use $q=y^2$, $s=y^2(1-z^2)$ with a new $z\in(0,1]$, clear denominators and divide out $1-z$. The nonnegative sign holds at both enclosure endpoints for $\pi$ and hence between them by concavity, using $G\ge0$.

These facts and the formula for $q$ give
$$
 \phi\ge\Psi:=\mathbb E[P(3q-2)-P(3q_0-2)+sG(s,q)]
   -\varepsilon(m/3+t/6+r/15),
$$
since $\mathbb E|q-q_0|\le m/3+t/6+r/15$. The expectation uses the multinomial identity in §5 of the local proof. When $c=d=2$ the univariate polynomial $\Psi(0,m,1,0)$ is at least $\eta(1+m)$ by direct verification, sufficient for two and three sites since $G\ge\eta$.

For (4), the six consecutive blocks in `multipliers` are tensor Bernstein coefficients, with degrees given by `shape` and the last index varying fastest. All are nonnegative. Multiply the first three polynomials by the $\delta_i$ and the other three by the respective quantities
$$
 3m-(2+m)s,\qquad 4t-(3+t)m,\qquad 5(1-r)-(5-r)t .
$$
These are nonnegative by the three successive face inequalities in §1. The checker subtracts all six products from $\Psi-\eta(s+m+t+r)$ and proves the difference nonnegative throughout the unit four-cube. The first three blocks have exactly the variable dependence needed for the successive averages. This completes the proof of (G).

[li]: https://hexagonmath.org/pdf/2612.02146v1
[count]: https://github.com/Felpix-Studios/sphere-packing/blob/7c17998e895690854512d486e44a824a00c4ee59/preprints/D4/latex/sections/local.tex
[signs]: https://github.com/Felpix-Studios/sphere-packing/blob/7c17998e895690854512d486e44a824a00c4ee59/preprints/D4/latex/sections/signs.tex
[cells]: https://github.com/Felpix-Studios/sphere-packing/blob/7c17998e895690854512d486e44a824a00c4ee59/preprints/D4/latex/sections/cells.tex
