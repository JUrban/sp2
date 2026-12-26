# A dihedral angle sum for arbitrary sphere packings

The following upper bounds use the same pointwise cropped-cell estimates of Li as [the earlier proof](../../flags/README.md). Those estimates remain external inputs. The bounds apply to the supremum of occupied volume fractions for congruent balls, without assumptions on contacts or layers.

| Dimension | Guaranteed exterior fraction $p$ | Strict density upper bound |
|---|---|---|
| 5 | $7.0\cdot10^{-7}$ | 0.504436945917097 |
| 6 | $3.8\cdot10^{-5}$ | 0.400325337309709 |

Run `venv/bin/python sprint/a19/certify.py` from the project root with assertions enabled. [The log](replay.log) shows the exact rational products before final rounding.

Use the reduction to saturated periodic packings of unit balls and the flag partition in [§1 of the three-radius proof](../../flags/README.md). The last three squared pivot radii are $b,c,q$ and $a_j=2j/(j+1)$. Write $(d_0,b_0,c_0,a)=(a_{n-3},a_{n-2},a_{n-1},a_n)$. Let $f(b,c,q)$ be the comparison exterior fraction of [§3 there](../../flags/README.md), at squared crop radius $R$. Give flags their volume weights. Call a vertex short if $q<H$. Use the following parameters.

| $n$ | $R$ | $H$ | $K$ | $e$ | $\mu$ |
|---|---|---|---|---|---|
|5|1.69|1.79|16|0.010|$7.2\cdot10^{-7}$|
|6|1.67|1.900|5|0.006|$2.85\cdot10^{-5}$|

## 1. A direct cosine bound

At a short vertex put the origin at the vertex. Its nearest sites $y_i$ form a full simplex $S$ of circumradius $\sqrt q$ with positive circumcentre barycentric weights $\lambda_i$. Write $D_{ij}=|y_i-y_j|^2-4$ for $i\ne j$ and $D_{ii}=0$. Put $t=1-q/2$, $A=I-D/4$ and let $Y$ have columns $y_i$. Then
$$
 Y^TY=2(A-t\mathbf1\mathbf1^T),\qquad A\lambda=t\mathbf1.
$$
Since $t>0$ and the kernel of $Y$ is spanned by $\lambda$, $A$ is positive definite. The entries of $B=A^{-1}$ are nonnegative by the Neumann series. Indeed $D/4$ has norm less than one for the maximum norm with coordinate weights $\lambda_i$ since $(D/4)\lambda=\lambda-t\mathbf1$.

Let $G$ have columns the gradients of the affine barycentric coordinates on $S$, with lengths $g_i$. Thus $G^TY=I-\lambda\mathbf1^T$ and $YG^T=I$. It follows that
$$
 G^TG=\tfrac12(B-\lambda\lambda^T/t).
$$
Indeed $G=YB/2$ by the formula for $Y^TG$ and injectivity of $Y^T$. For the pair $i,j$ let $\theta$ be the internal dihedral angle of $S$ between the corresponding facets. This is the exterior turn of the dual Voronoi two-face at the vertex. In the plane orthogonal to the common hinge, the two extra sites project relative to that hinge along the outward normals to the two incident Voronoi edges. Thus for $z=\cos\theta$,
$$
 g_i g_j z=- (G^TG)_{ij}\le\lambda_i\lambda_j/(2t).
$$

The distances from the origin to the two facet hyperplanes are $h_i=\lambda_i/g_i$, $h_j=\lambda_j/g_j$. The squared distance to their intersection is $q-b$ by the circumcentre projection property. Inverting the Gram matrix of the two unit gradients gives
$$
 q-b=\frac{h_i^2+h_j^2+2zh_i h_j}{1-z^2}
 \ \ge\ \frac{2h_i h_j}{1-z}
 \ \ge\ \frac{4tz}{1-z}.
$$
Consequently
$$
 z\le \frac{q-b}{4-q-b}\le Z(q):=\frac{q-b_0}{4-q-b_0}.
$$
This avoids splitting the squared excesses between hinge and extra sites. In particular a turn of at most $72^\circ$ requires $q\ge (b_0+(4-b_0)\cos(2\pi/5))/(1+\cos(2\pi/5))$.

## 2. A charge on polygon corners

Let
$$
 \psi(\theta)=\max\{\theta-\pi/2,\ (K-1)(2\pi/5-\theta)\},
 \qquad \gamma=\frac{K-1}{K}\frac\pi{10}.
$$
One always has $\psi\ge-\gamma$. The sum of $\psi$ over the corners of a convex polygon is nonnegative. For at most four corners sum the first branch, using that the turns total $2\pi$. For at least five sum the second. Even a subset of at least five corners already has nonnegative sum by the second branch.

For a fixed prefix ending at a two-face the remaining flag weights are proportional to doubled incidence triangle areas $w$. At a short corner assign to both flags there the fraction
$$
 p+\mu\psi(\theta)/(w_1+w_2).
$$
The two incidence triangles have positive areas since the pivots are orthogonal and internal. At a long corner use the actual exterior fraction. Section 4 checks this is at least $p$ and each long incidence at an edge shared with a short corner supplies at least $2\mu\gamma$ above $wp$, in units of doubled area. Thus mixed polygons suffice as well. If there are one to four short corners, two transitions cover the losses. This proves an overall mean of at least $p$ for the assigned fractions.

At a short vertex the flags constitute the circumcentric subdivision of $S$ across all incident cells. For the hinge $F_{ij}$ omitting $i,j$ their total volume for that pair is
$$
 |F_{ij}|(w_1+w_2)/(n(n-1)).
$$
Indeed the flags up to the hinge subdivide it, and the final two pivots add the two orthogonal heights whose product is $w$. The two extra sites' projections transverse to the hinge have area determinant $1/(g_i g_j\sin\theta)$ since their dual basis consists of the two barycentric gradients. Thus
$$
 |S|=|F_{ij}|/(n(n-1)g_i g_j\sin\theta).
$$
So the assigned mean at this vertex equals $p+\mu\sum_{i<j}g_i g_j\sin\theta\,\psi(\theta)$.

## 3. Bounding the assigned mean

Put $k=309/1000<\cos(2\pi/5)$ and $z_0=((K-1)k+e)/K$. Then
$$
 \sin\theta\,\psi(\theta)
 \le -z+e+K(z-z_0)_+.
$$
On the second branch $\theta\le\pi/2-\gamma$. Integrating sine between $\theta$ and $2\pi/5$ gives $\sin\theta(2\pi/5-\theta)\le z-\cos(2\pi/5)$ in either order. On the first branch $z\le\sin\gamma\le\gamma$. The function $z-\sqrt{1-z^2}\arcsin z$ vanishes at zero and has derivative $z\arcsin z/\sqrt{1-z^2}\ge0$. On $[0,\gamma]$ the derivative is at most $z^2/(1-\gamma^2)$, so the function is at most $\gamma^3/(3(1-\gamma^2))<e$ by the checker, using $\pi<22/7$.

Write $D_g=\sum g_i^2$. The gradients sum to zero, hence $\sum_{i<j}g_i g_j z=D_g/2$. Also $\sum_{i<j}g_i g_j\le nD_g/2$, and $D_g\ge n^2/((n+1)q)$ by Cauchy applied to $\operatorname{tr}(YG^T)=n$. For the excess term in the last display use §1 to obtain
$$
 g_i g_j(z-z_0)_+\le (1-z_0/Z(q))_+\frac{\lambda_i\lambda_j}{2t}.
$$
Using $\sum_{i<j}\lambda_i\lambda_j\le n/(2(n+1))$ the assigned mean is at most $p+\mu C(q)$ where
$$
 C(q)=\frac1{2(n+1)}\left[-\frac{(1-ne)n^2}q+
 \frac{Kn}{2-q}(1-z_0/Z(q))_+\right].
$$
This increasing function is implemented as **cost**.

## 4. Checking the exterior contributions

The comparison fraction is nondecreasing in each argument, and jointly convex up to $H$ by the [three-radius proof](../../flags/README.md) and **minimum_slope**. We use [the earlier lower evaluator](../a02/certify.py) only with $b<R$. Its six-dimensional kernel when $c>R$ still obeys the required convexity at the larger $H$. In the notation of [§4 there](../a02/README.md), $S\ge\sum_{i=1}^4(R-s_i)/(H-s_i)>2$ and $\dot S\ge-7/4$, so $S^2-S+\dot S>0$. Its 20 Jensen intervals and degree-two truncation are unchanged.

### Short vertices

On an interval $[x,y]$ of final squared radii let $P=p+\mu C(y)$. If $P\le0$, no work is needed. Otherwise the checker uses the following conditional argument. Under volume weights the probability of omitting site $i$ to reach the penultimate facet is $s=\lambda_i$. By [§1 of the previous centroid proof](../a02/README.md), for $t_y=1-y/2$,
$$
 t_y\le s\le(1-(n-1)t_y)/2,\qquad
 z(s):=\max\{c_0,x(1-s^2/(1-s)^2)\}\le c\le h:=4-4/y.
$$
Conditional on this omission, the facet itself has the volume distribution of its own circumcentric subdivision. Apply the single stretched edge argument of [§2 of the three-radius proof](../../flags/README.md) in dimension $n-1$ with threshold $c$ to get
$$
 \mathbb E[b\mid i]\ge b_0+T(c),\qquad
 T(c)=\frac{4(3-d_0)}{c-d_0}(1-c/2)\frac{n-2}{(n-1)^2}(c-c_0).
$$
This uses the exact choice of stretch in the previous centroid proof, or the trivial lower bound at $c=c_0$. The function $T$ is concave since $(c-c_0)/(c-d_0)$ is increasing and concave and the other nonconstant factor is positive affine decreasing.

For every certified interval $[x,y]$ the verifier finds a single $L\ge0$ and a partition of the omission weight range. On each part $[l,r]$ it proves
$$
 f\left(b_0+\min\{T(z(r)),T(h)\},z(r),x\right)
 \ge P+L\left(\frac1{(n+1)l}-1\right).
$$
The first two arguments are lower bounds for the conditional means because $z$ decreases and the minimum of a concave function lies at an endpoint. By Jensen this lower bounds the actual mean on the facet, and replacing $l$ by $s$ on the right preserves the inequality. Multiplying by $s$ and summing over the $n+1$ omissions cancels the last term. Thus actual exterior covers the assignment at each short vertex in aggregate. The checker rounds comparison arguments down to a grid of spacing $10^{-9}$, keeping $c\ge c_0$, and floors the exterior lower estimate at precision $10^{-15}$. The subdivision heuristic is immaterial since every accepted interval passes the displayed inequality on every part.

### Long incidences

All long flags have exterior at least $f(b_0,c_0,H)>p$. At a transition the short endpoint guarantees an orthogonal edge pivot on the edge, so $w\ge\sqrt{(c-b)(H-c)}$ on the long side. We have $c_0\le c\le4-4/H$ and $b_0\le b\le4-4/c$. The checker covers these parameters by rectangles $[i,j]\times[l,r]$, reducing $j$ by the bound at $r$. It takes
$$
 w^2\ge\max\{l-j,r-4+4/r\}(H-r)
$$
by monotonicity of $c-4+4/c$. It checks $w(f(b,c,H)-p)\ge2\mu\gamma$ by squaring, using $f(b_0,l,H)$ as a lower bound.

In dimension six the verifier can also use the following second lower bound. Put $W=i+(l-i)/2+(H-l)/6$. For $W>R$ let $p_s=(W-R)/(W-s)$ for $s=0,1,4/3,3/2$. Then
$$
 f(b,c,H)\ge \frac{15}{16}\prod_s p_s\left(1-\frac15\sum_s p_s\right).
$$
Indeed apply Jensen to the convex kernel in [§3 of the three-radius proof](../../flags/README.md). The averages of the two squared tail ratios on the normalized triangle are $1/2,1/6$ and the resulting mean argument is at least $W$. In the kernel keep the four factors $p_s$, replace the inverse square roots by one, and use $\sqrt{1-Z_4}\ge1-Z_4$. Each simplex coordinate has mean $1/5$. The normalization is $6!/(2\cdot 2^4\cdot 4!)$.

Finally sum exterior volumes over the period as in [§4 of the three-radius proof](../../flags/README.md). Multiply the respective cropped-cell bounds $0.504437299023206166$ and $0.400340550250618$ by $1-p$. Both products are strictly below the displayed endpoints.
