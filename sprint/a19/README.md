# A dihedral angle sum for arbitrary sphere packings

The following upper bounds use the same pointwise cropped-cell estimates of Li as [the earlier proof](../../flags/README.md). Those estimates remain external inputs. The bounds apply to the supremum of occupied volume fractions for congruent balls, without assumptions on contacts or layers.

| Dimension | Guaranteed exterior fraction $p$ | Strict density upper bound |
|---|---|---|
| 5 | $2.55\cdot10^{-6}$ | 0.504436012708094 |
| 6 | $4.4\cdot10^{-5}$ | 0.400322935266408 |

Run `venv/bin/python sprint/a19/certify.py` from the project root with assertions enabled. [The log](replay.log) shows the exact rational products before final rounding.

Use the reduction to saturated periodic packings of unit balls and the flag partition in [§1 of the three-radius proof](../../flags/README.md). The last three squared pivot radii are $b,c,q$ and $a_j=2j/(j+1)$. Write $(d_0,b_0,c_0,a)=(a_{n-3},a_{n-2},a_{n-1},a_n)$. Let $f(b,c,q)$ be the comparison exterior fraction of [§3 there](../../flags/README.md), at squared crop radius $R$. Give flags their volume weights. Call a vertex short if $q<H$. Use the following parameters.

| $n$ | $R$ | $H$ | $K$ | $e$ | $\mu$ | $\nu$ |
|---|---|---|---|---|---|---|
|5|1.69|1.820|7|0.008|$2.35\cdot10^{-6}$|$5.2\cdot10^{-6}$|
|6|1.67|1.900|5|0.006|$3.1\cdot10^{-5}$|$2\cdot10^{-6}$|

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

For a fixed prefix ending at a two-face the remaining flag weights are proportional to doubled incidence triangle areas $w$. In any polygon with a short corner, the hinge is the fixed simplex dual to the two-face. Write $F$ for the sum of the squared edge excesses over four in that hinge and $M(F)=\mu+\nu F$. At a short corner assign to both flags there the fraction
$$
 p+M(F)\psi(\theta)/(w_1+w_2).
$$
The two incidence triangles have positive areas since the pivots are orthogonal and internal. At a long corner use the actual exterior fraction. Section 4 checks this is at least $p$ and each long incidence at an edge shared with a short corner supplies at least $2M(F)\gamma$ above $wp$, in units of doubled area. Thus mixed polygons suffice as well. If there are one to four short corners, two transitions cover the losses. This proves an overall mean of at least $p$ for the assigned fractions.

At a short vertex the flags constitute the circumcentric subdivision of $S$ across all incident cells. For the hinge $F_{ij}$ omitting $i,j$ their total volume for that pair is
$$
 |F_{ij}|(w_1+w_2)/(n(n-1)).
$$
Indeed the flags up to the hinge subdivide it, and the final two pivots add the two orthogonal heights whose product is $w$. The two extra sites' projections transverse to the hinge have area determinant $1/(g_i g_j\sin\theta)$ since their dual basis consists of the two barycentric gradients. Thus
$$
 |S|=|F_{ij}|/(n(n-1)g_i g_j\sin\theta).
$$
So the assigned mean at this vertex equals $p+\sum_{i<j}M(F)g_i g_j\sin\theta\,\psi(\theta)$.

## 3. Bounding the assigned mean

Put $k=309/1000<\cos(2\pi/5)$ and $z_0=((K-1)k+e)/K$. Then
$$
 \sin\theta\,\psi(\theta)
 \le -z+e+K(z-z_0)_+.
$$
On the second branch $\theta\le\pi/2-\gamma$. Integrating sine between $\theta$ and $2\pi/5$ gives $\sin\theta(2\pi/5-\theta)\le z-\cos(2\pi/5)$ in either order. On the first branch $z\le\sin\gamma\le\gamma$. The function $z-\sqrt{1-z^2}\arcsin z$ vanishes at zero and has derivative $z\arcsin z/\sqrt{1-z^2}\ge0$. On $[0,\gamma]$ the derivative is at most $z^2/(1-\gamma^2)$, so the function is at most $\gamma^3/(3(1-\gamma^2))<e$ by the checker, using $\pi<22/7$.

Write $D_g=\sum g_i^2$. The gradients sum to zero, hence $\sum_{i<j}g_i g_j z=D_g/2$. Also $\sum_{i<j}g_i g_j\le nD_g/2$, and $D_g\ge n^2/((n+1)q)$ by Cauchy applied to $\operatorname{tr}(YG^T)=n$. Thus the contribution to the assigned mean from the $\mu(-z+e)$ terms is at most $-\mu(1-ne)n^2/(2(n+1)q)$.

### The terms proportional to hinge excess

Fix a squared radius interval $x\le q\le y$. Let $h=n-1$ and let $E$ be the sum of excesses in the whole simplex. For each edge $k,l$, the pairs $i,j$ whose hinge contains it are the pairs avoiding both $k,l$. Write $I$ for the remaining $h$ indices and $m=\lambda_k+\lambda_l$. Then
$$
 2\sum_{i<j\in I}g_i g_j(z-e)
 \ge (1-(h-1)e)\sum_{i\in I}g_i^2
       -\left|\sum_{i\in I}G_i\right|^2
$$
where $G_i$ denotes the $i$th gradient. Since $G_i\cdot y_i=1-\lambda_i$, the sum of squares is at least $(h-1+m)^2/(hy)$. Also
$$
 A\succeq t\operatorname{diag}(1/\lambda_i).
$$
Indeed conjugate the difference by $\operatorname{diag}(\lambda_i)$. The resulting matrix has zero row sums and nonpositive off-diagonal entries, hence is a graph Laplacian. Inverting the inequality and using §1 gives
$$
 G^TG\preceq (\operatorname{diag}(\lambda_i)-\lambda\lambda^T)/(2t).
$$
Testing on the indicator of $I$ bounds the squared gradient sum by $m(1-m)/(2-y)$. Thus the right side above is at least
$$
 L=\min_{m\in\mathbb R}
 \left(\frac{(1-(h-1)e)(h-1+m)^2}{hy}-\frac{m(1-m)}{2-y}\right).
$$
Multiply by $D_{kl}$ and sum. The contribution from the $\nu F(-z+e)$ terms is at most $-\nu LE/2$. For the total excess we use
$$
 E_0=\frac{4(3-b_0)(x-a)}{x-b_0}\le E\le E_1=(n+1)^2(y-a).
$$
The lower bound comes from the [single stretched edge estimate](../a02/README.md) at the actual $q$ and monotonicity of $(q-a)/(q-b_0)$. At $q=a$ zero suffices. The upper bound is the centroid identity.

### The positive part

At each pair $b\ge b_0+F/h^2$ by the centroid identity. Set $r=h^2(y-b_0)$, $U=1-z_0$, $V=2z_0(2-y)h^2$. The cosine bound in §1 implies
$$
 g_i g_j(z-z_0)_+\le
 \left(U-\frac{V}{r-F}\right)_+\frac{\lambda_i\lambda_j}{2-y}.
$$
Indeed $F<r$ and for positive excess use $(z-z_0)/z\le1-z_0(4-y-b)/(y-b)$. Let $P_*$ be the maximum on $0\le F<r$ of $M(F)(U-V/(r-F))_+$. The untruncated function is concave. If its derivative at zero is nonpositive then $P_*=\mu(U-V/r)_+$. Otherwise elementary maximization gives
$$
 P_*=U(\mu+\nu r)+\nu V-2\sqrt{\nu UV(\mu+\nu r)}.
$$
The verifier rounds the square root down to a grid of spacing $10^{-20}$. Since $\sum_{i<j}\lambda_i\lambda_j\le n/(2(n+1))$, the assigned mean at a short vertex is at most $p+C(x,y)$ where **cost** bounds
$$
 C(x,y)=-\frac{\mu(1-ne)n^2}{2(n+1)y}
 -\frac\nu2\min(LE_0,LE_1)
 +\frac{KnP_*}{2(n+1)(2-y)}.
$$

## 4. Checking the exterior contributions

The comparison fraction is nondecreasing in each argument, and jointly convex up to $H$ by the [three-radius proof](../../flags/README.md) and **minimum_slope**. We use [the earlier lower evaluator](../a02/certify.py) only with $b<R$. Its six-dimensional kernel when $c>R$ still obeys the required convexity at the larger $H$. In the notation of [§4 there](../a02/README.md), $S\ge\sum_{i=1}^4(R-s_i)/(H-s_i)>2$ and $\dot S\ge-7/4$, so $S^2-S+\dot S>0$. Its 20 Jensen intervals and degree-two truncation are unchanged.

For $n=5$ or $c\le R$ [moments.py](moments.py) speeds up [the Catalan lower bound](../../flags/feedback.md). In that recurrence multiply the reciprocal-deficit increments by $(q-R)/4$ and floor to multiples of $1/D$ for $D=10^{14}$. This only decreases terms since all coefficients are nonnegative. Put $L=\operatorname{lcm}(1,\ldots,28+n)$. The order $k$ moment accumulator at step $j$ is stored with integer scaling $L^{n-j}D^k$. Each new denominator divides $L$. The checker retains orders zero through fourteen.

### Short vertices

On an interval $[x,y]$ of final squared radii let $P=p+C(x,y)$. If $P\le0$, no work is needed. Otherwise the checker uses the following conditional argument. Under volume weights the probability of omitting site $i$ to reach the penultimate facet is $s=\lambda_i$. By [§1 of the previous centroid proof](../a02/README.md), for $t_y=1-y/2$,
$$
 t_y\le s\le(1-(n-1)t_y)/2,\qquad
 z(s):=\max\{c_0,x(1-s^2/(1-s)^2)\}\le c\le h:=4-4/y.
$$
Conditional on this omission, the facet itself has the volume distribution of its own circumcentric subdivision. Use [the successive omission bound](../a05/transfers.md). In dimension $m\ge3$ with squared radius $v$, it gives mean excess squared radius of the next facet at least $T_m(v)=L_m(v)(v-a_m)$, where the coefficient simplifies to
$$
 L_m(v)=(m+1)(2/v-1)(1-\sqrt{1-a_{m-1}/v}).
$$
Indeed with $r=\sqrt{1-a_{m-1}/v}$ we have $(m-1)(r+2/v-1)=(1-r)(1+mr)$. The coefficient decreases. Also $T_m$ is concave on $[a_m,2]$. To see this, write $T_m$ as a positive constant times $(2-v)(s-1/m^2)(1-\sqrt{s})$ with $s=1-a_{m-1}/v$. On $[1/m^2,1/m]$ the last two factors form an increasing concave product as a function of $s$ by direct differentiation. The substitution for $s$ is increasing concave, and the remaining factor is nonnegative affine decreasing. The code rounds each square root up to multiples of $10^{-10}$.

Write $B_1=b_0+\min\{T_{n-1}(z(r)),T_{n-1}(h)\}$ for an omission weight interval $[l,r]$. The mean of $b$ conditional on the omitted $i$ is at least $B_1$, using concavity and $z(r)\le c\le h$. Let $J(y)$ be the extra coefficient proved in [the fourth radius lemma](fourth.md). The verifier finds for each final squared radius interval a single $L\ge0$ and a partition of the omission weight range. On each part $[l,r]$ it proves
$$
 (1+J(y)(B_1-b_0)) f(B_1,z(r),x)
 \ge P+L\left(\frac1{(n+1)l}-1\right).
$$
The left side lower bounds the actual mean on the facet by the fourth radius lemma, and replacing $l$ by $s$ on the right preserves the inequality. Multiplying by $s$ and summing over the $n+1$ omissions cancels the last term. Thus actual exterior covers the assignment at each short vertex in aggregate. The checker rounds comparison arguments down to a grid of spacing $10^{-9}$, keeping $c\ge c_0$, and floors the exterior lower estimate at precision $10^{-15}$. The subdivision heuristic is immaterial since every accepted interval passes the displayed inequality on every part.

### Long incidences

All long flags have exterior at least $f(b_0,c_0,H)>p$. At a transition the short endpoint guarantees an orthogonal edge pivot on the edge, so $w\ge\sqrt{(c-b)(H-c)}$ on the long side. We have $c_0\le c\le4-4/H$ and $b_0\le b\le4-4/c$. The checker covers these parameters by rectangles $[i,j]\times[l,r]$, reducing $j$ by the bound at $r$ and increasing $l$ to at least $4/(4-i)$. It takes
$$
 w^2\ge\max\{l-j,r-4+4/r\}(H-r)
$$
by monotonicity of $c-4+4/c$. It checks $w(f(b,c,H)-p)\ge2M(F)\gamma$ by squaring, using $f(\min(i,R-10^{-4}),l,H)$ as a lower bound and $F\le(n-1)^2(j-b_0)$.

The verifier can also use the following second lower bound. Put $W=i+(l-i)/2+(H-l)/6$. For $W>R$ let $p_s=(W-R)/(W-s)$ for $s=a_0,\ldots,a_{n-3}$. Then
$$
 f(b,c,H)\ge \frac{n(n-1)}{2^{n-1}}\prod_s p_s\left(1-\frac1{n-1}\sum_s p_s\right).
$$
Indeed apply Jensen to the convex kernel in [§3 of the three-radius proof](../../flags/README.md). The averages of the two squared tail ratios on the normalized triangle are $1/2,1/6$ and the resulting mean argument is at least $W$. In the kernel keep the $n-2$ factors $p_s$, replace the inverse square roots by one, and use $\sqrt{1-Z_{n-2}}\ge1-Z_{n-2}$. Each simplex coordinate has mean $1/(n-1)$. The normalization is $n!/(2\cdot 2^{n-2}\cdot (n-2)!)$.

Finally sum exterior volumes over the period as in [§4 of the three-radius proof](../../flags/README.md). Multiply the respective cropped-cell bounds $0.504437299023206166$ and $0.400340550250618$ by $1-p$. Both products are strictly below the displayed endpoints.
