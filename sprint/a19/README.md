# A dihedral angle sum for arbitrary sphere packings

The following upper bounds use the same pointwise cropped-cell estimates of Li as [the earlier proof](../../flags/README.md). Those estimates remain external inputs. The bounds apply to the supremum of occupied volume fractions for congruent balls, without assumptions on contacts or layers.

| Dimension | Guaranteed exterior fraction $p$ | Strict density upper bound |
|---|---|---|
| 5 | $3.7\cdot10^{-6}$ | 0.504435432605200 |
| 6 | $5.95\cdot10^{-5}$ | 0.400316729987879 |

Run `venv/bin/python sprint/a19/certify.py` from the project root with assertions enabled. [The log](replay.log) shows the exact rational products before final rounding.

Use the reduction to saturated periodic packings of unit balls and the flag partition in [§1 of the three-radius proof](../../flags/README.md). The last three squared pivot radii are $b,c,q$ and $a_j=2j/(j+1)$. Write $(d_0,b_0,c_0,a)=(a_{n-3},a_{n-2},a_{n-1},a_n)$. Let $f(b,c,q)$ be the comparison exterior fraction of [§3 there](../../flags/README.md), at squared crop radius $R$. Give flags their volume weights. Call a vertex short if $q<H$. Use the following parameters.

| $n$ | $R$ | $H$ | $K$ | $e$ | $\mu$ | $\nu$ | $J$ | $P_L$ |
|---|---|---|---|---|---|---|---|---|
|5|1.69|1.820|6|0.0065|$3.3\cdot10^{-6}$|$6.25\cdot10^{-6}$|1.820|0|
|6|1.67|1.890|4.5|0.0053|$4.3\cdot10^{-5}$|$5.8\cdot10^{-6}$|1.940|$1.2\cdot10^{-4}$|

Two refinements in §§2–3 use observations of Astra 05 about transition angles and inverse matrix entries. For the conditional volume estimate we use [Astra 05's barycentric chord](../a05/transfers.md).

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
The two incidence triangles have positive areas since the pivots are orthogonal and internal. 
For a mixed polygon we use the following bound. Write $Z_b=(H-b)/(4-H-b)$ and
$$
 \delta(b)=\min\left(\frac{K-1}{4K+1},\frac{\arcsin Z_b}{\pi/2-\arcsin Z_b}\right).
$$
At every short corner $\psi(\theta)\ge-\delta(b)\theta$. Indeed $-\psi(\theta)/\theta$ attains its maximum at the intersection of the two branches. Also $\pi/2-\theta\le\arcsin Z_b$ by §1. At a long vertex assign $p$ to its incident flags except as follows. At each transition from a short to a long vertex or conversely, the incidence on the long side receives
$$
 p+M(F)\delta(b)(\pi-\beta)/w,
$$
where $\beta$ is its triangle angle at the two-face pivot. A transition edge has an internal pivot by the short endpoint. In a polygon containing short corners, all incidence angles at the two-face pivot total $2\pi$, and the two angles at a short corner total its turn by orthogonality. Therefore the sum of short turns is at most $2\pi$ minus the sum of long transition angles. There are at least two transitions in a mixed polygon, so their assignments cover the losses. The all-short and all-long cases were already clear. This proves an overall mean of at least $p$ for the assigned fractions.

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
 \left(U-\frac{V}{r-F}\right)_+(g_i g_j z)_+.
$$
Indeed $F<r$ and for positive excess use $(z-z_0)/z\le1-z_0(4-y-b)/(y-b)$. Let $P_*$ be the maximum on $0\le F<r$ of $M(F)(U-V/(r-F))_+$. The untruncated function is concave. If its derivative at zero is nonpositive then $P_*=\mu(U-V/r)_+$. Otherwise elementary maximization gives
$$
 P_*=U(\mu+\nu r)+\nu V-2\sqrt{\nu UV(\mu+\nu r)}.
$$
The verifier rounds the square root down to a grid of spacing $10^{-16}$.

### Controlling the positive cosine sum

Write $t_y=1-y/2$, $t_x=1-x/2$, $s_0=1/(n+1)$, $u=(1-(n-1)t_y)/2$. The barycentric weights satisfy $t_y\le\lambda_i\le u$ as in [the centroid proof](../a02/README.md). For each $j$ the nonnegative ratios $B_{ij}/\lambda_i$ attain their maximum at $i=j$. Indeed, off the diagonal $B_{ij}=\sum_k D_{ik}B_{kj}/4$ so each ratio there is at most $(1-t/\lambda_i)$ times the maximum. Thus
$$
 B_{ij}\le(\lambda_i-t) B_{jj}/\lambda_j\qquad(i\ne j).
$$
Using $B\mathbf1=\lambda/t$ we have $B_{jj}\le\lambda_j/t-B_{ij}$. Combining in both orders, with $v=\min(\lambda_i,\lambda_j)/t\ge1$, gives
$$
 \frac{t B_{ij}}{\lambda_i\lambda_j}
 \le\frac{1-1/v}{\lambda_i+\lambda_j-t}
 \le \frac{v-1}{t v(2v-1)}
 \le \frac{3-2\sqrt2}{t}.
$$
The last maximum occurs at $v=1+1/\sqrt2$. Put $\rho=\min(1,5.828 t_y)$. Thus $\rho B_{ij}\le\lambda_i\lambda_j/t$. Subtracting $\rho B_{ij}/2$ from $\lambda_i\lambda_j/(2t)$ leaves an upper bound on $(g_i g_j z)_+$. Summing gives
$$
 \sum_{i<j}(g_i g_j z)_+
 \le\rho D_g/2+(1-\rho)ns_0/(4t_y).
$$

For the diagonal, the same ratio bound gives
$$
 B_{ii}=1+\sum_{k\ne i} D_{ik}B_{ki}/4
 \le 1+(1-t_y/u)(1-t_y/\lambda_i)B_{ii}.
$$
Rearranging bounds $B_{ii}$ by $u\lambda_i/(t_y(\lambda_i+u-t_y))$, concave in $\lambda_i$. Jensen and $2D_g=\operatorname{tr} B-\sum_i\lambda_i^2/t$ now give
$$
 D_-=s_0 n^2/y\le D_g\le D_+=\tfrac12\left(\frac u{t_y(s_0+u-t_y)}-\frac{s_0}{t_x}\right).
$$

Combining all terms, the assigned mean at each short vertex is at most $p+C(x,y)$ where **cost** bounds
$$
 C(x,y)=-\frac\nu2\min(LE_0,LE_1)
 +KP_*(1-\rho)ns_0/(4t_y)
 +\tfrac12\max_{D\in\{D_-,D_+\}}(KP_*\rho-\mu(1-ne))D.
$$

### Constant multiplier version

For clarity, the unweighted specialization used in [Astra 05's seven-dimensional proof](../a05/dihedral.md) also follows immediately from §1 and the beginning of §3. For $\nu=0$, bound $(g_i g_j z)_+\le\lambda_i\lambda_j/(2t)$ without subtracting any off-diagonal entries. Using $\sum_{i<j}\lambda_i\lambda_j\le n/(2(n+1))$ gives at each short vertex the upper mean
$$
 p+\mu C_*(q),\qquad C_*(q)=\frac1{2(n+1)}
 \left(-\frac{(1-ne)n^2}q+\frac{Kn}{2-q}(1-z_0/Z(q))_+\right).
$$
This holds in every dimension $n\ge3$ whenever $K>1$, $e\ge\gamma^3/(3(1-\gamma^2))$ and $ne<1$.

## 4. Checking the exterior contributions

The comparison fraction is nondecreasing in each argument, and jointly convex up to $J$ by the [three-radius proof](../../flags/README.md) and **minimum_slope**. We use [the earlier lower evaluator](../a02/certify.py) only with $b<R$. Its six-dimensional kernel when $c>R$ still obeys the required convexity up to $J$. In the notation of [§4 there](../a02/README.md), $S\ge\sum_{i=1}^4(R-s_i)/(J-s_i)>2$ and $\dot S\ge-7/4$, so $S^2-S+\dot S>0$. Its 20 Jensen intervals and degree-two truncation are unchanged.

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

Set $z_*=4-4/H$. For $q\ge J$ we check that each flag covers its own assignment. For $H\le q<J$ we use the same cancellation as at short vertices. At a flag with first omission weight $s$ require actual exterior at least the assigned fraction plus $P_L(s_0/s-1)$. This correction averages to zero at the vertex. If $c>z_*$ no transition is possible since the short endpoint would imply $c\le z_*$. Then $f(b_0,z_*,H)\ge p+P_L(s_0/(1-J/2)-1)$ suffices. For $q\ge J$ flags outside transitions the checker uses $f(b_0,c_0,J)>p$.

At a transition $c_0\le c\le z_*$ and $b_0\le b\le4-4/c$. The same bounds hold for every flag with $H\le q<J$ and $c\le z_*$. Cover these parameters by rectangles $[i,j]\times[l,r]$, reducing $j$ by the bound at $r$ and increasing $l$ to at least $4/(4-i)$. For $H\le q<J$ set $Q=H$ and $P=P_L$. For $q\ge J$ set $Q=J$ and $P=0$. In the first case $c\ge q(1-s^2/(1-s)^2)$ gives
$$
 s_0/s-1\le s_0(1+1/\sqrt{(Q-r)/Q})-1.
$$
Thus the common required fraction before the extra transition term is at most
$$
 p'=p+P\left[s_0(1+1/\sqrt{(Q-r)/Q})-1\right].
$$
The tests with $P=0$ suffice for both ranges if $P_L=0$ and $J=H$.

At each transition the edge pivot is orthogonal and internal by the short endpoint. Thus
$$
 w^2\ge\max\{l-j,r-4+4/r\}(Q-r),
 \qquad \sin\beta\ge\sqrt{(Q-r)/(Q-i)}.
$$
The first bound uses monotonicity of $c-4+4/c$. The checker also uses $\beta\ge1.57-v+v^3/3-v^5/5$ for $v\ge\sqrt{(r-i)/(Q-r)}$, by the upper polynomial bound on $\arctan v$ and the complementary angle. To upper bound $\delta(b)$ use $Z_i/\sqrt{1-Z_i^2}\ge\arcsin Z_b$ and $1.57<\pi/2$. We use $\pi<22/7$ in the price and $F\le(n-1)^2(j-b_0)$. All these root evaluations are rounded down at spacing $10^{-16}$, taking reciprocals for upper bounds. The checker verifies
$$
 w(f(b,c,Q)-p')\ge M(F)\delta(b)(\pi-\beta)
$$
by squaring with positive left side. Hence the same test covers non-transition flags when needed.

### Two ways to bound the long exterior

The first bound is $f(\min(i,R-10^{-4}),l,Q)$. For the second, apply Jensen to the [convex kernel](../../flags/README.md) with $m=n-2$ and the three final arguments $i,l,Q$. On the normalized triangle $0\le u\le t\le1$, $t^2$ and $u/t$ are independent uniform on $[0,1]$. Divide the first coordinate $t^2$ into twelve equal intervals and evaluate at the conditional mean
$$
 W=i+(l-i+(Q-l)/3)(2k+1)/24,\qquad 0\le k<12.
$$
Use zero at $W\le R$. Otherwise put $p_j=(W-R)/(W-a_{j-1})$, $1\le j\le m$, and $Z_i=\sum_{j\le i}p_j v_j$ with $v$ uniform in the unit $m$-simplex. Replace the inverse square roots in the kernel by the degree-one truncation $1+\sum_{i<m} Z_i/2$ of their product. Bound $\sqrt{1-Z_m}$ below by $1-A Z_m$ with $A=1/(1+\sqrt{1-p_m})$ from the chord, rounding the root down. Both factors are nonnegative. Put
$$
 B=\sum p_j,\qquad C=\sum (m-j)p_j,\qquad D=\sum (m-j)p_j^2.
$$
By the first and second simplex moments the product's mean is
$$
 1+\frac{C/2-AB}{m+1}-\frac{A(BC+D)}{2(m+1)(m+2)}.
$$
Multiply by $\prod p_j$, round down to the $10^{-15}$ grid, average over the twelve intervals and multiply by $n!/(2\cdot2^m m!)$.

Finally sum exterior volumes over the period as in [§4 of the three-radius proof](../../flags/README.md). Multiply the respective cropped-cell bounds $0.504437299023206166$ and $0.400340550250618$ by $1-p$. Both products are strictly below the displayed endpoints.
