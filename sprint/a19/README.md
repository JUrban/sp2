# A dihedral angle sum for arbitrary sphere packings

The following upper bounds use the same pointwise cropped-cell estimates of Li as [the earlier proof](../../flags/README.md). Those estimates remain external inputs. The bounds apply to the supremum of occupied volume fractions for congruent balls, without assumptions on contacts or layers.

| Dimension | Guaranteed exterior fraction $p$ | Strict density upper bound |
|---|---|---|
| 5 | $8\cdot10^{-6}$ | 0.504433263524814 |
| 6 | $8\cdot10^{-5}$ | 0.400308523006598 |

Run `venv/bin/python sprint/a19/certify.py` from the project root with assertions enabled and python-flint installed. [The log](replay.log) shows the exact rational products before final rounding. A replay took about one minute on one core. Optional [regression checks](checks.py) use direct monomial integration, compare two Catalan moment implementations and test the geometric inequalities on rational metrics, including equality cases. Run `venv/bin/python sprint/a19/checks.py` for [those results](checks.log).

The proof uses two sums of the same flag volumes. Around a Voronoi two-face, the total turn of $2\pi$ forces a minimum contribution. At a Voronoi vertex the dihedral angles of a single Delaunay simplex control the corresponding cost. A weighted graph on the sites then bounds that cost using the edge lengths and barycentric coordinates. Section 4 compares the cost with the volume outside the crop, conditioning on the omitted site before evaluating the integral.

Use the reduction to saturated periodic packings of unit balls and the flag partition in [§1 of the three-radius proof](../../flags/README.md). The last three squared pivot radii are $b,c,q$ and $a_j=2j/(j+1)$. Write $(d_0,b_0,c_0,a)=(a_{n-3},a_{n-2},a_{n-1},a_n)$. Let $f(b,c,q)$ be the comparison exterior fraction of [§3 there](../../flags/README.md), at squared crop radius $R$. Give flags their volume weights. Call a vertex short if $q<H$. Use the following parameters.

| $n$ | $R$ | $H$ | $K$ | $e$ | $\mu$ | $\nu$ | $J$ | $P_L$ |
|---|---|---|---|---|---|---|---|---|
|5|1.69|1.840|5.26|0.0061|$6.8\cdot10^{-6}$|$11.3\cdot10^{-6}$|1.840|0|
|6|1.67|1.8908|3.79|0.0044|$55\cdot10^{-6}$|$14.44\cdot10^{-6}$|1.940|$212\cdot10^{-6}$|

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

### Sharpness of the local turn bound

For every $n\ge3$ and every $a\le q<2$, equality $z=Z(q)$ is realizable at a two-face of a saturated periodic packing. In particular the $72^\circ$ threshold above is sharp as a condition on an individual corner. It equals
$$
 2-\frac{2(5-2\sqrt5)}{n-1}.
$$

In fact equality $z=Z(q)$ holds precisely when the hinge is regular with side two, the two extra sites are at distance two, no hinge site has distance greater than two from both extras, and the two facets opposite the extras have equal circumradii. Indeed the three required equalities are $b=b_0$, $B_{ij}=0$ and $h_i=h_j$. The first is equivalent to the regular hinge by the centroid identity. By the Neumann series the second says there is no path between $i$ and $j$ in the graph of positive excesses. With no excesses inside the hinge, this forbids their own edge and any common neighbour in that graph. The last equality compares the two squared facet radii $q-h_i^2$ and $q-h_j^2$.

For an explicit realization, choose two different hinge indices $k,l$. Give just the two disjoint edges $ik,jl$ excess $d\in[0,4)$, with every other excess zero. Then $A$ is positive definite with two nontrivial $2\times 2$ blocks when $d>0$. Set
$$
 t=(\mathbf1^T B\mathbf1)^{-1}
   =\left(n-3+\frac4{1-d/4}\right)^{-1},\qquad
 \lambda=tB\mathbf1.
$$
The matrix $2(A-t\mathbf1\mathbf1^T)$ is positive semidefinite of rank $n$ by conjugation by $A^{-1/2}$. Its diagonal entries equal $q=2-2t$, and a Gram realization gives a simplex with the prescribed distances and positive circumcentre weights $\lambda$. As $d$ increases, $q$ covers the required range. The hinge is regular, $B_{ij}=0$, and $h_i=h_j$ by symmetry. These are precisely the equalities needed in the cosine calculation.

Repeat the finite configuration with a sufficiently large cubic period and saturate the torus. Every additional site at distance at least two from all simplex sites has squared distance at least $4-q>q$ from the origin, by averaging squared distances with weights $\lambda$. Thus the simplex and turn at that Voronoi vertex persist.

## 2. A charge on polygon corners

For a fixed prefix ending at a two-face the remaining flag weights are proportional to doubled incidence triangle areas $w$. In any polygon with a short corner, the hinge is the fixed simplex dual to the two-face. Write $F$ for the sum of squared edge excesses in that hinge. Set $\eta=\nu$ in dimension five and $\eta=-\mu/8$ in dimension six. Define
$$
 M=M(F)=\mu+\nu F,\qquad N=N(F)=(K-1)(\mu+\eta F),\qquad
 \psi_F(\theta)=\max\{M(\theta-\pi/2),\ N(2\pi/5-\theta)\}.
$$
Both multipliers are positive since $F\le(n-1)^2(b-b_0)<(n-1)^2(H-b_0)$ by the centroid identity. They are constant across each polygon, and $N/M\le K-1$. The sum of $\psi_F$ over the corners of a convex polygon is nonnegative. For at most four corners sum the first branch, using that the turns total $2\pi$. For at least five sum the second.

At a short corner assign to both flags there the fraction
$$
 p+\psi_F(\theta)/(w_1+w_2).
$$
The two incidence triangles have positive areas since the pivots are orthogonal and internal.

For a mixed polygon write $Z_b=(H-b)/(4-H-b)$ and
$$
 \delta(F,b)=\min\left(\frac{MN}{4N+5M},\frac{M\arcsin Z_b}{\pi/2-\arcsin Z_b}\right).
$$
At every short corner $\psi_F(\theta)\ge-\delta(F,b)\theta$. Indeed $-\psi_F(\theta)/\theta$ attains its maximum at the intersection of the two branches. Also $\pi/2-\theta\le\arcsin Z_b$ by §1. At a long vertex assign $p$ to its incident flags except as follows. At each transition from a short to a long vertex or conversely, the incidence on the long side receives
$$
 p+\delta(F,b)(\pi-\beta)/w,
$$
where $\beta$ is its triangle angle at the two-face pivot. A transition edge has an internal pivot by the short endpoint. In a polygon containing short corners, all incidence angles at the two-face pivot total $2\pi$, and the two angles at a short corner total its turn by orthogonality. Therefore the sum of short turns is at most $2\pi$ minus the sum of long transition angles. There are at least two transitions in a mixed polygon, so their assignments cover the losses. A polygon with only short vertices uses the angle sum above, and one with only long vertices contributes exactly $p$ on average. This proves an overall mean of at least $p$ for the assigned fractions.

At a short vertex the flags constitute the circumcentric subdivision of $S$ across all incident cells. For the hinge $F_{ij}$ omitting $i,j$ their total volume for that pair is
$$
 |F_{ij}|(w_1+w_2)/(n(n-1)).
$$
Indeed the flags up to the hinge subdivide it, and the final two pivots add the two orthogonal heights whose product is $w$. The two extra sites' projections transverse to the hinge have area determinant $1/(g_i g_j\sin\theta)$ since their dual basis consists of the two barycentric gradients. Thus
$$
 |S|=|F_{ij}|/(n(n-1)g_i g_j\sin\theta).
$$
So the assigned mean at this vertex equals $p+\sum_{i<j}g_i g_j\sin\theta\,\psi_F(\theta)$.

## 3. Bounding the assigned mean

Put $k=309/1000<\cos(2\pi/5)$ and $\gamma=(K-1)\pi/(10K)$. Then
$$
 \sin\theta\,\psi_F(\theta)
 \le M(-z+e)+\big((M+N)z-Me-Nk\big)_+ .
$$
On the second branch $\theta<\pi/2$. Integrating sine between $\theta$ and $2\pi/5$ gives $\sin\theta(2\pi/5-\theta)\le z-\cos(2\pi/5)$ in either order. On the first branch $z\le\sin\gamma\le\gamma$ since $N/M\le K-1$. The function $z-\sqrt{1-z^2}\arcsin z$ vanishes at zero and has derivative $z\arcsin z/\sqrt{1-z^2}\ge0$. On $[0,\gamma]$ the derivative is at most $z^2/(1-\gamma^2)$, so the function is at most $\gamma^3/(3(1-\gamma^2))<e$ by the checker, using $\pi<22/7$.

Write $D_g=\sum g_i^2$. The gradients sum to zero, hence $\sum_{i<j}g_i g_j z=D_g/2$. Also $\sum_{i<j}g_i g_j\le nD_g/2$, and $D_g\ge n^2/((n+1)q)$ by Cauchy applied to $\operatorname{tr}(YG^T)=n$. Thus the contribution from $\mu(-z+e)$ is at most $-\mu(1-ne)D_g/2$.

### The terms proportional to hinge excess

Fix a squared radius interval $x\le q\le y$. Write $h=n-1$, $t_y=1-y/2$, $t_x=1-x/2$, $s_0=1/(n+1)$ and $u=(1-h t_y)/2$. Every barycentric weight belongs to $[t_y,u]$ by [§1 of the centroid proof](../a02/README.md). For each edge $k,l$, the pairs $i,j$ whose hinge contains it are the pairs avoiding both $k,l$. Write $I$ for the remaining $h$ indices, $d=D_{kl}$ and $m=\lambda_k+\lambda_l$. Then
$$
 2\sum_{\substack{i,j\in I\\i<j}}g_i g_j(z-e)
 \ge (1-(h-1)e)\sum_{i\in I}g_i^2
       -\left|\sum_{i\in I}G_i\right|^2
$$
where $G_i$ denotes the $i$th gradient. Since $G_i\cdot y_i=1-\lambda_i$, the sum of squares is at least $(h-1+m)^2/(hy)$.

For the other term, put $X=t\operatorname{diag}(1/\lambda_i)$ and $C=A-X$. The matrix $C$ becomes a graph Laplacian upon conjugating by $\operatorname{diag}(\lambda_i)$. Its edge weights after that conjugation are $w'_{ij}=\lambda_i\lambda_jD_{ij}/4$, with degrees $\lambda_i(\lambda_i-t)$ by §1. Indeed
$$
 f^TC f=\sum_{i<j} w'_{ij}(f_i/\lambda_i-f_j/\lambda_j)^2
 \le 2\sum_i(\lambda_i-t)f_i^2/\lambda_i
 \le \frac{2(u-t)}{t}f^TXf
$$
for any real vector $f$. Thus the eigenvalues $s$ of $X^{-1/2}CX^{-1/2}$ are nonnegative and satisfy $1/(1+s)\le1-ts/(2u-t)$. It follows that
$$
 B=(X+C)^{-1}\preceq X^{-1}-\frac{t}{2u-t}X^{-1}CX^{-1}.
$$
Testing the formula for $G^TG$ from §1 on the indicator of $I$ now gives
$$
 \left|\sum_{i\in I}G_i\right|^2
 \le \frac{m(1-m)}{2t}-\frac{W}{2t(2u-t)},
$$
where $W$ is the sum of $w'_{ij}$ over edges crossing from $I$ to $\{k,l\}$. This is the degree sum at $k,l$ less $2w'_{kl}$. Thus $W\ge m\big(m(4-d)/8-t\big)_+$ using $\lambda_k\lambda_l\le m^2/4$ and the sum of the squares at least $m^2/2$.

Put $a_*= (1-(h-1)e)/(hy)$, $b_*=1/(2-y)$ and $\kappa=1/(2t_x(2u-t_y))$. We obtain
$$
 2\sum_{\substack{i,j\in I\\ i<j}}g_i g_j(z-e)\ge L(m,d):=
 a_*(h-1+m)^2-b_*m(1-m)+\kappa m\big(m(4-d)/8-t_x\big)_+ .
$$
Consequently the contribution of edge $k,l$ from the $\nu F(-z+e)$ terms is at most $-\nu d L(m,d)/2$.

### The positive part

At each pair $b\ge b_0+F/h^2$. Set $r=h^2(y-b_0)$ and $v=2(2-y)h^2$. By §1, if $z>0$ then $1/z\ge1+v/(r-F)$. Therefore
$$
 g_i g_j\big((M+N)z-Me-Nk\big)_+
 \le (g_i g_j z)_+\,\Phi(F)_+,
$$
$$
 \Phi(F)=(1-e)M+(1-k)N-\frac{v(eM+kN)}{r-F}
 =U_0+U_1F-\frac{V_0+V_1 F}{r-F}.
$$
Here $0\le F<r$ and the displayed identity defines $U_0,U_1,V_0,V_1$. Since $V_0+V_1r>0$, the function is concave. Let $P_*$ bound $\Phi(F)_+$ throughout. The checker uses $P_*=\Phi(0)_+$ if $\Phi'(0)\le0$. Otherwise elementary maximization gives
$$
 P_*=\left(U_0+U_1r+V_1-2\sqrt{U_1(V_0+V_1r)}\right)_+.
$$
The verifier rounds square roots down to a grid of spacing $10^{-16}$ unless otherwise specified.

### A discount for hinges containing long edges

The following step links the previous two estimates. For an edge $k,l$ we have $0\le d\le d_{\max}=4(1-t_y/u)$. Indeed for the smaller endpoint weight, say $\lambda_k$, we have $\lambda_k-t\ge d\lambda_l/4\ge d\lambda_k/4$. The checker divides $[0,d_{\max}]$ into 144 equal intervals $[d_*,d^*]$, verifying $d_{\max}<\min(4,r)$.

Within this interval the sum of degrees at the endpoints minus the sum of the other degrees is at most $2w'_{kl}\le m^2d^*/8$. On the other hand the endpoint sum is at least $m^2/2-tm$, and the other sum is at most $(t+2u-m)(2u-m)$ since $\sum_{i\in I}(\lambda_i-t)\le 2u-m$. Therefore
$$
 (4+d^*)m^2-32u m+16u(t_x+2u)\ge0.
$$
This quadratic is decreasing up to $2u$, so use
$$
 2t_y\le m\le\min\left(2u,
 \frac{16u-4\sqrt{(16u^2-(4+d^*)u(t_x+2u))_+}}{4+d^*}\right).
$$

Compute a lower bound $R_*$ on $L(m,d)/m$ over this interval by replacing $d$ by $d^*$, and splitting at $m=8t_x/(4-d^*)$ if internal. On each part the function is of the form $a'm+b'+c'/m$, with $a',c'>0$. Use the appropriate endpoint or $2\sqrt{a'c'}+b'$ when the minimizer is inside.

Write $E_1=(n+1)^2(y-a)$, an upper bound on the total excess by the centroid identity. We can also bound the excess $F$ of any hinge containing this edge. Put $B_*=4-4/(4-4/y)$, so $b\le B_*$. In coordinates centred at the hinge circumcentre let $S$ sum its site vectors and $P$ sum the two endpoint vectors. Their squared lengths are
$$
 |S|^2=h^2(b-b_0)-F,\qquad |P|^2=4b-4-d.
$$
Expanding the scalar products gives $S\cdot P\le 2h(b-b_0)-d$ because each endpoint has incident excess at least $d$ within the hinge. Cauchy therefore gives
$$
 F\le F_1:= h^2(B_*-b_0)-
 \frac{(d_*-2h(B_*-b_0))_+^2}{4B_*-4-d_*}.
$$
We use this estimate only after checking positivity of the denominator. When $d_*>0$ and $\Phi'(d_*)<0$ we may give this edge the nonnegative coefficient
$$
 w_{kl}=\min\left(\frac{P_*}{\min(E_1,F_1)},\frac{P_*-\Phi(d_*)}{d_*},-\Phi'(d_*)\right).
$$
Otherwise use zero. We can always use zero, and do so whenever $P_*=0$ or $R_*$ is nonpositive. For any hinge containing this edge,
$$
 \Phi(F)_+\le P_*-w_{kl} F .
$$
Indeed $d_*\le D_{kl}\le F\le\min(E_1,F_1)$, so apply the upper tangent at $d_*$ and nonnegativity of the right side. Average these inequalities over edges of the hinge with weights $D_{kl}/F$ when $F>0$. This proves
$$
 \Phi(F)_+\le P_*-\sum_{k<l\text{ in hinge}} w_{kl} D_{kl},
$$
also valid at $F=0$.

For each edge $k,l$, the sum of $(g_i g_j z)_+$ over pairs whose hinge contains it is at least $L(m,d)/2$, by the estimate for $I$. Adding the terms from $\nu F(-z+e)$, the resulting contribution for the edge is at most $-d(\nu+w_{kl})L(m,d)/2$. Let $T_*$ be the least of the values $(\nu+w_{kl})R_*$ over the 144 intervals. Summing the equations $D\lambda=4(\lambda-t\mathbf1)$ gives
$$
 \sum_{k<l} D_{kl}(\lambda_k+\lambda_l)=4(1-(n+1)t).
$$
Thus the combined contribution is at most
$$
 C_E=-2\min_{t'\in\{t_x,t_y\}}T_*(1-(n+1)t').
$$

### Controlling the positive cosine sum

For each $j$ the nonnegative ratios $B_{ij}/\lambda_i$ attain their maximum at $i=j$. Indeed, off the diagonal $B_{ij}=\sum_k D_{ik}B_{kj}/4$ so each ratio there is at most $(1-t/\lambda_i)$ times the maximum. Thus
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
 C(x,y)=C_E
 +P_*(1-\rho)ns_0/(4t_y)
 +\tfrac12\max_{D\in\{D_-,D_+\}}(P_*\rho-\mu(1-ne))D.
$$

### Constant multiplier version

For clarity, the unweighted specialization used in [Astra 05's seven-dimensional proof](../a05/dihedral.md) also follows immediately from §1 and the beginning of §3. For $\nu=\eta=0$ put $z_0=((K-1)k+e)/K$ and bound $(g_i g_j z)_+\le\lambda_i\lambda_j/(2t)$ without subtracting any off-diagonal entries. Using $\sum_{i<j}\lambda_i\lambda_j\le n/(2(n+1))$ gives at each short vertex the upper mean
$$
 p+\mu C_*(q),\qquad C_*(q)=\frac1{2(n+1)}
 \left(-\frac{(1-ne)n^2}q+\frac{Kn}{2-q}(1-z_0/Z(q))_+\right).
$$
This holds in every dimension $n\ge3$ whenever $K>1$, $e\ge\gamma^3/(3(1-\gamma^2))$ and $ne<1$.

## 4. Checking the exterior contributions

The comparison fraction is nondecreasing in each argument, and jointly convex up to $J$ by §3 of the [three-radius proof](../../flags/README.md). Its derivative argument only needs $s(J)>1$ and $s(J)(s(J)-1)>3(n-2)/8$ for positive first and second derivatives. We check these directly, relaxing the earlier sufficient threshold of two on $s(J)$. The verifier uses the following two lower evaluators only when $b<R$.

### Integer moment calculations

For $c>R$ we generalize [the five-variable kernel method](../a02/README.md#4-checking-the-exterior-integral) to both dimensions. Set $m=n-1$ and $(s_1,\ldots,s_m)=(a_0,\ldots,a_{n-3},b)$. Write $W=c+(q-c)t^2$, $p_j=(W-R)/(W-s_j)$, $Z_i=\sum_{j\le i}p_j v_j$. With $v$ uniform in the unit $m$-simplex, the ordered tail substitution in that proof gives
$$
 f(b,c,q)=\int_0^1 \frac{n}{2^m}\left(\prod_{j=1}^m p_j\right)
 \mathbb E\prod_{i=1}^{m-1}(1-Z_i)^{-1/2}\,dt .
$$
Before truncation the kernel is convex in $W$. Its integrand with the factors $\prod p_j$ has logarithmic derivative with respect to $W-R$ bounded below by $\sum_{j<m}(R-s_j)/(J-s_j)>2$, as checked. The derivative of that logarithmic derivative with respect to $\log(W-R)$ is at least $-m/4-(m-1)/8\ge-7/4$ by the same calculation as in the earlier kernel proof. These bounds imply a positive second derivative. Use Jensen on 20 equal subintervals of $t$, evaluating at the mean $W$ there.

The [integer evaluator](moments.py) separates $p_m$ since it occurs only as a prefactor. For the other $p_j$ it floors $W$ on a $10^{-6}$ grid, using zero if that gives at most $R$. Floor each resulting ratio to an integer $b_j$ divided by $D=10^{10}$. All these roundings decrease the nonnegative series for the kernel. Keep the product of inverse square roots through degree six. We use [the exponential moment recurrence](../a05/four.md). Replace simplex variables by independent unit mean exponentials, and let $P_k$ be the degree $k$ homogeneous term of the product so far, with $p_j=b_j/D$. Store
$$
 A_{k,l}=\mathbb E[(4D)^k P_k (D Z_i)^l],\qquad k+l\le6.
$$
Starting with $A_{0,0}=1$ and other entries zero, append each exponential by updating $A_{k,l}\gets A_{k,l}+l b_i A_{k,l-1}$ in increasing $l$. This follows by binomial expansion and exponential moments $j!$. To multiply by the next inverse square root, in decreasing $k$ add $\sum_{j=1}^k {2j\choose j} A_{k-j,l+j}$ to $A_{k,l}$ by the binomial series. Conversion from exponential expectation to simplex integral at degree $k$ divides by $(m+k)!$. The stored lower value before $p_m$ is thus
$$
 \frac{n!}{2^m}\left(\prod_{j<m}(b_j/D)\right)
 \sum_{k=0}^6\frac{A_{k,0}}{(4D)^k(m+k)!}.
$$
Floor this value and its product with the exact last ratio separately to multiples of $10^{-17}$ before averaging.

For $c\le R$ [moments.py](moments.py) speeds up [the Catalan lower bound](../../flags/feedback.md). In that recurrence multiply the reciprocal-deficit increments by $(q-R)/4$ and floor to multiples of $1/D$ for $D=10^{14}$. This only decreases terms since all coefficients are nonnegative. Put $L=\operatorname{lcm}(1,\ldots,28+n)$. The order $k$ moment accumulator at step $j$ is stored with integer scaling $L^{n-j}D^k$. Each new denominator divides $L$. The checker retains orders zero through fourteen.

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

Write $B_1=b_0+\min\{T_{n-1}(z(r)),T_{n-1}(h)\}$ for an omission weight interval $[l,r]$. The mean of $b$ conditional on the omitted $i$ is at least $B_1$, using concavity and $z(r)\le c\le h$. Let $J_4(y)$ be the extra coefficient proved in [the fourth radius lemma](fourth.md). The verifier finds for each final squared radius interval a single $L\ge0$ and a partition of the omission weight range. On each part $[l,r]$ it proves
$$
 (1+J_4(y)(B_1-b_0)) f(B_1,z(r),x)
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
The first bound uses monotonicity of $c-4+4/c$. The checker also uses $\beta\ge1.57-v+v^3/3-v^5/5$ for $v\ge\sqrt{(r-i)/(Q-r)}$, by the upper polynomial bound on $\arctan v$ and the complementary angle. To upper bound $\delta(F,b)$ use $Z_i/\sqrt{1-Z_i^2}\ge\arcsin Z_b$, where $Z_i=(H-i)/(4-H-i)$, and $1.57<\pi/2$. We use $\pi<22/7$ in the price and $F\le(n-1)^2(j-b_0)$. To bound $MN/(4N+5M)$ on $0\le F\le F_*=(n-1)^2(j-b_0)$, use its endpoint value at $F_*$ whenever its derivative there is nonnegative. The function is concave as a function of $F$. Indeed for every $s\ge0$ it satisfies
$$
 \frac{MN}{4N+5M}\le \frac{4s^2 M+5N}{(4s+5)^2},
$$
with equality at $s=N/M$ by completing the square. If the derivative at $F_*$ is negative then $\eta<0$. Use the affine upper bound with $s=\sqrt{-5(K-1)\eta/(4\nu)}$ rounded down. Its slope is nonpositive, so evaluate it at zero. For the other branch bounding $\delta(F,b)$ replace $M$ by $M(F_*)$.

All these root evaluations are rounded down at spacing $10^{-16}$, taking reciprocals for upper bounds. The checker verifies
$$
 w(f(b,c,Q)-p')\ge \delta(F,b)(\pi-\beta)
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

Finally sum exterior volumes over the period as in [§4 of the three-radius proof](../../flags/README.md). Multiply the respective cropped-cell bounds $0.504437299023206166$ and $0.400340550250618$ by $1-p$. The exact products are
$$
 0.504433263524813980350672,\qquad 0.40030852300659795056,
$$
strictly below the displayed endpoints. The argument bounds arbitrary packings and does not determine the optimal densities.
