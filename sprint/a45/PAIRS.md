# Pair charges

Work in the millionths used in [the main proof](README.md). Write $N,M,F$ for the three distance classes and $u$ for the cosine at a corner of a triangle of centers. For consecutive side lengths $d,e$, the opposite length $t'$ satisfies
$u=\alpha(d,e,t')=(d^2+e^2-(t')^2)/(2de)$.
When $d,e<2R$, that corner's available charge is $-10^6 P(d,e,u)$. Absent corners contribute zero. By Li's pair inequality each available charge is nonnegative.

## Grouping the three corners

For a near-near pair define the extra charge
$$
 W_*(u)=
 \begin{cases}
 0&u<0.20,\\
 0.6&0.20\le u<0.25,\\
 0.9&0.25\le u<0.26,\\
 2&0.26\le u<0.30,\\
 10&0.30\le u<0.48,\\
 700(0.5-u)_+&0.48\le u\le0.51 .
 \end{cases}
$$
The [verifier](pairs.py) proves these lower bounds. The extra 0.008 is reserved for the [stronger comparison](JOINT.md). The variables range over the indicated closed intervals, testing either formula at any segment boundary.

* $NN$ adjacent sides give at least $q(u)+W_*(u)+0.008$ at all angles. For $t'\in M$ the stronger bound is $240$ on $0.36\le u\le0.51$. This covers all such corners by $\alpha$, since $\alpha(2,2,2.25)>0.36$, $\alpha(2.02,2.02,2)<0.51$.
* $NM$ sides and $0.31\le u\le0.58$ give at least 135 when $t'\ge2.02$.
* $MM$ sides and $0.31\le u\le0.62$ give at least 90 when $t'\ge2.02$.

The upper angular limits follow from $\alpha(2.02,2.25,2)<0.58$ and $\alpha(2.25,2.25,2)<0.62$. With all three sides near or middle, every cosine exceeds $0.36$. These comparisons use monotonicity of $\alpha$ in the adjacent sides, immediate by differentiation for these ranges.

For an $NNM$ triangle one corner pays the $NN$ charge, at most $45+14+0.008=59.008$ in this range, and two copies of 90. For $NMM$, the two $NM$ corners together pay 270, enough for three copies of 90. For $MMM$, each corner pays 90. With a far side, only the opposite corner can incur a charge, and the same bounds suffice. For $NNN$ the first comparison suffices. Grouping by unordered triangles proves the stated transfer.

## Finite inequalities

Li's polynomial part of $P$, for radii in segments $k\le j$, is
$$
 K(d,e,u)+\sum_{b\ge j} f_b(1,u,u),\qquad
 K=\sum_{l=0}^{14}G_l(u)\phi(d)^\top A_l\phi(e).
$$
Here $f_b$ denotes Li's three-point polynomial, described in the main proof. In particular with $\ell_{b,i}(u)$ the column of Legendre polynomials of degrees 0 through $g_b-i$, $g_b=12,8,6$,
$$
 f_b(1,u,u)=
 \tfrac13\left(2\mathbf 1^\top B_{b,0}\ell_{b,0}(u)
 +\sum_{i=0}^{g_b}(1-u^2)^i\ell_{b,i}(u)^\top B_{b,i}\ell_{b,i}(u)\right).
$$
Subtract the pair overlap $\Pi$ to obtain $P$. On intervals where the charge is affine we include its linear polynomial in the calculation. For $u\ge0.5$, with $h=u-0.5$, we also add to $P$ the polynomial
$$
 (0.0315+0.8h)\left(\frac{d+e-4}{4}-h\right).
$$
This is nonnegative for legal triples since $\alpha(d,e,2)\le(d+e-2)/4$, by expansion using $(d-2)(e-2)\ge0$. Its Bernstein coefficients in the radial variables are its values at the equally spaced nodes since it is affine there.

On an interval $[a,b]$, the Bernstein coefficient of $x^k$ at index $i$ in degree $m\ge k$ equals
$$
 \sum_r \binom{i}{r}\binom{m-i}{k-r} b^r a^{k-r}/\binom{m}{k}.
$$
This follows by binomial expansion of $(a(1-z)+bz)^k$ multiplied by $(1-z+z)^{m-k}$. Apply the transform separately on each axis. The basis functions are nonnegative and sum to one. The pair checker uses degree $(3,3,24)$. It rounds initial exact coefficients upward to integers at scale $10^{14}$. All subdivisions use the de Casteljau midpoint triangle with every average rounded upward. Initial absolute magnitudes are below $2^{60}$ by check. Averaging cannot increase this bound. Three affine corrections below each use absolute magnitudes below $2^{55}$, so all signed 64-bit operations fit. The same rounding principle applies to [angular.py](angular.py), with its own scale.

For opposite-side restrictions we discard boxes incompatible with $t'$ lower or upper bounds using monotonicity of $\alpha$. Negative cosines in the tests occur only where the polynomial bound itself suffices. The polynomial upper comparison uses $\Pi\ge0$, then the least overlap on the box by monotonicity, then the following sharper lower bound if necessary. The positive boxes that can require overlap computations in this test satisfy $0.20\le u\le0.62$. In the [degree-eleven variant](INTEGER.md) the corresponding lower limit is $0.15$.

## Overlap and gradients

Let $h=d/2,\ k=e/2,\ s=\sqrt{1-u^2},\ y=(k-hu)/s,\ C=R^2-h^2,\ W=C-y^2$. On the positive-angle boxes $k-hu>0$ and $h-ku>0$. Thus the overlap vanishes when $W\le0$, and otherwise Li's Lemmas 3.2 and 3.3 apply in the split case. The overlap is $\pi^2/12$ times the sum over both orders of $h,k$ of
$$
 A_h(\sqrt C/h)-A_h(y/h),\qquad
 A_h(z)=R^6\arctan z-3R^4h^2z+3R^2h^4(z+z^3/3)
               -h^6(z+2z^3/3+z^5/5).
$$
In fact the lines at thresholds $h,k$ meet inside the radius-$R$ disk with the crossing ray between the two directions. The derivatives are
$$
 \partial_u\Pi=\frac{\pi^2 W_+^3}{12s},\qquad
 -\partial_d\Pi=\frac{\pi^2}{4}\int_y^{\sqrt C}(C-t^2)^2\,dt
$$
with integral zero if the lower limit is larger. The latter follows by slicing on the first boundary, including the factor $1/2$ for $h=d/2$. Interchange $d,e$ for the remaining derivative.

Here $W=R^2-(h^2+k^2-2hku)/(1-u^2)$ decreases in both radii and increases in $u$. This and monotonicity of $1/s$ give bounds on the angular derivative. The integral increases in $C$ and decreases in $y$. Bound $C$ and $y$ independently, using that $y$ increases in $e$ and decreases in $d,u$ since $h-ku>0$. All overlap formulas and gradient bounds use Arb balls.

Finally, from the box center, a coordinate displacement $t$ with derivative in $[g_0,g_1]$ contributes at least $\min(g_0t,g_1t)$ by integration. This concave function dominates its Bernstein polynomial with samples at the evenly spaced nodes by Jensen, since the basis weights have the right mean. The checker rounds down those samples and the center value, and compares the difference from the polynomial upper bound coefficientwise. If undecided, it bisects. Passing requires every leaf to be proved or excluded, with no numerical tolerance.
