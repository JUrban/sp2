# Using the edge radius and the location of the simplex centroid

For congruent balls in arbitrary packings I obtain the following strict upper bounds on occupied volume fraction. The pointwise cropped-volume bounds of Li used in the [flag argument](../../flags/README.md) remain external inputs.

| Dimension | Guaranteed exterior fraction $p$ | Density upper bound |
|---|---|---|
| 5 | $4.10\cdot10^{-8}$ | 0.504437278341277 |
| 6 | $4.51\cdot10^{-6}$ | 0.400338744714737 |

Run **python sprint/a02/certify.py** with assertions enabled and python-flint installed. The verifier uses rational arithmetic including outward rounding. The geometric argument below builds on [the joint convexity proof](../../flags/README.md), [the earlier redistribution](../../flags/feedback.md) and [the original turn argument](../../external/alexlegeartis_SpherePackings/research/vertex_transfer_20261225/README.md).

Use the periodic reduction and notation of §§1–3 of the joint convexity proof. The minimum squared radii at the last three stages are $b_0,c_0,a$, their actual values are $b,c,q$, and $Q=2c_0-b_0$. Write $f(b,c,q)$ for the flag comparator exterior fraction. A vertex is short for $q<H$. The following parameters include the squared crop radius $R$, an auxiliary threshold $J$, an initial slope $\alpha$ in the polygon inequality, a multiplier $\mu$ and an exterior fraction $A$ assigned at long vertices.

| $n$ | $R$ | $H$ | $J$ | $\alpha$ | $\mu$ | $A$ |
|---|---|---|---|---|---|---|
|5|1.69|1.7345|1.75|0.4375|$5.965\cdot10^{-6}$|$6.05\cdot10^{-7}$|
|6|1.67|1.78|1.80|0.55|$2.77\cdot10^{-4}$|$2.123\cdot10^{-5}$|

## 1. Two bounds on the edge radius at a vertex

For $a\le x\le q\le y\le J$ with $y>a$, put
$$
 t=1-y/2,\quad v=1-x/2,\quad u=(1-(n-1)t)/2,\quad L=4(3-b_0)/(y-b_0),
$$
$$
 k_b=L t^2\frac{n-2}{n-1}\frac2y,\qquad
 k_c=L t\frac{n-1}{n^2}.
$$
The single stretched edge argument in §2 of the joint convexity proof gives total squared edge excess at least $L(q-a)$. Indeed solve $M=y$ there, obtaining $e=L(y-a)$, with $4-(1+e/4)-b_0=(2-b_0)^2/(y-b_0)>0$. For the second omission the conditional probabilities are at least $1-c/2\ge 2t/y$ since $c\le4-4/q$. Counting surviving edges as in that proof now gives the volume means
$$
 \mathbb E_v b\ge b_0+k_b(x-a),\qquad \mathbb E_v c\ge c_0+k_c(x-a).
$$

For the second bound let $\lambda_i$ be the barycentric weights of the circumcentre of the full simplex. With $t_q=1-q/2$, the quantities
$$
 \lambda_i(\lambda_i-t_q)=\frac14\sum_{j\ne i}\lambda_i\lambda_j
 (|y_i-y_j|^2-4)
$$
are weighted degrees of an undirected graph with nonnegative edge weights. For an index $i$ attaining the maximum $\lambda_i$, its weighted degree is at most the sum of the others. Since every $\lambda_j\ge t_q$, this gives $\lambda_i-t_q\le\sum_{j\ne i}(\lambda_j-t_q)$, hence $\lambda_i\le u_q=(1-(n-1)t_q)/2$. The convex function $\phi(z)=z^3/(1-z)^2$ therefore satisfies
$$
 \sum_i\phi(\lambda_i)\le(n-1)\phi(t_q)+2\phi(u_q)
 \le(n-1)\phi(v)+2\phi(u)
$$
by the chord on $[t_q,u_q]$, or directly for $q=a$.

For the facet omitting $i$, use the remaining weights normalized to sum to one. Their mean position relative to the full circumcentre has squared length $q\lambda_i^2/(1-\lambda_i)^2$. Thus the weighted variance is $q$ minus this quantity, and the squared circumradius of this facet is at least the variance. The probability of that omission is precisely $\lambda_i$, so
$$
 \mathbb E_v c\ge c_0+C,\qquad
 C=\max\{k_c(x-a),\ x[1-(n-1)\phi(v)-2\phi(u)]-c_0\}.
$$
A negative bracket can be discarded. Joint convexity through $J$ is checked by **minimum_slope**. By Jensen and monotonicity any lower bound $B$ on $f(b_0+k_b(x-a),c_0+C,x)$ is valid in the mean at the vertex.

## 2. Counting short vertices

We prove each short vertex contributes a turn greater than $72^\circ$ to its two-face. The following strengthens the original turn estimate by using the projected location of two different averages of the sites.

The $h=n-1$ hinge sites dual to the two-face have centroid zero in our coordinates. Write $F$ for their total squared edge excess over four and $f_i$ for the excess incident to hinge site $i$. For the two extra sites $P,P'$ let $d,d'$ be their vectors of excesses to the hinge and $D,D'$ the corresponding sums. Set $T=D+D'$ and $E=(n+1)^2H-2n(n+1)$. The centroid identity gives $F+T\le E$. Put
$$
 g=1-2/h,\quad s=\sqrt{1-1/h},\quad r=\sqrt{2-4/h}/h,\quad
 M=2+2/h-F/h^2.
$$
Expanding squared distances gives $|P|^2=M+D/h$ and the corresponding primed equation, with $P\cdot P'\le M-2+T/(2h)$.

Let $X,X'$ be projections of the extra sites onto the linear span of the hinge, and $O$ the hinge circumcentre. Write $[z]$ for centering a vector by subtracting its mean. The vectors of scalar products with the hinge sites for $X,X',O$ are respectively $[f/h-d]/2,[f/h-d']/2,[f/h]/2$, by expanding distances. Their inner products in physical space are obtained by pairing these vectors through the inverse hinge Gram matrix on the mean-zero subspace. This matrix before inversion is $2I$ minus half the compression of the symmetric hinge excess matrix. Each individual unit excess edge has quadratic form $2z_i z_j$ on a mean-zero unit vector $z$. This lies between $-1$ and $g$ since $(z_i+z_j)^2\le 2-4/h$. Consequently the inverse has spectrum in
$$
 [2/(4+F),2/(4-gF)].
$$

We have $|[d]|\le sD$ and $|[f/h]|\le rF$ by summing individual coordinate and edge contributions. Also $[f/h]\cdot[d]\in[-2FD/h^2,g FD/h]$ from $0\le f_i\le F$. Thus
$$
 |X|^2\le (s^2D^2+r^2F^2+4FD/h^2)/(8-2gF),\qquad
 |O|\le rF/\sqrt{8-2gF}.
$$
By concavity in $0\le D\le T$, both squared projected normal lengths $|P-X|^2, |P'-X'|^2$ are at least
$$
 L_*= M+\min\left\{-\frac{r^2F^2}{8-2gF},
 \frac Th-\frac{s^2T^2+r^2F^2+4FT/h^2}{8-2gF}\right\}.
$$
Next $[f/h-d]\cdot[f/h-d']\ge -T^2/(4h)-gFT/h$ using $d\cdot d'\ge0$. The product of their norms is at most $(sT/2+rF)^2$. Decompose the inverse as the midpoint of the spectral interval times the identity plus a remainder of norm at most half the interval length. Thus $X\cdot X'\ge -Z$, where
$$
 4Z=\left(\frac1{4-gF}+\frac1{4+F}\right)
 \left(\frac{T^2}{4h}+\frac{gFT}h\right)
 +\left(\frac1{4-gF}-\frac1{4+F}\right)(sT/2+rF)^2 .
$$

Give the extras weights $w/2$ each and the hinge sites weights $(1-w)/h$ each. The variance is at least
$$
 Y_w=(2-2/h+F/h^2)(1-w)^2+w^2+(4+T/(2h))w(1-w).
$$
The full circumcentre projects onto $O$, and the weighted mean projects onto $w(X+X')/2$. Consequently $Y_w\le H$ and $|w(X+X')/2-O|\le\sqrt{H-Y_w}$. Use both $w=2/(n+1)$ and $w=3/8$ in 5D or $31/100$ in 6D for the second choice. The squared normal lengths have sum at least
$$
 V=2M+T/h-2Z-\min_w\left(\frac2w
 \left(\sqrt{H-Y_w}+rF/\sqrt{8-2gF}\right)\right)^2 .
$$
For the uniform weights the first radical is $\sqrt{E-F-T}/(n+1)$. When $L_*>0$ the product of those squared lengths is at least $L_*\max(L_*,V-L_*)$, by expanding the product of their nonnegative increments over $L_*$. The normal dot product is at most $U=M-2+T/(2h)+Z$.

[turns.py](turns.py) proves $L_*>0$ and $U^2<(309/1000)^2 L_*\max(L_*,V-L_*)$. It bisects the larger side of rectangles in $F,T$, discarding infeasible boxes by $F+T\le E$ or $Y_w\le H$. On each rectangle it permits $D$ throughout the interval from zero to the upper endpoint of $T$, so the concavity test for $L_*$ uses that upper endpoint even in the term $T/h$. It uses upper endpoints for numerators of error terms and lower endpoints for positive denominators, with square roots rounded up on a grid of spacing $10^{-9}$. The normals are the outward normals to the two edges in the face plane, so $309/1000<\cos(72^\circ)$ proves the claim. There are at most four short vertices.

## 3. Paying by the edge radius

Set $z_*=4-4/H$ and $W_0^2=(z_*-b_0)(H-z_*)$. Use a convex increasing price $G$ on $[0,z_*-c_0]$ with $G(0)=0$ and $G'(0)=\alpha$. In dimension five take the exact curve
$$
 G(d)=2(c_0+d)-4+4/(c_0+d)-Q.
$$
In dimension six take $G(d)=\alpha d$, which lies below the same curve since $\alpha\le 2-4/c_0^2$. Both choices have derivative at most $0.65$ throughout. The verifier subdivides $[a,H]$ into intervals $[x,y]$ satisfying
$$
 B\ge p+\mu(y-Q-G(C)),\qquad
 2(y-b_0)\max\{0,p-B+\mu(G(4-4/y-c_0)-G(C))\}
 \le W_0(A-p).
$$
It subdivides $[H,J]$ to verify $B\ge A$ and checks $f(b_0,c_0,J)\ge A$. The last bound suffices at all $q\ge J$ by truncation. Thus give every long flag the value $A$. At each short vertex take a certified interval containing $q$ and assign each of its flags
$$
 T=B-\mu(G(c-c_0)-G(C))\ge p+\mu(q-Q-G(c-c_0)).
$$
The mean at this vertex is at most $B$ since $\mathbb E_v G(c-c_0)\ge G(C)$ by Jensen and §1. It remains to show that the sum of assigned values weighted by flag volumes is at least $p$ times the total volume. As in the earlier redistribution, group by fixed flag prefix down to the two-face. The remaining weights are proportional to doubled incidence triangle areas $w$.

### Every vertex short

Write $c_*=4/(4-b)$, $d^2=c_*-b$ and $\eta=(c-b)/d^2\ge1$. With incidence angle $\beta$ at the two-face pivot let $t=\tan\beta$. The orthogonal pivots give $w=\eta d^2t$, $q-b=\eta d^2(1+t^2)$. Let $\lambda$ be the secant slope of $G$ between $c_*-c_0$ and $c-c_0$, using the derivative for coincident arguments. We claim
$$
 \frac{w}{d^4}\left(q-(2c_*-b)-\lambda(c-c_*)\right)
 =t^3-t+t\left((2t^2-\lambda)(\eta-1)
 +(1+t^2-\lambda)(\eta-1)^2\right)
 \ge 4(\beta-\pi/4).
$$
For $2t^2\ge\lambda$ this is the usual tangent inequality for $\tan^3\beta-\tan\beta$, convex on $[0,\pi/2)$. Otherwise $t<0.58$ since $\lambda\le0.65$. The bracket is at least $-\lambda^2/(4(1-\lambda))>-0.31$ by completing the square. The slack in the tangent inequality is at least $\pi-5t>0.24$ since $\beta\le t$. This proves the claim in both cases.

There are at most eight incidences with angles totaling $2\pi$. Also $2c_*-b=2c_*-4+4/c_*\ge Q+G(c_*-c_0)$ by construction. Thus the weighted mean of $q-Q-G(c-c_0)$ is nonnegative, as required.

### Both short and long vertices

Each transition between short and long yields a long incidence of area weight at least $\sqrt{(c-b)(H-c)}$, since the short endpoint ensures an internal edge pivot. We have $c_*\le c\le z_*$ and $b\le b_*:=4-4/z_*$. As $4/(4-b)-b$ decreases up to $b=2$, we have
$$
 c_*-b\ge z_*-b_*>H-z_*.
$$
Hence $(c-b)(H-c)\ge (z_*-b)(H-z_*)$ by concavity and comparison of the two endpoint values. Moreover $(q-b)/\sqrt{z_*-b}$ decreases for $b\le b_*$ since $H+b_*<2z_*$. The total of both short incidence weights at one short vertex is at most $q-b$, by $2\sqrt{(c-b)(q-c)}\le q-b$. Its loss per unit weight is bounded above by the positive part in the second interval test because $c\le4-4/y$. Therefore its total loss is at most
$$
 \tfrac12\sqrt{(z_*-b)(H-z_*)}(A-p).
$$
At most four short vertices are covered by at least two transitions. A polygon with only long vertices already has the desired mean since $A>p$. This proves the exterior fraction bound over the period.

## 4. Checking the exterior integral

[certify.py](certify.py) rounds each of the three arguments of $f$ in the interval tests down to a multiple of $10^{-8}$ by monotonicity. It uses [the Catalan moment lower bound](../../flags/feedback.md) in dimension five and when $c\le R$ in dimension six. The remaining case uses the following direct lower bound at the comparison arguments $b<R<c\le q$.

For $n=6$ put $m=5$ and $s=(0,1,4/3,3/2,b)$. Substitute $t=T_6/T_5$ in the ordered-tail integral of §3 of the joint convexity proof, and $W=c+(q-c)t^2$. The Jacobian $T_5$ cancels the last inverse square root from the five changes of variables $T_{i-1}^2-T_i^2=p_i v_i$, where $p_i=(W-R)/(W-s_i)$ for $1\le i\le5$. With $Z_i=\sum_{j\le i}p_jv_j$ this gives
$$
 f(b,c,q)=\int_0^1 K(W)\,dt,\qquad
 K(W)=\frac3{16}\prod_{i=1}^5p_i\,
 \mathbb E\prod_{i=1}^4(1-Z_i)^{-1/2},
$$
where $v$ is uniform on the five-dimensional unit simplex. This follows also from §2 of the original turn argument with the shifted $b$. The kernel is convex. Indeed, writing $S$ for the logarithmic derivative with respect to $W-R$ of the integrand including $\prod p_i$, the same argument gives
$$
 S\ge\sum_{i=1}^4(R-s_i)/(J-s_i)>3,\qquad
 \dot S\ge-5/4-4/8.
$$
Thus $S^2-S+\dot S>0$. Use Jensen on each of 20 equal subintervals of $t$, evaluating $K$ at the mean $W$ there.

Keep degrees zero through two in the product of inverse square roots. The discarded coefficients are nonnegative. Put $l_j=(5-j)p_j$, $P_i=\sum_{j\le i}p_j$, and $D_i=\sum_{j\le i}p_j^2$. By the simplex moments $\mathbb E v_j=1/6$ and $\mathbb E v_jv_k=(1+\mathbf1_{j=k})/42$, the expectation above is at least
$$
 1+\frac{\sum_j l_j}{12}
 +\frac{(\sum_j l_j)^2+\sum_j l_j^2+2\sum_{i=1}^4(P_i^2+D_i)}{336}.
$$
After multiplication by $\prod_i p_i$ the checker rounds down to multiples of $10^{-16}$ and averages, retaining the factor $3/16$.

Finally multiply Li's cropped-cell endpoints $0.504437299023206166$ and $0.400340550250618$ by $1-p$ as in §4 of the joint convexity proof. Both exact products are strictly below the displayed upper bounds. The assignments need only hold after summation over the period. No pointwise strengthening of the cropped-cell inputs is assumed.
