# An explicit local volume estimate with exceptional sites

Fix one of $D_5,E_6,E_7$. Use the [root lattice normalization](../../geometry/root-cells.md) with roots $R$ of length $\sqrt2$, lattice $\Lambda$, cell $P$, volume $V_0$ and squared covering radius $G\le3/2$. Write $N=|R|$ and $d$ for the degree of the root graph.

Suppose that at each site $p$ of a locally finite set $X$, all sites within distance four admit a joint labeling by **distinct** lattice points, $p$ labeled zero, with
$$
 \|q-p-U_p v_q\|\le\delta\le10^{-20},\qquad U_p\text{ orthogonal}.
$$
The orientations and labelings need only exist locally. The minimum separation is then at least $1.4$. Write $H$ for sites missing a root label, equivalently sites with fewer than $N$ other sites within $3/2$. Write $F$ for the endpoints of pairs strictly closer than $\sqrt2$. For sites outside $H$ define $e(p)$ as the minimum of the Euclidean norm of the list of errors on the $N$ neighbors, minimizing over their bijections to $R$ and orthogonal maps. Thus $e(p)\le12\delta$. Put $e=0$ on $H$.

**Estimate.** Write $V(p)$ for the volume of the Voronoi cell clipped to radius two. In any ball of radius $L\ge1$, counting only sites inside the ball,
$$
 \sum_p V(p)/V_0\ \ge\ |X| + 5\cdot10^{-7}|H| + 5\cdot10^{-5}\sum_p e(p)
             -10^7\delta |F|-O(L^{n-1}). \tag{1}
$$
All counts here and below refer to the indicated counting region. The constant is uniform in the center. In particular with $F$ empty this proves upper number density at most $1/V_0$, since the clipped cells have disjoint interiors inside the ball of radius $L+2$. In periodic equality all sites have exact root stars, forcing the lattice by [propagation](../../geometry/second-shell.md) and its covering radius.

## Quantitative infinitesimal rigidity

Use an optimal frame at a site outside $H\cup F$, writing the neighbors as $r+h_r$ and $e^2=\sum_r\|h_r\|^2$. Form the scalar list
$$
 Q_r=\langle r,h_r\rangle,\qquad
 Q_{rs}=\langle r-s,h_r-h_s\rangle
$$
with one row for each edge $\{r,s\}$ of the root graph. In this paragraph assume all these neighbor pairs too are at distance at least $\sqrt2$.

Let $A$ be the simple-root Gram matrix, $c_r$ the simple coefficients of $r$, and $z_r$ those of $h_r$. Add rows $\sum_r z_r^T B c_r$ for the elementary antisymmetric matrices $B$. Each added row vanishes at the optimum by differentiating the squared error along the rotations with generators $A^{-1}B$. Denote the resulting integer linear map on $z$ by $M$. The [checker](rigid.py) verifies
$$
 M^TM\succeq (I_N\otimes A)/20 .
$$
It proposes a rounded triangular matrix $J$ from a numerical Cholesky factor, then verifies by integer arithmetic that $10^{14}(M^TM-(I_N\otimes A)/20)-JJ^T$ has positive diagonal strictly exceeding each off-diagonal absolute row sum. The bounds on entries preceding each large matrix product prevent integer overflow. Thus $\|Q\|_1\ge\|Q\|_2\ge e/\sqrt{20}$.

Write $S=\sum_r Q_r$. The edge rows sum to $dS/2$ since the neighbors of $r$ sum to $dr/2$. Separation bounds the negative parts of the radial rows by $\|h_r\|^2/2$ and those of the edge rows by $\|h_r-h_s\|^2/2$. Hence
$$
 e/\sqrt{20}\le (1+d/2)S+(1+2d)e^2,\qquad S\ge e/100, \tag{2}
$$
using $d\le32$ and $e\le12\delta$.

## Controlling vectors beyond the roots

Call $p$ clean when every site within three, including $p$, lies outside $H\cup F$. Let $E$ be the maximum of $e$ there. Use the given chart at $p$ as coordinates. Each site $q$ of label length at most two has its entire root shell in the chart, with translated labels exactly $R$ by the gap between $\sqrt2$ and two. Its best frame $U_q$ can use these labels. Indeed the pairings of root labels in any minimizing list equal those in the chart by integrality and the triangle inequality, since both lists approximate each vector to within $12\delta$. A Gram-preserving permutation is induced by an orthogonal map.

Along a root step from such $q$ to another such site $q'$ with label difference $r$, compare the two frames on $-r$ and the $d$ vectors $s-r$ for $s$ adjacent to $r$. The sum of the squared differences of frame images is at most $3(d+3)E^2$. Each difference uses the error on the first step, an error on the first star (zero for the center) and an error on the second star. Only the step error repeats. These comparison vectors are the closed neighborhood of $-r$, whose sum of outer products has least eigenvalue at least $(d+1)/5$ by [the same exact check](rigid.py) and Weyl transitivity. Therefore
$$
 \|U_q-U_{q'}\|_{\rm op}\le5E.
$$

All sites within $5/2$ of $p$ have labels of squared norm at most six. A shortest root sum for such a label uses at most three terms with pairwise nonnegative pairings, since a negative pair cancels or combines to a root. Every proper prefix has norm at most two. Following its steps from $p$ is possible by fullness of those intermediate stars, and the final site is unique by injectivity of labels. Thus in the best frame at $p$ every site within $5/2$ has displacement error at most $3E+3\sqrt2\cdot5E<30E$ when $E>0$, and zero for $E=0$.

## A finite variation bound

Suppose all other sites within $5/2$ of the origin have displacement vectors $v+h_v$ in some frame, $v$ distinct nonzero lattice vectors, with $\|h_v\|\le t\le10^{-10}$. No separation hypothesis besides the chart is used in this paragraph. Over a root facet $P_r$ consider rays through $x\in P_r$. Points of radius at most $1.25$ satisfy all bisectors from sites beyond $5/2$. At any point $w$ of radius at most $1.25$, the ideal slack $\|v\|^2/2-\langle v,w\rangle$ changes by at most $4t$ under perturbation. Consequently $(1-10t)P$ is inside the clipped cell. Always
$$
 V(0)/V_0\ge 1-70t.
$$

For $v\ne r,0$ the ideal slack at $r/2$ is at least $1/2$ since $\|v\|^2+\|v-r\|^2\ge4$. Hence on the part of $P_r$ contracted by factor $1-\lambda$ about $r/2$, the slack is at least $\lambda/2$. When $r$ is absent take $\lambda=1/2$. Every ray in this part reaches $1.01x$ since the extra slack cost is at most $.01\cdot1.25\cdot 2.51$ and $1.01\sqrt G<1.25$. The fraction of the volume of $P$ under these rays is $2^{1-n}/N$ by transitivity and the cone formula. Thus with any root absent
$$
 V(0)/V_0 \ge 1-70t + .01 n\,2^{1-n}/N\ \ge 1+10^{-6}. \tag{3}
$$

With all roots present take $\lambda=100t$. The ray in the contracted part reaches the perturbed bisector of $r$ at scale
$$
 a=1+\frac{\langle r-x,h_r\rangle+\|h_r\|^2/2}{1+\langle x,h_r\rangle}
 \ \ge\ 1+\langle r-x,h_r\rangle-5t^2.
$$
Indeed $|a-1|\le4t$, so the other bisectors hold there by the slack bound and the clipping and radius restrictions hold too. In a cone over a facet the volume ratio is the facet average of the radial scale to power $n$, at least the average of $1+n(a-1)$ for those rays. Use scale $1-10t$ elsewhere. The contracted region has mean $r/2$ by facet symmetry, and the discarded fraction per facet is at most $600t$. Since $|Q_r|/2\le t$, averaging gives
$$
 V(0)/V_0\ge 1+\frac{n}{2N}S -10^5 t^2. \tag{4}
$$
Here $Q_r,S$ use the frame in this paragraph.

## Summation

For clean $p$, (2) and (4) with $t=30E$ give
$$
 V(p)/V_0\ge 1+10^{-4}e(p)-9\cdot10^7 E^2.
$$
For other sites use the original chart with $t=\delta$ and (3), giving the lower bound $1+10^{-6}\mathbf1_H+10^{-4}e(p)-71\delta$. Fewer than $120000$ sites lie within three of any site by disjoint balls of radius $.7$. Replacing $E^2$ by $12\delta$ times the sum of errors within three, the loss per error is at most $9\cdot10^7\cdot12\delta\cdot120000<5\cdot10^{-5}$. The other losses charge at most $71\delta\cdot120000<10^7\delta$ per member of $H\cup F$ for positive $\delta$, and vanish at zero. Outside sites within three of the boundary cost $O(L^{n-1})$. This proves (1).

Run `PYTHONPATH=. venv/bin/python sprint/a11/rigid.py`. See [the recorded output](rigid.log).
