# Low local defect determines every relevant pair by two links

Use the [local signed estimate](ledger.md) on any rounded chart, with its notation and measure. In this section a **link** is a relevant pair of square strictly below $W=1.2499$. These pairs are compatible by the chart hypothesis.

**Claim.** If $\mu(B(p,20))<10^{-18}$, then every relevant pair $pq$ has compatible rounded classes and there is a path of at most two links from $p$ to $q$. Intermediate sites and witnesses of relevance for those links can be taken within distance four of $p$.

Only the case $W\le |p-q|^2<2$ needs proof. All stars of sites within distance four of $p$ have $g_s<10^{-18}$. There is no unmatched critical group incident to any of them. A compatible one would violate (3) of [the local estimate](ledger.md), a weak one of surplus at most $10^{-9}$ would give a missed disk, and any larger positive surplus would violate the atom bound. Each matched pair of groups at these sites has six-site error at most $6000\cdot10^{-18}$.

The [small-mass star estimates](companion.md#geometry-at-a-site-with-small-mass), with the [diagonal modification](variable.md#5-forcing-and-summing), now give the following properties. Every compact neighbor is a unit short or an ordinary leg of length $\sqrt{5/4}$, within $10^{-10}$. After ignoring any intervening long bearings, the angles between consecutive compact directions are, up to $10^{-6}$ radians, exactly the three possibilities
$$
 SS:\ \pi/2,\qquad SO,OS:\ \pi/2-u,\qquad
 OO:\ 2u,\qquad u=\arctan(1/2).
$$
Here $S$ denotes short and $O$ ordinary compact. Indeed noncritical groups, ungrouped mixed corners and ordinary circle endpoints disappear by the angular margins. Each ordinary angle belongs to a matched critical group and the cosine rule gives angle error below $10^{-6}$ using the $10^{-12}$ square errors. There is at least one compact side, since $2\pi$ cannot be spent with only long directions and no blocks. The direction to any point is within $46^\circ$ of some compact neighbor. Consequently a distinct site within $1.05$ of any such center forms a relevant pair with it. If that site is not the chosen compact neighbor, the three lengths are at most $1.13$ by the cosine rule, so an enclosing disk of radius $1.13/\sqrt3<R$ suffices. Such pairs of length at most $1.05$ are thus links.

For completeness the possible cyclic words at $p$ can be read off with strict margins. Each angle exceeds $.9$ radians, so there are at most six. For counts $a,b,c$ of the displayed gaps, the only sums within $10^{-5}$ of $2\pi$ have
$$
 (a,b,c)=(4,0,0),\ (2,2,1),\ (0,4,2),
$$
by [windows.py](windows.py). Up to rotation and reflection these allow $SSSS,SSSOO,SOOSOO,SOSOOO$. In the last case the two short edges each belonging to mixed triangles have angle within $2\cdot10^{-6}$ of $\pi-2u$ on one side. Each carries a site within $10^{-10}$ of its midpoint by matching, of the opposite class to $p$. These are distinct, since the midpoint distance is within $.001$ of $\sin(\pi/2-u)=2/\sqrt5$. But their distance is below $.91$ and their rounded classes agree, impossible by separation. This excludes $SOSOOO$.

If the direction of $q$ is within $46^\circ$ of a short direction $ps$, then $s\ne q$ by length, and
$$
 |q-s|^2\le 2+(1+10^{-6})^2-2\sqrt2\cos(46^\circ)<1.05.
$$
Here use $1\le|ps|\le1+10^{-10}$ and maximize the convex quadratic in $|p-q|$ at the upper endpoint (it is increasing on the range). Thus $sq$ is a link by the preceding relevance observation. The pair $ps$ is a link of equal class, so $pq$ is compatible with a two-link path.

Otherwise the direction must be between two nearly opposite short directions separated by $SOOS$, with known matched triangles on both unit edges. Put $p$ at the origin and the first short edge rightward, choosing positive vertical toward this interval. Write $q=(x,y)$. The angular bounds and $\sqrt W\le |q|<\sqrt2$ imply
$$
 |x|<1,\qquad .78<y<1.415.
$$
Indeed the short directions are within $3\cdot10^{-6}$ radians of opposite and the margins from them exceed $46^\circ$. The two incident matched configurations force five sites within $10^{-4}$ of the positions
$$
 (-1,1),\ (-1/2,1),\ (0,1),\ (1/2,1),\ (1,1).
$$
This follows by applying the six-site normalization on each short edge, rotating the second by the angle just estimated. Both descriptions of the site near $(0,1)$ coincide by separation. Consecutive sites in this list have opposite rounded classes. Both rounded classes are compatible with the class at $p$, since each six-site configuration uses two compatible classes and their opposites.

There cannot be another site at $q$. Indeed bracketing its horizontal coordinate by consecutive nominal half-steps gives squared distances to both corresponding sites at most $.501^2+.416^2<.45$. Take any internal point of the proposed layer at $q$. Against the two rounded layers, which are parities of opposite cube classes, the sum of its squared distances is at most $7/4+1$. In their common frame let $m_i\in[0,1/2]$ be the errors on rounding to the first cube class. The second has errors $1/2-m_i$. Allowing a parity correction on each largest error gives the asserted bound since
$$
 \sum_i(m_i^2+(1/2-m_i)^2)+2-2\max_i m_i-2\max_i(1/2-m_i)\le7/4+1.
$$
Moving the rounded layers by at most $\rho$ costs less than $.001$ in this sum, whereas separation requires at least $2(2-.45)$. Thus $q$ is one of the five sites. Each has a link path from $p$ of length at most two. The center and extreme positions use the unit vertical steps from $p$ or a short neighbor. The other two positions use the midpoint site of the corresponding horizontal short edge and a vertical step. All steps have length below $1.05$ and the preceding star argument supplies relevance. Every intermediate site lies within $1.1$ of $p$ and its relevance witnesses may be taken within distance four. This proves the claim.
