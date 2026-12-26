# Estimate for a family with stable selection

Use a finite family $F'$ with the sign, stable relevant pairs and small chart property in [signs.md](signs.md). Relevance is always tested in this fixed family, even when examining a subset for a local rounding. Recall $R=1/\sqrt2$, $W=1.2499$, $\rho=10^{-32}$ and the definition of a far pair by $d>.005$. A link is a relevant pair of square below $W$.

**Lemma.** With $n'$ the number of sites incident to any far relevant pair and $U'$ the union of the radius-$R$ disks,
$$
 2|U'|-|F'|\ge 5\cdot10^{-23} n' .
$$

## Assignment and area use only signs and positions

Use the assignment of [the local signed estimate](ledger.md) on the whole family. Make all cuts on positive relevant pairs. The negative-triple test uses triples with three negative relevant pairs. Use the same definitions of selected sides and sectors, with one change. Call a selected direction **short exactly when its square is below $W$**. Every other selected direction with square at most $1.44$ is ordinary compact.

In each chart the stable signs agree with the metric selection on the rounded classes. A short direction has equal class and opposite parity. Indeed it is a link and even a distance-three compatible pair has square at least $5/4-4\rho>W$. The other compact pairs have equal class or distance three with square at least $W$. Every angular estimate of [the local proof](ledger.md#angular-estimate-with-transfers-kept-explicit) already allows short squares in $[1,5/4]$ and ordinary squares as small as $W$, with $z_0=10^{-4}$. In particular an equal-class compact direction of square in $[W,5/4)$ can be treated as ordinary. It cannot meet a short side at an interior vertex, by the diameter argument for two equal-class neighbors of opposite parity to the center.

The sector data are consequently unambiguous. For instance, if a short direction $ps$ at $p$ meets a nonshort cut $pt$ inside the disk, the same-class diagonal case is characterized by $|s-t|^2<W$, by the same diameter argument and the $W$ bound on a different selected class. Otherwise it is a mixed corner. All three pairs are relevant, and the two edges to the other class have the same selection in the three-site chart. Regrouping, transfers, and critical membership therefore follow the position and sign rules. A grouped triangle present in one star is present in all three. Any fourth selected competitor in its closed circumdisk is within $\sqrt2$ of the first vertex, so the four-site exclusion can use a single star chart. All charged amounts and reservations use only the positions and signs. In particular the block integral uses the fixed lower cutoff $5/18-z_0/3$.

To check the area inequalities at a single site it is enough to use that site and every site within $\sqrt2$, fewer than 50 in all. Every incoming transfer in its area calculation uses a triangle having all sides below $\sqrt2$ and no extra selected ties. The block incidence and disjointness tests and every required charge inequality therefore apply in one chart. For multiplicity a hypothetical retained triple and its one or two companions per site need at most nine sites in a chart. The relevance checks of [the local proof](ledger.md) still apply to missing lower bounds between companions. Thus $m\le2$ almost everywhere, and summing the angular charges gives
$$
 \sum_p |V_p|-|F'|\ge \sum_p\frac\beta2 e_p^0+\sum_{J\in\mathcal T}\Delta_J,
 \qquad \Delta_J=[J]-1/2.
$$
Here $\mathcal T$ is the collection of critical groups. No numerical distance on a weak pair needs to be shared between charts beyond the selection decision and its lower bound.

## Intrinsic strong triangles

A critical triangle has a short base $AB$ and an apex $C$. Call it **strong** if there is a path of at most two links from $C$ to either base end, and in the chart of these links and the base the rounded base and apex classes are compatible. This is independent of the path by the small chart property applied to their union. Every strong group has the lower bound
$$
 \Delta_J\ge .1\max(X-1,Y-5/4,c-5/4)-2\rho,
$$
as in [the local signed estimate](ledger.md#compatible-critical-groups). Every critical triangle, strong or otherwise, has $\Delta_J>-.0000251$ by the lower squares $(1,W,W)$.

Use [the same matching rule](ledger.md) on strong groups, computing the joint data in a chart containing their six vertices and any needed link witnesses. In the required geometry the six sites are connected by links within their union. The bases and all horizontal half-step or aligned vertical pairs have length less than $1.05$ and are relevant, for example by the triangles with one half-step and one vertical step. Thus the six-site comparison is intrinsic. All rounded classes fit a common grid by compatibility and opposition. The [paired estimate in two frames](variable.md#4-explicit-pairing-in-two-frames) gives $\Delta_J+\Delta_{J'}\ge t/1000$, where $t$ is the larger of the two normalization errors.

As before put $g_p=\beta e_p^0/2$ plus the matched sums divided among the six sites and the positive parts of unmatched terms divided among their three sites, and put
$$
 \mu=\sum_p g_p\delta_p+(2\mathbf1_{U'}-m)\,dA.
$$
Then
$$
 2|U'|-|F'|\ge\mu(\mathbb R^2)-
 \sum_{J\text{ unmatched}}\max(0,-\Delta_J).
 \tag{1}
$$

## Near equality at a triangle forces a short path or a missed disk

Consider any critical triangle with $\Delta_J\le10^{-9}$. Either it is strong or the disk of radius $.004$ centered at $(0,.595)$ after normalizing the base as in [the missed-disk proof](../a53/rotation/sharp.md#a-disk-of-missed-second-coverage) lies in $U'$ and satisfies $m\le1$ off boundaries. Such missed disks are disjoint up to boundaries for nonstrong groups.

Here are the changes to that argument. The same increments bound $.000251$ and position errors $.000063,.0002$ hold by [the local calculation](ledger.md#weak-critical-groups), regardless of whether an auxiliary chart might make the triangle compatible. The apex $C$ is within $.41$ of each point of the disk. If any distinct site $q$ is within $R$ of a point in the disk, the [geometric relevance check](../a53/rotation/relevant.md#the-missed-coverage-disk) gives relevance for $q,C$ and for $q$ with the nearer base end $B$, reflecting if necessary. Indeed $q=(x,y)$ with $x\ge0$, $|q-(0,.595)|<.711107$, $-.117<y<1.114$. Every edge of the triple $q,B,C$ is below $\sqrt{1.5}$, so the enclosing radius is below $R$. In fact $|q-C|<1.117<\sqrt W$, making $qC$ a link. If selected with $C$ it cannot retain any point of the disk, and is farther than $C$ there.

Otherwise use a chart on $A,B,C,q$. Write $k=K(q,B)$, $l=K(q,C)$ in that chart. Then $l\ge4$, $k>0$, $k+l\le11$. As in the missed-disk proof write $N=x^2+y^2$. The radius and the two relevant lower bounds give
$$
 N\le .15165+1.19y,\qquad
 N\ge 1.75-k/4+x-.0003,\qquad
 N\ge 1-l/4+2y-.0006.
$$
The alternatives with $k,l\le6$ are excluded exactly as there, increasing to $(6,5)$ or $(5,6)$ if necessary. The two remaining cases produce the required short path.

* If $k=7$, then $l=4$ by opposition. Hence $y\le(.15165+.0006)/.81<.189$. The distance squared to $B$ is at most $.501^2+.189^2<W$ using $0\le x<.712$ and the base displacement bound. Thus $Bq$ is a link. Since $q$ is opposite to the base and compatible with $C$, the path through $q$ proves strength.
* If $l=7$ and $|B-q|^2\ge W$, the extra inequality $N\ge1+x-.0003$ gives $0<y<1.114$ and $x<.479$, as in the same disk proof. Then $y^2\ge.9997+x-x^2\ge.9997$, contradicting $x^2+(y-1)^2\ge.2494$. Thus $Bq$ is again a link. Now $q$ is opposite to $C$ and compatible with the base, again proving strength.

If the group is not strong, only the apex can cover the disk, and it is uniquely nearest there. As in [the original summation](../a53/rotation/sharp.md#summation), disks with the same apex are in disjoint grouped angular intervals. Thus all nonstrong losses cost at most $.53\mu(\mathbb R^2)$.

## Unmatched strong groups

Every unmatched strong triangle with base midpoint $o$ satisfies $\mu(B(o,5))\ge10^{-18}$. This is precisely [the quantitative companion argument of the local estimate](ledger.md#compatible-critical-groups), now using short paths to make its charts. For clarity, if the mass is smaller, all critical groups incident to sites of $B(o,2)$ are strong. A nonstrong one would have either the missed disk just proved or an atomic charge above $10^{-9}/3$. The geometry, measured by squared-length errors, is the same as in that proof for every incident matched or unmatched group. All needed local angles follow from the star charts. For the position and class exclusions at a particular covering site $P$ take one chart containing the original three sites and their short-path witness, $P$, and its relevant short neighbor or two other vertices of its critical triangle, including a strong witness for that triangle if needed. This is at most nine sites. Relevance of $PC$ follows by the nearby compact neighbor argument, and $|P-C|<1.084$ makes this pair a link. The [same coordinate comparisons](companion.md) with the weak-pair relaxations in the local estimate identify the opposite classes and the partner positions. Once these are forced, the six-site configuration has its own connected links and its comparison is intrinsic. This contradicts nonmatching as before.

These disks have overlap at most $30^6$, so the negative parts of strong unmatched terms cost at most $2\rho\,30^6\cdot10^{18}\mu(\mathbb R^2)<.01\mu(\mathbb R^2)$. Equation (1) now implies
$$
 2|U'|-|F'|\ge.45\mu(\mathbb R^2).
$$

## Far sites

Finally every site $p$ incident to a far relevant pair satisfies $\mu(B(p,20))\ge10^{-18}$. Indeed the proof of [the two-link lemma](paths.md) uses the small-mass stars and the absence of unmatched groups in this neighborhood. These follow from the preceding bounds. For the comparisons between midpoint classes or the five positions in a mixed row one can use one chart on the two matched configurations, at most twelve sites. Every six-site set is connected by its links, so the relative classes required there agree. In the short-direction case of that lemma its two links again supply a single chart for the compared classes. The lemma therefore gives a chart in which the incident pair has compatible rounded classes. Its actual displacement is within $2\rho$ of a witnessing grid, contrary to being far.

The radius-20 disks have overlap at most $81^2$, hence $.45\mu(\mathbb R^2)\ge.45\cdot10^{-18}n'/81^2>5\cdot10^{-23}n'$ when $n'>0$. This proves the claimed bound also for $n'=0$ by nonnegativity.
