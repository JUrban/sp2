# A local signed estimate for rounded charts

This is the first step of [the window theorem](windows.md). It works with a finite family $F$ of full $D_7$ layers at separation $\sqrt2$ and rounded layers whose shifts each differ from the actual shift by at most
$$
 \rho=10^{-32}.
$$
Each layer keeps its own orientation. Two rounded cube classes are compatible when their union fits a translated half-grid in some orthonormal coordinates. Call all other class pairs weak, as in [the independent-grid completion](../a53/rotation/README.md#completion-on-all-cube-classes). We require only that in every triple of sites lying in a common open $R=1/\sqrt2$ disk, each weak pair has squared planar length at least
$$
 W=1.2499.
$$
Call pairs occurring in such a triple relevant. This section does not require the rounding to be obtained by any particular process.

Use [the metric completion](../a53/rotation/README.md#completion-on-all-cube-classes) of the rounded classes, choosing any allowed three or four on the weak pairs. Write $K$ for this metric, $A^*$ for the opposite of class $A$. Compatibility is invariant under opposition. Use **all relevant selected cuts**, including diagonals, in [the binary allocation](../a46/hybrid/binary/README.md) with the [perturbed definitions of short and ordinary directions](../lead/layers/tolerance.md#1-assignment-and-separation). Selection means $K\le3$. Ignore irrelevant pairs, and test the inner negative-triple rule only on graph triangles of relevant pairs. A site with no relevant pair keeps its radius-$D$ disk, $D=3/5$. There are no additional inner cuts or changes of regrouping.

Let $V_p$ denote the actual piece at $p$, $m$ its aggregate multiplicity, and $U$ the union of the radius-$R$ disks. Match two distinct critical triangles in the six-site positions and class data of [the variable-frame estimate](variable.md#4-explicit-pairing-in-two-frames), within error $10^{-4}$ in both normalizations. Require the base and apex classes compatible. One may order each initial base lexicographically in the plane. With this choice the three partner slots are prescribed up to interchanging the ends of the second base. Site separation $1/2$ ensures uniqueness. The relative shift errors used in the normalization are actual shifts minus their rounded shifts, taken relative to the first base end. Let $\Delta_T=[T]-1/2$ on a critical triangle.

We construct nonnegative amounts $g_p,b_p$ and antisymmetric real numbers $f_{pq}=-f_{qp}$ for which
$$
 m\le2\text{ a.e.},\qquad
 |V_p|-1\ge g_p-b_p+\sum_q f_{pq}.
 \tag{1}
$$
The quantities $f_{pq}$ vanish for $|p-q|>4$. Use the measure
$$
 \mu=\sum_{p\in F}g_p\delta_p+
 (2\mathbf1_U-m)\,dA.
$$
For any square $Q$ and its inset $Q^-$ by ten units on all four sides,
$$
 \sum_{p\in Q^-} b_p\le .55\,\mu(Q).
 \tag{2}
$$

## Angular estimate with transfers kept explicit

On a compatible pair of positive $K$, the rounded minimum internal square is at most $K/4$. Thus the projected square is at least $2-K/4-6\rho$ by the triangle inequality. If $K=3$ the error can be taken as $4\rho$. At equal class the usual integer estimates apply in the frame of that class. In particular compact identical-class edges have opposite parity and squared excess above one at least the sup norm of the relative shift error in that frame. On relevant weak pairs the squared length is at least $W$. Therefore all angular checks in [the effective proof](effective.md#1-angular-checks) apply with $z_0=10^{-4}$, as verified in [windows.py](windows.py), including all ten negative signatures. These are the same enlarged angular checks as in [the explicit weak-pair bound](../a53/rotation/sharp.md). The [metric-label proof](../a53/rotation/metric.md) and [relevance checks](../a53/rotation/relevant.md) justify using only the indicated comparisons. In particular the following points matter here.

* Compact neighbors and candidate block endpoints at the same center have their mutual comparison even on a weak pair. A length below $\sqrt W$ there would put all three distances at most $1.2$, giving a common open $R$-disk by the enclosing radius bound $1.2/\sqrt3<R$. Interior meetings give a common open disk directly. Thus the grouping and transfer decisions are the same at each participating site.
* For comparisons involving companions in the multiplicity proof, the [center-shift inequality](variable.md#2-multiplicity-needs-only-the-tested-pairs) proves relevance up to angular distance $125^\circ$. Beyond that angle a missing bound between members of different classes is harmless. In first-kind tests it would require at most $G(.36,.36,1)<120^\circ$ at the upper radii used in the angular checks. For an apex companion against an original site the required bound is at most $G(.715^2,R^2,W)<125^\circ$. The support edge itself is relevant. Thus $m\le2$ almost everywhere.
* Two meeting short sides and a short side meeting a diagonal use the exact same-class estimates of [the explicit proof](effective.md#2-short-sides-diagonal-deletions-and-the-total-estimate) and [the diagonal angle inequality](variable.md#3-accounting-with-all-diagonal-cuts), with shift-error differences bounded by $2\rho$. In particular the sum of the two short squared excesses in such a triangle is at most $4\rho$ by the diameter argument. At a circular short endpoint the unused width before block payment is at least the short squared excess. All other ungrouped interior gaps leave at least $10^{-8}$ before block payment. If any negative block occurs its own spare width after payment is at least $10^{-8}$. Noncritical groups have at least $10^{-8}$ total surplus in angular units.

Let $e_p^0$ be the nonnegative angular slack of [the effective proof](effective.md), including division of all noncritical group surpluses and omitting critical surpluses. Use the same fixed enlarged $z_0$ in the negative-block integrals, independent of the actual rounding error. Initially put $g_p=\beta e_p^0/2$, $b_p=0$, $f_{pq}=0$, with $\beta=D^2-1/\pi$. For each grouped corner at $p$ let $a_{Tp}$ denote $\beta/2$ times the gap angle minus $\beta/2$ times the actual charge in that gap, before dividing group surpluses. For each of its other two vertices $q$, add $(a_{Tp}-a_{Tq})/3$ to $f_{pq}$. These corrections restore exactly the site's own contribution in place of its third of the summed one. An angular transfer of $.111$ from $p$ to $q$ is restored by adding $-.111\beta/2$ to $f_{pq}$ and its negative to $f_{qp}$. Indeed the transfer had reduced the charge at $p$. By the [area accounting](../a46/hybrid/binary/area.md), at this stage
$$
 |V_p|-1\ \ge\ g_p+
 \sum_{T\text{ critical at }p}\Delta_T/3+\sum_q f_{pq}.
$$
Here a critical group surplus in area units is exactly $\Delta_T$, since its six sectors fill the triangle. Negative half-side charges clamped to zero give the extra nonnegative gains already included in $e_p^0$. Any unused surplus in the two-short reservation can be dropped.

For a matched pair $T,T'$ the [explicit two-frame estimate](variable.md#4-explicit-pairing-in-two-frames) gives $\Delta_T+\Delta_{T'}\ge t/1000$, where $t$ is the larger normalized error. Indeed all rounded classes fit a single translated grid by compatibility of the original base and apex, and closure under opposition. Add the sum divided by six to $g_p$ for each of the six vertices. For $p\in T$, $q\in T'$ add $(\Delta_T-\Delta_{T'})/18$ to $f_{pq}$ and its negative to $f_{qp}$. For an unmatched group add one third of the positive and negative parts of $\Delta_T$ to $g_p,b_p$ respectively, at each of its three vertices. This proves (1).

All these amounts are computed locally. Every matched pair has diameter less than two. In particular $0\le b_p\le10^4$, $|f_{pq}|\le10^5$. For example, each site sees fewer than 50 neighbors within $\sqrt2$ by disjoint open disks of radius $1/4$. It belongs to fewer than 2500 groups, each group has at most one partner, and each incident direction has at most two transfer sides. An individual corner contribution $|a_{Tp}|$ is below two directly from its area and baseline sectors of radii at most $R$, and a critical triangle has area below one.

## Weak critical groups

For a critical group with weak base-apex pair, $\Delta_T\ge\sqrt{.9999}/2-1/2>-.0000251$, using monotonicity on the acute box. For every such group with $\Delta_T\le10^{-9}$ the [disk calculation](../a53/rotation/sharp.md#a-disk-of-missed-second-coverage) and [relevance check](../a53/rotation/relevant.md#the-missed-coverage-disk) give a disk of radius $.004$ in $U$ on which $m\le1$ off ties. Indeed the sum of its squared increments from $(1,W,W)$ is below $.000251$ by the $.1$ derivative lower bound, so the very same position estimates hold. Its base ends and apex deviate by less than $.000063$ and $.0002$ respectively from $(-1/2,0),(1/2,0),(0,1)$ after base normalization. The projection bounds needed in the disk calculation all allow $10^{-4}$ error, including compatible pairs, and every weak pair used there is relevant. The exact opposition identities apply to the rounded classes. These disks centered at $(0,.595)$ in their individual normalizations are disjoint up to boundaries. Overlap would give the same unique nearest apex and overlapping grouped angles there. In particular each such disk supplies at least $\pi(.004)^2$ of the density part of $\mu$. All the weak losses in (2) combined therefore use less than $.53\mu(Q)$, since their disks lie inside $Q$ and $.0000251<.53\pi(.004)^2$.

## Compatible critical groups

A compatible critical group satisfies
$$
 \Delta_T\ge .1\max(X-1,Y-5/4,c-5/4)-2\rho
$$
by the area derivatives in [six.md](six.md), since only the two legs can decrease, each by at most $4\rho$. We show that every unmatched compatible critical group with base midpoint $o$ satisfies
$$
 \mu(B(o,5))\ge10^{-18}.
 \tag{3}
$$
Suppose the contrary. Every site in $B(o,2)$ has $g_p<10^{-18}$. No incident weak critical group is possible there. Such a group is unmatched, so a surplus above $10^{-9}$ is excluded by $g_p$. Otherwise its missed disk lies inside $B(o,5)$, contradicting the mass bound. Every incident compatible critical group has squared deviations below $10^{-12}$, by the last displayed inequality for unmatched groups, and $t<6000\cdot10^{-18}$ for matched groups. These sharper errors apply despite the larger angular check parameter.

Now apply [the quantitative companion argument](companion.md), with the diagonal and relevance modifications of [the two-frame proof](variable.md#5-forcing-and-summing). The angular checks in [robust.py](robust.py) for that argument use the original $10^{-10}$ tolerance for angles in the small-mass stars and the $10^{-12}$ bound on critical side deviations. These suffice here as well. The only extra care concerns squared-length lower bounds that might be weak.

* The covering site $P$ and original apex $C$ satisfy $|P-C|<1.084$ and are relevant by the nearest compact neighbor argument. In particular their rounded classes are compatible. The distance comparisons of $P$ to either base end are available even if weak, since those two sites are each within $1.2$ of $C$. A weak comparison gives at least $1.2499$, more than enough when relaxing $k$ to at least four. Thus the displayed inequalities with the $10^{-9}$ error in the companion proof hold for all four **relaxed** choices of $k,l$. The exclusion of an identical base class and the perimeter bound before relaxation use only the completed metric.
* In the $(4,7)$ alternative the actual $l$ is seven by $y>.97$ and $|P-C_0|^2<.383$ as in [the independent-grid argument](independent.md#3-pairing-constraints). The short neighbor's class is compatible with the original base, so the contradiction there uses the sharper bound. In the $(7,4)$ alternative the short-neighbor comparison is to $C$, also compatible. The forced midpoint position gives actual $k=7$. The new base ends and $C$ all lie within $1.2$ of $P$, so their distances below $.501$ force the opposite class by the same comparisons.

This forces the other triangle of a match, proving (3). The disks in (3) have overlap at most $30^6$ since their three vertices lie within $6.2$ of any covered point, with fewer than $30^2$ sites there. Each disk for a triangle contributing to the left of (2) lies inside $Q$. Thus the compatible losses cost at most $2\rho\,30^6\cdot10^{18}\mu(Q)<.01\mu(Q)$. Combined with the weak losses, this proves (2).
