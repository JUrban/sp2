# Eleven contacts suffice for containment with three omissions in dimension five

Use separation $\sqrt2$ and let $A$ be a nonempty subset of a packing $Y\subseteq\mathbb R^5$. At each site of $A$ prescribe at least 37 of the 40 $D_5$ root neighbors in $A$, using an independent orthogonal frame at each site.

**Exact theorem.** When the prescribed positions are exact, any site of $Y$ with at least **11 contacts in $A$** lies in the same lattice as $A$. This threshold for containment is sharp even under periodicity. Together with [the 35/17 result](../../a48/outside.md), this gives the following exact cutoffs. The last column is the least number of contacts required of each site outside $A$ to ensure that the whole packing lies in a copy of $D_5$.

| Prescribed neighbors in $A$ | Allowed omissions | Contacts in $A$ for each other site |
|---:|---:|---:|
| 38–40 | 0–2 | 0 |
| 37 | 3 | 11 |
| 35–36 | 4–5 | 17 |

The first row follows from the [incomplete-star theorem](../../../geometry/incomplete.md). For three omissions, [the sharp density and periodic uniqueness](../../a48/cross.md) already hold without any hypothesis on other sites.

**Quantitative variant.** Allow error $\eta=10^{-80}$ in prescribing the 37 neighbors. If each site outside $A$ has 11 sites of $A$ within $\sqrt2+\eta$, then every radius-four chart satisfies the hypotheses of [the local volume estimate](../../a11/volume.md) at tolerance $10^{-20}$. In particular the [average star-error bound](../../a11/average.md) holds with coefficient $10^{-7}$, improving the coefficient under these additional contacts.

## The vacant cross

At zero error [the common-lattice result](../../a48/align5.md) puts $A$ in a single copy of $D_5$. Choose lattice coordinates and any $y\in Y$ outside this lattice. By the covering radius, a nearest lattice site $z$ is absent from $A$. In the graph on the shell of a vacancy, join roots at pairing one. A position with three absent graph neighbors must be absent itself, since it already lacks the vacancy. Every vacancy has an occupied neighbor by the common-lattice result.

Here is the [vacant-cross argument](../../a48/cross.md) in this exact setting. By a signed permutation write $w=y-z$ with coordinates $a_1\ge\cdots\ge a_5\ge0$. Nearestness gives $a_1+a_2\le1$. Then
$$
 2(a_1+a_4)-\|w\|^2
 \ge a_1-a_3^2+2a_4-2a_4^2>0,
$$
since $a_3\le\min(a_1,1/2)$ and $a_1>0$. Thus $z+e_1+e_j$ for $j=2,3,4$ would violate separation. This vacant triple spreads to all eight directions $e_1\pm e_j$ for $2\le j\le5$ by the [finite graph check](../../a48/cross.py). Put $c=z+e_1$. The last vertex $c+e_1$ also lacks all eight neighbors, so
$$
 K=c+\{\pm e_i:1\le i\le5\}
$$
is vacant. At each vertex of $K$ every adjacent position outside $K$ belongs to $A$, since one additional absent neighbor would spread to the entire shell.

## Geometry at the cross

Use $c$ as origin, so the lattice positions have odd coordinate sum. By changing signed axes put the chosen nearest vertex at $e_1$ and write $x=y-c=(a,b,h,d,f)$ with $a\ge b\ge h\ge d\ge f\ge0$. The ordering follows by comparison with the other cross vertices. We prove the bounds including small errors. At zero error take $\nu=0$. Otherwise use $\nu=10^{-48}$ and the approximation to $x$ described below.

In either case $a+b\le2$ and $b+h\le1$ by nearestness and comparison with
$$
 u=(1,1,1,0,0),\qquad v=(2,1,0,0,0).
$$
Both positions are occupied. Their squared distances from $x$ are at least $2-\nu$. The comparison with $v$ gives $a\le1+\nu$ since $(1-b)^2+3h^2\le1$. Indeed $h\le\min(b,1-b)$ and $a\le2$. The comparison with $u$ gives
$$
 b\le 2b-b^2\le(1-a)^2+\nu
$$
using $2h-3h^2\ge0$. In particular $b<0.3$. Otherwise $a\ge b\ge0.3$ would give $2b-b^2\ge0.51$ but $(1-a)^2+\nu\le0.49+\nu$. Hence $\|x\|^2<1.37$.

Put $s=1-a$. At zero error $s>0$ since $a=1$ forces $b=0$ and $y$ on the lattice. In the approximate case below $s\ge10^{-21}/7$. In both cases $s^2>1000\nu$ when $\nu>0$. Count occupied positions at squared distance at most $2+\nu$ from $x$.

* Norm squared one consists of the vacant cross. Norm squared at least seven is excluded by $\sqrt7-\sqrt{1.37}>\sqrt{2+\nu}$.
* For norm squared five, one type has absolute coordinates $2,1,0,0,0$. Its least possible squared distance is bounded below by
$$
 (2-a)^2+(1-b)^2\ge 2+2s-\nu>2+\nu.
$$
The other type has all entries of absolute value one. Its least squared distance is $\|x-u\|^2+2-2(d+f)>2+\nu$.
* Norm squared three consists of signed triples of unit coordinates. On each support the maximum dot product uses the nonnegative signs, and globally the maximum is $a+b+h$. For a contact candidate the loss from that maximum is at most $\nu$ since $\|x-u\|^2\ge2-\nu$. If $h>\nu$, a negative sign would cost at least $h$, leaving at most $\binom53=10$ choices. If $h\le\nu$, existence requires
$$
 2(b+h)\ge s^2-\nu
$$
by the upper bound $2+\nu$ on squared distance. Thus $b-h>\nu$. Both first coordinates must occur with positive signs, leaving at most six choices.

This proves the bound of ten. In the exact case equality requires all positive triples to give the same distance. All five coordinates are then equal and $6a=1+5a^2$, hence $a=1/5$.

## Sharpness

Delete $K$ from $D_5$ with $c=e_1$ and insert
$$
 y=c+(1,1,1,1,1)/5.
$$
Take all remaining lattice sites as $A$. A site outside $K$ loses neighbors only if its displacement from $c$ has type $(1,1,1,0,0)$ or $(2,1,0,0,0)$ up to signed permutation. These lose three and one respectively. The inserted site has exactly ten contacts, the positive triples, and every other surviving site has distance greater than $\sqrt2$. For squared norm at least five about $c$ this follows from $\sqrt5-1/\sqrt5>\sqrt2$.

Repeat with periods $20\mathbb Z^5$ so the changes are disjoint. The containing lattice of $A$ is unique by the common-lattice result, so the insertion precludes containment of $Y$ in any copy. This example does not address density equality.

## Errors in the quantitative variant

Use the [bounded charts and vacant crosses](../../a48/cross.md), §§2–3, with reference set $\Gamma$, label error $\delta=10^{-50}$, and choose a nearest representative of each site. Suppose some assignment has displacement at least $\tau=10^{-21}$. The cited cross construction applies since its displacement cutoff is only $10^{-32}$. Thus the assigned label belongs to a vacant cross $K$ in the chart of an anchor within three. Each position adjacent to $K$ outside it is occupied by a site of $A$.

In coordinates centered at $c$, scale the displacement from the assigned lattice vertex by $1/(1+10\delta)$ as in the cross proof. This puts the point in the true Voronoi cell there and changes it by at most $20\delta$. Use this new point for $x$. Distances to the labels of $u,v$ and of any of the 11 near contacts differ from physical distances by at most $21\delta$, so the squared bounds with $\nu=100\delta$ above hold. Further,
$$
 \tau/2\le\|x-e_1\|\le|1-a|+2b\le3|1-a|+2\nu.
$$
Together with $a\le1+\nu$ this gives $s\ge\tau/7$. The count of ten contradicts the required 11 near contacts. Hence every assignment has displacement below $\tau$.

Assignments are then injective by separation. In one chart about an anchor within three of a packing site, all assignments of that site's radius-four neighbors have labels within error $\delta$ of their representatives. Translating by the central label gives the required chart with error at most $2(\tau+\delta)<10^{-20}$. Applying the volume and average estimates directly finishes the proof.

The [short integer check](eleven.py) verifies the loss and contact counts in the sharpness construction. Run it from the repository root with the project Python and assertions enabled. See [the output](eleven.log).
