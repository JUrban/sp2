# Empty and single-site sectors

Use [the sector notation](sectors.md) and [verification conventions](sector-checks.md). This finishes the cases where zero or one $B$ site has squared radius at most $M=25/16$ in the sector. Run these remaining checks from this directory.

```sh
../../../venv/bin/python -B narrow.py
../../../venv/bin/python -B paired_check.py
```

All costs are expressed directly as twice-areas, with no factor of a thousand. Denote the lower input grid rounding by $[a]=\lfloor a U\rfloor/U$, $U=2^{20}$. Put $s_*=[1.12]$.

## Two useful observations

**An exterior type 2 witness.** In the exterior-site argument let the anchor be $(\sqrt s,0)$ and the witness $(u,-v)$ with squared radius $y$. Its squared distances to both endpoints are at least $1/2$, and their sum is below $s$. Thus $1/2\le y<s-1/2$ and $2u\sqrt s\le s+y-1/2$. Consequently
$$
 v^2\ge y-\frac{(s+y-1/2)^2}{4s}\ge\frac{2-s}{4},
$$
using monotonicity on the indicated interval. At a point $z$ outside the anchor mask beaten by this witness,
$$
 2v z_2 < u\sqrt s-y\le (s-1)/2.
$$
Since $0\le z_1\le\sqrt s/2$, the squared test radius is below $1/(4(2-s))$. For $s\le s_*$ this is below $0.285$. Such a witness cannot join a type 3 site in a conflict if $s\le s_*$. Indeed the latter's square $x$ would have to be below $1.14$, and
$$
 G(s,y,1/2)+G(s,x,3/4)>f_{1/2}(0.285)+f_{3/4}(0.285)
$$
by the rectangle test in [narrow.py](narrow.py). The lift of the type 3 site must be inside the sector, so the two angular intervals cannot intersect.

**A long type 4 site.** Suppose the only possible deductions at radius $1/\sqrt2$ come from the anchors and conflicts involving one type 4 site at squared radius $x\in[1.5,2]$. Remove its whole mask. The remaining area still meets the angular target.

To see this consider each gap between the type 4 bearing and an anchor. All bisector feet are allowed since the squared gap lower bound one is at least the difference of the two squared radii. Use the [ordinary wedge decomposition](../wedges.md). With no interior corner the half-sides and circular sector suffice. For an interior corner at angle $\theta$, write
$$
 W(\theta)=\frac{2\sqrt{sx}-(s+x)\cos\theta}{8\sin\theta}.
$$
It suffices to check $W(\theta)\ge\theta/(2\pi)$ on $G(s,x,1)\le\theta\le\pi/2$. Here $\cos\theta<0.8$ by the four corners, so $W'\ge(s+x)/(8(1+\cos\theta))>1/(2\pi)$. At the lower angle, with $d=s-x\le0$, we have
$$
 W(G)=\frac{s+x-d^2}{8\sqrt{2(s+x)-1-d^2}} .
$$
Its partial derivative in $s$ has sign $s+x-1+d(2-3(s+x))+d^3$, which is positive since $-1\le d\le0$ and $s+x\ge2.5$. The angle $G$ is nonincreasing in $s$, so take $s=1$. The difference becomes
$$
 \frac{\sqrt x(3-x)}{8\sqrt{4-x}}-\frac{\arccos(\sqrt x/2)}{2\pi}.
$$
Its derivative has sign $\pi x^2-6\pi x-2x+8+6\pi$, a decreasing polynomial here. Thus its minimum is at an endpoint. It vanishes at two and is positive at $1.5$ by [narrow.py](narrow.py).

## No B through M

One or more $S$ sites suffice for the ordinary budget check. Indeed $\omega\ge 2d_0+(n-1)g$ for $n\ge1$ such sites, using the [angular bounds](sector-checks.md). The resulting $\beta\omega$ covers $2C(1)+2nC(3/2)$.

Without $S$ sites we are done unless $\beta\omega<C(s)+C(s')$. This implies $\omega<1.767$, $s,s'<s_*$, by the tests in `verify_empty` of [narrow.py](narrow.py) using $\omega\ge G(s,s',2)$ (also valid with one anchor). In this narrow case extend to the full radius $1/\sqrt2$. No additional integral, selected, or type 5 site can occur within the sector at squared radius below two. At most one site of type 3 or 4 can occur. Indeed for nonintegral types $j$ the least anchor separation used is the rectangle minimum of $G(s,x,h_j)$ on $[1,s_*]\times[h_j,2]$. For $j\ge5$ even the lower bound from $j=5$ at both ends exceeds $1.767$ in sum. An additional integral site has gap square at least two to the anchors. For two type 3 or 4 sites, adding both anchor separations to the minimum angle between them also exceeds $1.767$.

Type 3 needs type 2 for a conflict, since the type 1 and 3 labels differ in just two bits. A type 2 between the anchors together with the type 3 would again need more than $1.767$ by the same test. Exterior type 2 was already excluded. Thus a type 3 site causes no deduction. A type 4 site has squared radius above $M$ and is covered by the long-site argument. If neither causes a deduction, the two anchor half-sides and any intervening circular sector suffice directly at full radius.

## Only type 3

For one $B$ site the end charge proof still works with no internal gaps. Each conflict must involve this site and an $A$ witness on one side. Any $S$ lies in one of the two end gaps.

In type 3 the opposite end costs at worst $F_3\ge-0.0095$. The routine `verify_three` checks $F_3\ge0.0095$ if the gap contains an $S$, the anchor square is at least $s_*$, or the end angle is at least $1.25$. In the remaining case no type 2 can fit in either gap through $M$, since its minimum angles to the anchor and type 3 sum to more than $1.25$. An exterior type 2 is ineffective as proved above. Thus no conflict occurs up to test square $T$.

The proof for no $B$ now applies verbatim to the ordinary budget and any necessary extension, since at most one type 3 or 4 fits in the narrow case at full radius and type 3 there is harmless.

## Only type 4

Each end has $F_4\ge-0.0024$ and if it contains an $S$ it has $F_4\ge0.005$. By `verify_four`, any anchor square at least $[1.04]$ or end angle at least $1.07$ also gives $F_4\ge0.0024$. Thus suppose both anchor squares and angles are below these cutoffs.

Extend to the full radius. In either end gap there is no further integral site, type 2 or higher site, or selected site with squared radius below two. For codes $j=0,2,3,4,5$ the check `first_other` adds the lower angular distances from such a site to the anchor and the given type 4 site. Each sum exceeds $1.07$. All higher types are covered by the type 5 test using the minimal squared gap $1/4$ to type 4. Exterior type 2 cannot contribute, since its test square is below $5/18$ by the first observation. For type 4 square $x\ge1.5$ use the long-site observation.

For $1\le x\le1.5$, the same `first_other` check excludes interior type 1. An exterior type 1 joining this site in a conflict has squared radius $y\le[1.04]-1/4$ by the diameter argument. At most one such witness on each side can contribute. Its angular distance from the type 4 bearing is between the least anchor-to-type-4 angle and $f_{1/4}(1/2)+f_1(1/2)$. This range is shorter than the minimum angle between two witnesses by the last rectangle test in `verify_four`.

## Only type 5

Stay at test square $T$. First remove the whole type 5 mask, costing $2C(x)$ at square $x$. If an end gap contains $n$ sites of $S$, use its ordinary angular lower bound including $d_0+d_5+(n-1)g$ for $n>0$, deducting $2nC(3/2)$. With these bounds, `verify_five` checks the resulting total budget whenever any $S$ occurs, $x\ge[1.36]$, either anchor square is at least $s_*$ or either end angle is at least $1.35$.

In the rest, no type 2 can contribute. For an exterior one, the minimum anchor angles to type 2 and type 5 sum to more than $f_{1/2}(T)+f_{5/4}(T)$. For an interior one of square $y$, check either that the two angular distances to the anchor and type 5 would sum to more than $1.35$ or that its distance from the type 5 bearing exceeds $f_x(T)+f_y(T)$. The same disjunction excludes interior type 1 witnesses of square at least $1/2$. Exterior type 1 requires squared radius at most $s_*-1/4$. Again at most one type 1 witness per side can contribute. The possible angular distance from type 5 ranges from the rectangle minimum of $G(x,y,1)$ to $f_{1/4}(T)+f_{5/4}(T)$, and this range is shorter than the minimum angular distance between two such witnesses.

## Coupling two type 1 witnesses

It remains to consider a single $B$ of type $i=4$ or $5$, square $x$, with at most one type 1 witness on either side under the restrictions just proved. Put $D=1/2$ or $T$ respectively, here a squared radius. Use $C_D(s)=\int_0^D f_s(t)\,dt$ and $\beta_D=D-1/\pi$. For a witness of square $y$ on the left at angular distance $u$ from the $B$ bearing, the following bound on the loss applies in addition to the anchor half-cap.
$$
 L(u)=\int_{5/18}^{D}\mathbf1_{4t\ge x}
 [ f_y(t)-u+\min(f_x(t),\theta-f_s(t)) ]_+\,dt .
$$
It is the overlap bound from the end calculation with the extra condition that the sole $B$ must beat $p$. As there, use the clipping term $\theta-f_s$ only on integration bins starting at $t\ge1/3$. For fixed $u$, the budget $\beta_D\theta-C_D(s)-L(u)$ is nondecreasing in $\theta$ since $D-1/3<\beta_D$. It is also nondecreasing in $s$ at fixed angles, since any increase in the integrand from decreasing $f_s$ is at most that same decrease. Thus on a box use the lower anchor square before bounding the two terms by directed arithmetic.

Set $h=G(s,x,h_i)$, $h'=G(s,y,1/4)$, $v=G(x,y,c(i,1))$, using rectangle minima. For an exterior witness take $\theta\ge h$ and $u\ge a=\max(v,h+h')$. For an interior witness (only type 5 case), take $\theta\ge\max(h,h'+v)$ and $u\ge a=v$. Apply the reflected bounds on the other side for $y',u',a'$.

Since the $B$-witness angular distances are below $\pi$, the same witness cannot occur on both sides. Two type 1 witnesses have mutual squared distance at least one, so $u+u'\ge w=G(y,y',1)$. Both loss bounds are convex nonincreasing functions of their angular distances. Hence their sum is bounded above by the larger sum evaluated at
$$
 (a,\max(a',w-a)),\quad (\max(a,w-a'),a').
$$
For one witness use only its own lower angular bound. Omitting both witnesses is easier still.

[paired_check.py](paired_check.py) checks that the two end budgets sum to at least zero. It subdivides the boxes in the five squares $x,s,s',y,y'$, using the common upper bound on witness square on both sides and code zero for an absent witness. In the integral take lower squares for upper shadows, the lower anchor square for the combined comparison just proved, and include each bin whose right endpoint meets $4t\ge x$ at the lower box endpoint. The four checks, with one and two witnesses respectively for types 4 and 5, use 5, 199, 13 and 990 terminal boxes. This completes the sector bound.
