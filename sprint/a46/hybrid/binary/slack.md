# Vanishing local slack

Here is a local form of the strictness in [the area proof](area.md). It concerns the angular accounting, so it does not require covering multiplicity two at the site under consideration.

## Convention

At each site take the angular width left after all reservations, and subtract from it the actual upper charges for the negative blocks, using the displayed integral in the area proof divided by $\beta$. This quantity is nonnegative. Add the gains from any negative widths clamped to zero at this site. For every grouped triangle divide the difference between $\pi$ and its total charge equally among the three sites. Call the resulting nonnegative quantity $e_p$. The total assigned area is at least
$$
 |F|+\frac{\beta}{2}\sum_{p\in F}e_p.
$$
This follows by summing the same charges and canceling the $0.111$ transfers. One can use the computable upper Riemann sum in place of each integral, with the actual radii and angles.

## Limits of individual stars

Let $p$ run through a sequence of sites, possibly in different configurations, with $e_p\to0$. Up to passing to a subsequence and rotating the plane, the compact active directions, their lengths and their labels converge. There are uniformly boundedly many sites at distance at most $\sqrt2$ by minimum separation $1/2$. Consequently one can also fix all discrete types of reservations and corners along the subsequence. In the limit each nonzero sector between successive compact directions is one of the following.

* Two short directions of unit length at right angles, each giving a half-side to their common square corner.
* The corner of a critical mixed triangle of squared sides $1,5/4,5/4$, with exactly those limiting side lengths. Its location at the present vertex permits either an incident short edge or the apex opposite the short edge.

Any long active side disappears in this description. The following details justify the assertion even for changes of combinatorial type at a limit.

1. Eventually there are no negative blocks. Every box of the finite angular test that permits a block has a strict positive margin between its remaining width and its upper charge. The minimum of the finitely many margins is positive. Blocks use disjoint intervals so one such margin lower-bounds $e_p$.
2. Every surviving grouped corner must be critical by the strict comparison for noncritical triangles. For a critical group, vanishing group surplus implies area tending to $1/2$. Strict monotonicity on the closed critical box gives the stated side limits.
3. No ungrouped interior corner can persist. The mixed-corner tests are strict on a finite cover, including after the outgoing transfer. If a charge is clamped, the angle itself exceeds $0.88$ and the other charge is at most $0.288$. For two compact ordinary neighbors there is a uniform positive margin over $2(0.288)$. For a compact ordinary and a long direction the gap exceeds $0.5$ against charge at most $0.399$. For two long directions the gap is bounded below by the positive minimum of $G(x,y,1/2)$ on $[C,2]^2$. Thus these are all excluded, and there are no incoming transfers either.
4. Along gaps involving a circular arc, the unused angular width consists of the arc and the differences between the circle half-angles and the reservations. Every difference is nonnegative. A compact ordinary side would give at least $f(C,1/2)-0.288>0$. A short side must tend to squared length one since only there does its circle cost attain its circle half-angle. A long side with both endpoints on the circle must have both circle half-angles tending to zero, hence squared length tending to two. The actual arc lengths also tend to zero. A disk without sides has unused width $2\pi$ once negative blocks are absent.
5. The long half-angles and arc widths therefore tend to zero in total. After removing them the remaining circle endpoints come in pairs of short directions with limiting half-angles $\pi/4$. The sectors between them are right-angle square corners. At every remaining angle the group rule gives the mixed alternative. All compact sides retain positive widths. The assigned regions themselves converge in area to the corresponding polygons since all short and critical sectors are kept in full and the measure of the other directions tends to zero.

## Possible cyclic words

Write $S$ for a short direction and $O$ for an ordinary compact one. Put $u=\arctan(1/2)$. In the limiting cycle the $SS$, mixed $SO$ or $OS$, and $OO$ angles are respectively $\pi/2$, $\pi/2-u$, and $2u$. The ratio $u/\pi$ is irrational, since otherwise $2\cos(2u)=6/5$ would be a rational algebraic integer. If the respective counts are $a,b,c$, summing the angles gives $a+b=4$ and $2c=b$. Up to cyclic rotation and reflection, the list is
$$
 SSSS,\qquad SSSOO,\qquad SOOSOO,\qquad SOSOOO.
$$
In the last two words the two positive ordinary runs have lengths $2,2$ or $1,3$. This is a necessary list at a single site.
