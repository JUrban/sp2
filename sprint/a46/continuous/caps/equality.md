# Equality and local stability for the nearest-neighbor test

Under the [ordinary criterion](README.md), assume the projected set is periodic. Upper number density one is attained exactly by the following packings, up to isometries of the two factors. This includes any periodic packing since its projected periods span the plane and act on a uniformly separated projected set.

* The projected sites are $(i,j)/\sqrt2$ for $(i,j)\in\mathbb Z^2$.
* All translation lattices coincide. In their common coordinates, modulo $D_7$ the internal shift at $(i,j)/\sqrt2$ is
$$
     i e_1+((i+j)\bmod 2)u,
     \qquad \operatorname{dist}(u,\mathbb Z^7)^2\ge3/2 .
$$
A common shift origin is suppressed. Thus continuous relative translations of the two checkerboards are possible.

## A local estimate

Write $r=1/\sqrt2$. For a site $p$ set
$$
 \Delta_p=\pi/4-1/2-\sum_{a\ne p} C(|p-a|),
$$
with $C=0$ at distances at least one. The ordinary proof gives $\Delta_p\ge0$. There is an absolute $\delta>0$ such that if $\Delta_p<\delta$ then $p$ has exactly four neighbors at distances below one, each of distance $r+O(\Delta_p)$ and at least $r$. Their successive angular gaps are $\pi/2+O(\Delta_p)$.

Indeed for nearest distance below $r$, the certified search gives a **uniform positive** lower bound on $\Delta_p$. There are finitely many terminal boxes, and a feasible box for such a configuration must be accepted by the cap sum comparison. The rational threshold in that comparison is strictly less than $\pi/4-1/2$ by irrationality. The cases with zero or one neighbor directly have a strict margin. For nearest distance at least $r$, fewer than four neighbors give margin at least $C(r)$. Five or more give margin at least $\pi/24-C(r)>0$ from [the angular bound for long radii](../../../../geometry/planar9.md#truncated-voronoi-area). For four neighbors we have
$$
 \Delta_p=\sum_{|a-p|<1,\ a\ne p} (C(r)-C(|a-p|)).
$$
The claimed radial estimates follow since $C$ is strictly decreasing with nonzero derivative at $r$. By the [weak triple inequality](../../../../geometry/weak-triples.md) the four neighbors have mutual distances at least one when $\delta$ is small enough. Therefore all successive angular gaps are at least $\pi/2-O(\Delta_p)$ by the cosine law, and their sum is $2\pi$.

These near-square stars also have forced internal geometry. If the translation lattices at two sites differ, their projected squared gap is at least $59/108>1/2$. Apply [the varying-coordinate argument](../../../../geometry/rotated-d8.md#different-orientations-force-a-gap-larger-than-one-half) in dimension seven. With at least three varying rows, average three squared errors at cost at most $3/8$, and correct parity on the remaining four with total cost there at most $4m^2+1-2m\le1$ for their maximum rounding error $m$. With exactly two varying rows each is supported on two axes and cannot have circle order two, since twice that row would be a dual vector supported there of squared norm four, hence twice a signed unit vector. Each mean square is then at most $1/12+1/54=11/108$. The remaining five coordinates cost at most $5/4$, giving $2-5/4-22/108=59/108$.

Thus for small $\delta$ the four neighbors share the frame of $p$. Two successive ones have mutual squared gap $1+O(\Delta_p)$. Their internal rounding sum is at most $1+O(\Delta_p)$ by the [opposite-class bound](README.md#one-neighbor), using $E\le 2x^2-1/2$ at each radius $x$. Hence their maximum mutual rounding error $M$ satisfies
$$
 1-O(\Delta_p)\le D\le1-(1-O(\Delta_p))M,
$$
where $D$ denotes their squared internal distance. This gives $M=O(\Delta_p)$. The nearest rounded vector must be odd, since even rounding would give $D\le7M^2$. These estimates do not assume periodicity.

## Periodic conclusion

The planar density must be two by the common covolume and the uniform layer count. On averaging the ordinary area lower bound $1/2+\Delta_p$ over a period, every $\Delta_p$ must vanish. The exact four-axis stars propagate a complete square grid by the shared edge at neighboring sites. No additional site can occur, since the grid already has density two and the projected set is periodic.

The grid edges connect all sites, so there is one frame. Diagonal steps change the shift by the odd integer class, by the local estimate. They generate each of the two parity subgrids. Subtracting $i e_1$ leaves a constant on each of them, proving the displayed shift form. Horizontal and vertical grid edges see both possible integer parities of $u$. Their two squared internal distances have minimum $\operatorname{dist}(u,\mathbb Z^7)^2$, hence the required bound. Conversely this condition suffices on all grid edges, the diagonals have squared internal distance one, and all other projected distances are at least $\sqrt2$. The nearest-neighbor test is vacuous and density is one.
