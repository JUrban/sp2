# Testing only relevant pairs up to projected length 1.15

**Theorem.** In [the independent-grid theorem](independent.md) replace the length cutoff $1.2$ by $1.15$. The same constants and [(E)](effective.md) hold with the assignment below. Thus full $D_7$ layers in dimension nine, with arbitrary orientation at each site and separation $\sqrt2$, have upper number density at most one if the following test passes. Whenever two projected sites of distance at most $1.15$ occur in a triple of distinct sites in a common open $1/\sqrt2$-disk, all differences of their internal centers are within $10^{-26}$ of a half-grid through zero in some orthonormal coordinates chosen separately for this pair. In common standard lattice and grid coordinates one may use $10^{-14}$ instead.

Here $D=.6$, $C=4D^2=1.44$, $T=1.25$, $W=1.15^2=1.3225$. This reduction crosses the boundary $2D$. Two unsupported sites in a retained triple can now have an untested pair. We deal with some such pairs by ordinary bisector cuts restricted to the inner disk, charging them as additional ordinary caps.

## Different rules at the two radii

Use the graph and charts in [independent.md](independent.md) with the new definition of a link (a tested pair). Thus graph edges are relevant pairs joined by at most eight links. All selected graph cuts, including on incompatible pairs, are called real cuts and apply throughout the radius-$R$ disk. All incompatible graph edges have squared length above $W$.

In addition, for each relevant pair of square at most $C$ which has **no real cut and no path of at most two links**, cut by its bisector only inside radius $D$ at each endpoint. Call these additional cuts inner cuts. Each has square $x\in(W,C]$. Score one ordinary cost $J(x)$ per half-cap and reserve this width on the corresponding side of its bearing. These extra cuts never define sides or corners in the geometric arguments. The sector and grouping rules use the convex region from real cuts only. Subtracting the entire inner cap bounds the additional loss regardless of overlaps. In the baseline negative-triple rule use only triples whose three pairs are unselected graph edges with paths of at most two links. Consequently every possible endpoint for an eligible negative block at a site is distinct from the bearings' defining sites of its inner cuts.

Regroup mixed triangles or use the $.111$ transfer only when at least one of the two ordinary legs has square at most $W$. Every such triangle has two links at its interior meeting, the short edge and this leg. Thus all three pairs are graph edges. The base ends have equal rounded class and the third class is compatible with them. If both ordinary legs have squares above $W$, apply no grouping, and use the smaller transfer proved below. This does not change any critical group since $1.28<W$.

The original proofs of [the local charts and comparisons](independent.md) still apply with the following details.

* For a relevant incompatible pair the projected squared gap exceeds $W>T$, so either metric value three or four still works in all estimates. Two sites within $1.2$ of the same center also have this bound when incompatible, by the radius-$1.2/\sqrt3$ argument if their distance is at most $1.15$.
* Real cuts of square in $(W,C]$ can now be incompatible. In the negative-block fourth-class test, if such a direction participates, choose the completion giving distance three to that one cut. The negative triple itself has only compatible pairs. Likewise at an interior meeting, if at least one of the two real cuts is a link, a completion can assign at most three to both cuts. This suffices for all mutual lower bounds at that meeting. The fourth-competitor argument at a grouped or transferred triangle may prescribe three on its one extra cut. At a compact foot potentially excluded by a shorter cut use the same test. If both cuts have squares above $W$ and the longer is compact, their squared-length difference is at most $C-W<1/4$, so the universal lower square alone suffices.
* At an interior meeting of two compact ordinary cuts of squares above $W$, use angular separation above $.41$ from the universal lower square, against charges at most $.193$ each. Between a linked and a nonlinked ordinary compact, the usual angle bound $G(C,C,1/2-z_0)$ exceeds $.399+.193+10^{-8}$. Between an ordinary compact direction of square above $W$ and a long one similarly use $.33$ against at most $.193$. The earlier positive bound on long-long gaps already uses only the universal lower square. These assertions are for ungrouped corners. In a grouped corner at least one ordinary leg is a link, as required.
* At a mixed corner with both ordinary squares $Y,c>W$ the long-neighbor test is unchanged for $Y>C$. For $Y\le C$ we have
$$
 A(X,L(X,Y,c))+J(Y)+10^{-8}<G(X,Y,c)+.055.
$$
This is the check `exterior` in [narrow.py](narrow.py), using $c=W$ and the same monotonicities as the [other mixed checks](effective.md). The clamped comparison follows as before since the angle exceeds $.88$.

## Smaller transfers on the outer part of the compact range

In the last test we use $W<Y\le C$, $c>W$ at a mixed corner of $p$ with short neighbor $s$ and ordinary neighbor $t$, writing $Y=|pt|^2$, $c=|st|^2$. Subtract $.055$ from the short reservation at $p$ before clamping. Transfer $.055$ to the reservation at $t$ along its compact bearing toward $p$ on the side of $s$. This raises its width to at most $.138+.055=.193$. A fixed recipient half has a unique opposite end and side, hence at most one such transfer. The ordinary $.111$ transfer only uses linked compact edges. The following two exclusions justify the new payment even if $st$ has no cut.

1. The recipient half at $t$ is not in a grouped corner. Such a corner would also be grouped at $p$ on that side of $pt$. The active side meeting the bisector of $pt$ there comes from $s$, so this could only be the original triangle, for which grouping was omitted.
2. The recipient half cannot meet a short direction $tu$ at an interior vertex. Otherwise $p,s,t$ and $t,u,p$ have circumcenters on the same side of $pt$, since both triangles are acute and on the same side. The farther center's disk contains the other triangle as well. Indeed the disk with center $(0,h)$ through $(\pm\sqrt Y/2,0)$ contains $(x,y)$ exactly when $x^2+y^2-Y/4\le2hy$, monotone in $h$ for $y>0$. Thus the four sites are in a common open $R$-disk. The sites $s,u$ are distinct since $p,t$ have different classes. In coordinates starting at $p$ with $t$ at $(\sqrt Y,0)$, the coordinate $x_s$ along the edge lies in $[(Y-1)/(2\sqrt Y),\sqrt Y/2+z_0]$ by $1\le|ps|^2\le T$ and $T-z_0\le|ts|^2<2$. The same bounds hold for $\sqrt Y-x_u$. In particular $|x_s-x_u|\le 1/\sqrt Y$. Both heights are between $.8-2z_0$ and $\sqrt T$. Hence
$$
 |s-u|^2\le 1/W+(\sqrt T-.8+2z_0)^2<1.
$$
This gives a link, so their two classes are compatible. But they are respectively the classes of $p,t$, distinct and selected, requiring $|s-u|^2\ge T-z_0$. This is impossible. The local chart here uses at most eight links to $t$ from $p$ and a further link to $u$.

Consequently any incoming $.055$ occurs where the gap and clearance estimates above apply, or at a circle endpoint with half-angle above $.5$. In particular this width cannot reduce the available width of any other mixed or grouped corner.

## Paying for the inner caps

Fix an inner-cut bearing $q$ at $p$ with $x=|pq|^2$. The new bound $J(x)<.138$ holds. The smaller angular distances from this bearing obey the table below. Here all ordinary, short and long directions refer to the real cuts.

| Other bearing at $p$ | Angular distance exceeds |
| --- | ---: |
| Real compact direction or possible block endpoint on a link | $1$ |
| Short direction | $1.03$ |
| Any distinct site of square in $(W,C]$ | $.41$ |
| Long direction | $.33$ |

For the first two lines the other site $s$ cannot be within $1.15$ of $q$. Otherwise all sides of $pqs$ are at most $1.2$ and $p,s,q$ gives a path of two links. Use the rectangle minima of $G$ with squared separation $W$, radial squares in $[W,C]$ and $[1/2-z_0,W]$ respectively, restricting the second square to $[1,T]$ for short directions. The other lines use only separation $1/2$. Distinct real or inner bearings under consideration are therefore separated. A possible block endpoint is on a path of at most two links and cannot be the site $q$ itself.

No grouped angular interval contains an inner-cut bearing. With an incident short direction the two endpoint clearances sum to more than $1.03+.41$ if the other endpoint is not a link, and to more than two otherwise. The angle in the first case is at most $f(1,1/2)+f(W,1/2)<1.44$ and in the second at most $\pi/2$. With two ordinary legs the clearances sum to more than $1+.41$ since at least one is a link, whereas the angle is at most $2f(T-z_0,1/2)<1.41$. These comparisons use absolute half-angles to a meeting, so apply even if a long side does not contain its foot. In fact **no interior meeting with a short side** contains an inner-cut bearing in its gap. The only case beyond those comparisons has a long second direction, where the clearances exceed $1.03+.33$ against angle at most $f(1,1/2)+f(C,1/2)<1.36$.

Insert the new reservations into the other gaps in bearing order. Their radii in angular units are below $.138$. Between two of them there is over $.41$. Against a compact ordinary link they have clearance over one, versus a reservation below $.399$. Against any other ordinary compact the clearance is over $.41$, versus a reservation below $.193$. Against a long direction it is over $.33$ and the real reservation is zero. Finally at a circular gap a short reservation is at most $\pi/4$, with clearance above $1.03$. All these comparisons leave more than $10^{-8}$ spare. With no real sides use the full circle, including the case of only one inner-cut direction.

The inner-cut bearing cannot lie in a negative block. If the two block endpoints are both linked to the center, one is linked, or neither is linked, the required widths exceed $2,1.41,.82$ respectively. But the maximum widths allowed by eligibility are
$$
 2f(1/2-z_0,D^2),\quad
 f(1/2-z_0,D^2)+f(W,D^2),\quad
 2f(W,D^2),
$$
strictly below those bounds. Reservations from outside cannot enter a block by the same table. Hence the previous negative-block payments are unaffected. A site with any inner cut has angular slack at least $10^{-8}$ if no block occurs, and a block would itself supply at least that much. In particular these cuts disappear from every small-mass star.

## Multiplicity

Consider three retained sites off boundaries. If all radii are at most $D$, the inner cuts force each pair to have a path of at most two links. The real cuts exclude all selected edges and the negative-triple test now applies. Otherwise form $H$ with companions as in [variable.md](variable.md#2-multiplicity-needs-only-the-tested-pairs). For connectivity use all links in $H$ and add an edge between the two unsupported originals if there are two. Such an edge has a path of at most two links by the inner cuts. All supported sites are linked to their companions since their support squares are at most $1.28$.

If the resulting graph on $H$ is disconnected, each original site has radius greater than $.44$ since its distance to any original in a different component exceeds $1.15$ by relevance, and $1.15-R>.44$. All companion radii lie in $[.45,.75]$ as well. The same center-shift argument as in [variable.md](variable.md#2-multiplicity-needs-only-the-tested-pairs) proves relevance for each pair across components of angular distance at most $125^\circ$. Consequently the following bounds follow by the cosine rule.

| Pair | Smaller angle exceeds |
| --- | ---: |
| Arbitrary distinct members of $H$ | $38^\circ$ |
| Two unsupported originals | $49^\circ$ |
| Different components | $100^\circ$ |
| Different components, one unsupported original | $116^\circ$ |

Three components would require at least two supported sites, so at least five distinct sites. Three switches between components in cyclic order and two other gaps already require more than $3(100^\circ)+2(38^\circ)>360^\circ$. For two components four switches are impossible. Thus each is a contiguous run. Two supported runs span at least $90^\circ$ each, also impossible. If one run consists of two unsupported sites, the sum is above $2(116^\circ)+49^\circ+90^\circ$. Otherwise one run is a singleton unsupported site and both originals in the other run are supported.

In this last case there are two disjoint supported-site and companion pairs. One can choose distinct companions if there is any second-kind support. With two first-kind supports a shared companion is impossible by the same two-link selected-edge test as before. At least one of the two disjoint pairs does not consist of the two extreme members of the run. Its span is at least $90^\circ$ and a further gap in the run exceeds $38^\circ$. Together with two switches of more than $116^\circ$ this exceeds a full turn. Thus connectivity always holds.

Since $|H|\le9$, link paths of at most eight steps still suffice for all graph comparisons. If a double-step was added there was only one supported site, so $|H|\le5$. The original pairs are graph edges and the negative-triple angular proof now applies verbatim, including the [incompatible comparison for a second-kind support](independent.md#2-local-metric-estimates).

## Finishing

All further estimates are unchanged, since the small-mass stars have no inner cuts, and at those stars the forced compact lengths below $1.13$ and the test $|P-C|<1.084$ are safely inside the new cutoff. The joint six sites are connected by links whenever they are matched. The entire signed critical-triangle estimate, [$10^{-18}$ unmatched mass](companion.md), and final summation apply. In particular (E) holds with the new $e_p^0$ including the inner reservations. Every bound used above besides those of [robust.py](robust.py) is checked arithmetically or by the following additional directed script.

```sh
venv/bin/python -B sprint/a60/narrow.py
```

See [narrow.log](narrow.log). The script uses the same $128$-bit Arb bounds and closed rectangle minima as the enlarged tests.
