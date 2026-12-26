# The density bound survives one more omission

Use the [incomplete-star setting](../../geometry/incomplete.md) with separation $\sqrt2$. Let $A$ be any **nonempty subset** of the packing. For each $p\in A$ choose an orthogonal image of $R$ and, except for at most $k$ directions, distinct sites of $A$ other than $p$ within $\epsilon$ of the indicated positions about $p$. Choices are local. Sites outside $A$ need only obey separation.

**Theorem.** For some uniform $\epsilon>0$ the following bounds hold. Each is sharp and its only periodic equality case up to isometry is the indicated root lattice.

| Dimension | $R$ | $k$ | Required neighbors in $A$ | Upper number density of the whole packing |
|---:|:---:|---:|---:|---:|
| 5 | $D_5$ | 3 | 37 of 40 | $1/2$ |
| 6 | $E_6$ | 5 | 67 of 72 | $1/\sqrt3$ |
| 7 | $E_7$ | 6 | 120 of 126 | $1/\sqrt2$ |

At zero error $A$ itself lies on a single copy of the root lattice in a common orientation. [Examples](sharp.md) show that the entire packing need not do so at these counts, even when saturated and periodic. The proof here for positive error is qualitative. For explicit tolerances with one fewer omission see [the quantitative result](explicit.md).

Use $N=|R|$, $d=12,20,32$ for the degree in the root graph (adjacency means inner product one), and $\Lambda=\mathbb Z R$. Let $P$ denote its Voronoi cell of volume $V_0$ and squared radius $G=5/4,4/3,3/2$. We use the [cell calculation](../../geometry/root-cells.md), including the dominant chamber and its numbering. The finite checks below are in [extension.py](extension.py), with [recorded output](extension.log).

## 1. One extra contact is harmless

First set $\epsilon=0$. Given a site with a chosen incomplete star in coordinates $R$, an extra contact vector $w$ of squared norm two outside $R$ forces omission of
$$
 D=Z(w)=\{r\in R:\langle w,r\rangle>1\}.
$$
The following hold.

* Such $D$ has size exactly $k$ and is a clique.
* At most one extra contact outside $R$ is possible at this site.

Here and below the finite tests use coordinates $b$ of pairings with the simple roots, with metric $A_0^{-1}$ for their Gram matrix $A_0$. Fold $w$ into the dominant chamber. Order positive roots by their simple coefficients componentwise. The positive roots of $D$ form an upward closed set and no other roots are in $D$. Starting at the empty set, add any maximal positive root outside the current set until the stopping condition holds, ignoring duplicates. This visits every possible set before stopping since every upward closed set has such an ordering. For each visited $D$ before stopping, form
$$
 Q_D=\{b\ge0:\langle b,r\rangle\le1\quad(r\in R\setminus D)\}.
$$
Here vector pairings are in the indicated metric. It suffices to impose the maximal positive roots outside $D$. In this contact test stop when $|D|>k$. The checker proves boundedness and checks the vertices. If all vertices have squared norm below two or are roots, strict convexity excludes $w$. In the remaining cases it verifies $|D|=k$ and the clique property.

Any second extra contact must force the very same $D$ since these are all the available omissions. Drop the chamber inequalities and impose additionally $\langle b,r\rangle\ge1$ on $D$. For this bounded polytope let $x_i$ be its vertices. Its squared-norm-two points lie in the image under $a\mapsto\sum a_i x_i$ of
$$
 a_i\ge0,\qquad\sum a_i=1,\qquad\sum a_i\|x_i\|^2\ge2.
$$
This follows by convexity. The image is the convex hull of the surviving vertices and the interpolations along simplex edges crossing the cut. For each exceptional $D$ the checker tests all pairings in this list of $8,13,7$ points respectively. They exceed one except possibly for equality between roots. Two squared-norm-two nonroots here have pairing strictly above one. Indeed equality in the averaged bound would require both to be convex combinations of roots, hence themselves roots by strict convexity. This proves both assertions.

Suppose $p$ selects $q$, and set $p=0,q=r\in R$ in the first frame. At $q$ we see the contacts $-r$ and $s-r$ for every selected neighbor $s$ of $r$ in the first root graph. At most one of these lies outside the second root system. In fact $-r$ belongs to that system. Otherwise all the $s-r$ in this list belong, and as $k<d/2$ there is a complete pair indexed by $s,r-s$. Their inner product is $-1$ so their sum $-r$ belongs too.

Knowing $-r$, either member of a pair of comparison vectors gives both by reflection and negation. At most $\lfloor(k+1)/2\rfloor$ whole pairs can be unavailable. The checker fixes $r$ by transitivity, discards any $1,3,3$ pairs respectively, and verifies that the surviving pairs and $r$ generate $R$ under reflections. The numbers of cases are $6,120,560$. This proves agreement in dimensions six and seven and in dimension five when there is no extra mismatch. In the remaining five-dimensional case, $q$ has an extra contact and hence all its omissions form a clique. Since $-r$ is a root and is occupied by $p$, it cannot be one of the forced omissions. Thus $q$ selects $p$. In this reverse comparison its clique of omissions cannot remove both members of any pair, which have pairing $-1$. The single possible extra mismatch at $p$ then loses at most one pair. This proves agreement in all cases.

## 2. A component and its vacancies

Let $C$ be a connected component of the undirected graph formed by the selected edges on $A$. It lies on a single $\Lambda$ in a common frame. A lattice site outside $C$ is called vacant relative to $C$. At a vacancy $z$ mark the roots $r$ for which $z+r$ is vacant. The marks are closed under adding any root with at least $k$ marked graph neighbors, since a remaining member of $C$ already lacks $z$. Call a set spreading if the rule eventually marks everything.

The checker verifies that a closed graph neighborhood spreads. Every lattice position is therefore in or adjacent to $C$. Otherwise a lattice path from $C$ gives a vacancy $z$ adjacent to $C$ followed by $z+r$ having no neighbors in $C$. The closed neighborhood of $r$ is marked at $z$, impossible. Every vacancy thus has a **nonspreading** set of marks. Moreover it has at least $d-k+2$ neighbors in $C$, by taking one such neighbor and its at least $d-k+1$ unmarked graph neighbors. Counting incident edges (with bounded boundary error) gives lower number density at least
$$
 \frac{d-k+2}{d+2}\frac1{V_0}>\frac1{2V_0}
$$
for $C$.

Consider a packing site outside this lattice with nearest lattice position $z$ and displacement $x$ from $z$. Then $z$ is vacant since $0<\|x\|^2\le G<2$. Put $w=2x/\|x\|^2$. All roots of $D=Z(w)$ are marked since their positions about $z$ lie strictly within $\sqrt2$ of the site. Also
$$
 \|w\|^2\ge2\max_{r\in R}\langle w,r\rangle \tag{1}
$$
because $x\in P$. The set $D$ is nonempty since $\|w\|^2\ge4/G>G$.

### Possible marks

There are just two alternatives, up to Weyl action. Vectors in the next table use the pairing coordinates of the chamber test.

| Type | Vector in 5D | Vector in 6D | Vector in 7D |
|---|---|---|---|
| Cross, $\lambda$ | – | $(1,0,0,0,0,1)$ | $(0,0,0,0,0,1,0)$ |
| Deep, $v$ | $(1,0,0,0,0)$ | $(1,0,0,0,0,0)$ or $(0,0,0,0,0,1)$ | – |

* In the cross case $w=\lambda$ is a lattice vector of squared norm four, $x=\lambda/2$, and $D=Z(\lambda)$ has size eight or ten. The site has at least ten nearest lattice positions. Relative to $z$ these include $0,\lambda$ and every root in $D$, all at distance one since $\langle r,\lambda\rangle=2$ on $D$ by integrality and Cauchy–Schwarz.
* In the deep case $D$ is contained in $X(v)=\{r\in R:\langle v,r\rangle=1\}$, and the closure of $D$ contains all of $X(v)$. Here $|D|>2n-4$.

To check this, run the chamber enumeration above stopping only at spreading sets. In $Q_D$ test the strictly convex function $\|w\|^2-2\langle w,\theta\rangle$ where $\theta$ is the highest root. If bounded with no nonzero vertex giving a nonnegative value, (1) is impossible. When the only such vertex is the indicated $\lambda$ giving equality, strict convexity forces exactly $w=\lambda$. This test can overcount sets because $Z(\lambda)$ is then fixed. In all remaining cases including unbounded polyhedra, the checker verifies the deep alternative directly. The numbers of visited sets are $18,72,21$ including stopped sets.

### Compatibility checks and clusters

At one vacancy two forced mark sets must have nonspreading union. Generate all Weyl images of the listed vectors and their sets $Z(\lambda),X(v)$. Fixing the first by symmetry and testing all second sets, the checker verifies these implications.

* Two compatible deep sets coincide, with the same $v$. A compatible cross set is contained in the deep set.
* Two compatible cross sets for $\lambda,\lambda'$ with $\langle\lambda,\lambda'\rangle\le0$ require $\lambda'=-\lambda$. Adding any root outside their union makes the union spread.

For each deep $v$ put $g=\|v\|^2$, respectively $1,4/3$ in dimensions five and six. If $X(v)$ is marked about $z$, all positions in
$$
 z+K(v),\qquad K(v)=\{v-u: u\in Wv\},
$$
are vacant, where $W$ is the Weyl group. Indeed the checker forms these $10,27$ lattice vectors respectively, starting with $0$ and $X(v)$ vacant, then marking each position adjacent to more than $k$ already vacant ones. This exhausts $K(v)$. At every $c\in K(v)$ the root directions to its neighbors in the cluster are precisely $X(v-c)$. Consequently for any off-lattice site with nearest position $z+c$ its forced set $D$ there is contained in $X(v-c)$.

## 3. Collisions and an unused lattice position

Here are geometric consequences for any off-lattice displacement $x$ at a nearest position with $D\subseteq X(v)$. Put $t=\|x\|$, $a=\langle x,v\rangle/\sqrt g$, and $b$ the length of the perpendicular projection. The checker verifies two polar bounds on $v^\perp$. The inequalities $\langle u,r\rangle\le1$ for roots perpendicular to $v$ give squared radius at most $5/4$. The same inequalities for $r\in X(v)$ give squared radius at most four. The first applied to the perpendicular projection of $2x/t^2$ gives $b\le\sqrt5 t^2/4$. Since $t^2\le G\le4/3$, $a^2\ge7t^2/12$. In fact $a>0$. Otherwise each $r\in X(v)$ would satisfy
$$
 \langle x,r\rangle\le -\sqrt{7/12}\,t/\sqrt g+\sqrt{2-1/g}\, b
 \le -\sqrt{7/12}\,t/\sqrt g+5t^2/8<t^2/2,
$$
contradicting $D\ne\varnothing$. In particular $a\ge\sqrt{7/5}\,b$. The second polar bound and $x\in P$ give $a/\sqrt g+b/2\le1$. Thus $b<2/3$ and
$$
 \|x-v/2\|^2\le g/4 + b^2-(\sqrt g/2)ab
 \le g/4+(1-\sqrt{7g/20})b^2<1/2. \tag{2}
$$
For the last inequality use $\sqrt{7g/20}>1/2$ in dimension five and $>2/3$ in dimension six. Also $2\sqrt g\,a>t^2$, so $\|x-v\|^2<g$.

**Collision rule.** If distinct packing sites share a nearest lattice position $z$, both are off the lattice by separation. Neither can be deep, since compatibility and (2) would put both in the same open ball of radius $1/\sqrt2$. Two cross sites require $\langle\lambda,\lambda'\rangle\le0$ by separation. Thus they are opposite cross sites about $z$, and no third is possible.

The graph assigning each site to its possible nearest positions admits an injection. In a finite inclusion-minimal Hall violation every available position must have at least two incident sites from the violating set, since a site with a private position could be removed. Each site would then have at least ten choices and each position at most two claimants, impossible by counting. Finite Hall matching and a diagonal subsequence give an injection for the countable set. The displacement is bounded by $\sqrt G$, proving upper number density at most $1/V_0$. Together with §2 this excludes two components of selected edges. Hence all of $A$ belongs to one component and uses this lattice.

**Unused position rule.** For any injective nearest assignment, within distance 42 of the assigned position of every off-lattice site there is an unassigned position.

For a cross site $y$ with no such unused position, follow all its other nearest positions to their assignees. There are at least nine and they are again cross sites by the collision rule. Repeat for 20 steps. All required positions are within 42 of the starting assigned position since each step between sites has length two. Each site has at most one predecessor (the other claimant of its assigned position), so there are at least $9^{20}$ distinct endpoints at depth 20 by tracing paths backwards. Yet the packing bound in radius 40 about $y$ gives at most $(1+40\sqrt2)^7<9^{20}$ sites.

In the deep case, if every position of the forced cluster $z+K(v)$ had an assignee, there would be $10$ or $27$ separated sites in the closed ball of radius $\sqrt g$ about $z+v$, at least one strictly inside. Indeed any assignee at its own lattice site is on the boundary and any off-lattice assignee is strictly inside by the last consequence of (2) at that vertex. This is impossible by the next elementary spherical bounds.

Normalize radii to unit directions about the ball center. No site is at the center since $\sqrt g<\sqrt2$. The pairings are at most $1-1/g$, strictly so when either radius is below $\sqrt g$, because $(a^2+b^2-2)/(2ab)$ increases in either positive radius up to $\sqrt g$. In dimension five use $f(t)=t^2+t$ and in dimension six $f(t)=(t+1/2)^2(t-1/4)=t^3+3t^2/4-1/16$. For $m$ directions, the sum of $f$ over all ordered pairings is at least $m^2/5,m^2/16$ respectively and at most $m f(1)$. The lower bounds use the squared Gram norm bound $m^2/n$ and nonnegativity of the sum of first or third powers by tensor squares. Equality at $m=10,27$ forces every distinct pairing to be a zero of $f$ and the directions to sum to zero (in dimension six contract the zero sum of third tensor powers). An interior site's direction could pair with others only at the smaller zero, $-1$ or $-1/2$, contradicting zero row sum. This proves the unused position rule.

## 4. Stability of nearest assignment

We give details since exact lattice containment fails. All limits below are local limits of point sets with labels. Existence of subsequences follows from separation, bounded local counts and diagonal extraction on growing balls, retaining orthogonal frames at colored sites. Sites at bounded distance persist after subsequence extraction. Color exactly $A$.

First, there is a constant $\eta>0$ such that in every exact configuration as above, with its aligned lattice, the following hold. Call a position $s$-near for a site if its distance is at most the minimum distance to the lattice plus $s$.

1. No position is $\eta$-near for three sites.
2. If a nearest position of $y$ is $\eta$-near for a different site, then $y$ has at least ten exact nearest positions.

Otherwise use a sequence with $\eta\to0$, placing the position at zero and the colored lattice in fixed coordinates. Every lattice position lies in or adjacent to $A$, so a nonempty colored exact limit persists. The first assertion follows from the collision rule. For the second, the limiting pair must be opposite cross sites. For large indices the marks $Z(\lambda)$ and $Z(-\lambda)$ at zero are all forced by strict distance below $\sqrt2$ to the corresponding sites. No additional mark is possible by §2. For the site tending to $\lambda/2$, the negative set cannot occur among its own strict violations, since its limiting distances to those positions exceed $\sqrt2$. Thus its forced set is exactly $Z(\lambda)$ for all large indices. Its size $2n-4$ excludes the deep alternative at that nearest position. The site is itself cross with at least ten nearest positions, proving the second assertion.

Consider now any sequence satisfying the hypotheses with $\epsilon\to0$. For all sufficiently late terms every point of space is within three of $A$. Otherwise choose a point at distance three by continuity, using nonemptiness. A pointed limit there retains colored sites and has the exact hypotheses. Its origin is within $\sqrt G+\sqrt2<3$ of a colored site by §2, impossible. Thus every pointed limit is an exact configuration with a single aligned colored lattice.

In each sufficiently late term construct an auxiliary discrete set $\Gamma$ by taking a maximal one-separated subset of
$$
 \{p+U_p v:p\in A,\ v\in\Lambda,\ \|v\|\le8\},
$$
including $A$ itself. This is possible by greedy enumeration. In every pointed limit $\Gamma$ converges along the chosen subsequence to the **full** aligned lattice. Indeed all candidate limits lie on that lattice by frame agreement, and every lattice position has a colored site within $\sqrt2$, supplying a converging candidate. Maximality represents it within distance at most one, so the limiting representative is that position itself. In particular every point eventually has a member of $\Gamma$ within two, uniformly by contradiction with a pointed limit.

For any fixed $0<s<\min(\eta,1/2)$ and sufficiently late terms, link each site to its $s$-near positions in $\Gamma$. Each position has degree at most two. Moreover if a site's nearest position is $s$-near for another site it has at least ten $s$-near choices. Both follow by pointed compactness from the two assertions above. In the second assertion ten limiting exact nearest positions persist as $s$-near positions since $s>0$. The minimal Hall violation argument now applies again. Letting $s$ tend to zero sufficiently slowly along the sequence gives injections into $\Gamma$ of displacement at most three, converging in pointed subsequences to injective exact nearest assignments. The assignments and unassigned positions persist locally since both sets are separated and the displacements uniformly bounded.

## 5. Summed volume after moving exceptional sites

Fix $\tau=10^{-32}$. In each sufficiently late term, move a site to its assigned position in $\Gamma$ if its assignment displacement is at least $\tau$. Leave all others fixed. Write $X$ for the resulting set. Every site is within $\tau$ of its own distinct assigned position. By the local convergence of $\Gamma$ to the lattice, the charts of [the local volume estimate](volume.md) hold on $X$ with $\delta=3\tau$. Indeed on any fixed radius, positions of $\Gamma$ relative to one of them can uniformly be labeled by lattice positions in some frame to error at most $\tau$ for all late terms. A violation would persist along a sequence converging to the full lattice. Moving up to $\tau$ at each endpoint adds at most $2\tau$.

Use $H,F,e$ of that estimate on $X$. Every moved site is within 45 of $H$ for all sufficiently late terms. Otherwise take a pointed limit at its assigned position, retaining the original packing and assignment. Its original site has limiting displacement at least $\tau$ and therefore is off the lattice, since a lattice site is assigned to itself. By the unused position rule a lattice vacancy in the assignment occurs within 42. A shortest root path from the assigned position to this vacancy stays inside that radius by nonnegative pairings of its terms. At a first transition from assigned to unassigned, the preceding assigned vertex lacks a root neighbor. This persists as a member of $H$ in $X$ within 45. Indeed occupancy of each nearby position of $\Gamma$ persists, and moving at most $\tau$ from such positions preserves the distinction between root steps and other steps at the $3/2$ cutoff.

Every endpoint of a pair closer than $\sqrt2$ in $X$ is thus within 47 of $H$, since at least one endpoint moved. By disjoint balls of radius $.7$ there are fewer than $10^{14}$ such endpoints per member of $H$. In counting balls this bound holds up to $O(L^{n-1})$. Hence the negative term $10^7\delta|F|$ in [the volume estimate](volume.md) costs at most $3\cdot10^{-11}|H|$ plus boundary error. This leaves strictly positive gains for $|H|$ and $\sum e$. The clipped cells prove upper number density at most $1/V_0$ for $X$, also for the original packing by bounded displacement.

If the original packing is periodic at equality, the counts of $H$ and of moved sites and the sum of errors on $X$ are all $o(L^n)$. This conclusion needs no periodicity of the auxiliary choices. For any original site take all its translates by a full period lattice. A positive density of them remain untouched with no moved original or resulting site within four, by bounded displacement and the packing bound. If that original site lacked the full $3/2$ neighbor count or had positive star error, these translates would force a positive density of members of $H$ or a positive average error. Thus every original site has the exact full star. Alignment and the covering radius force the lattice.

We have proved the assertion for all sufficiently late terms of every sequence with $\epsilon\to0$. This gives the claimed uniform positive tolerance by contradiction. The lattice itself attains equality.

## Reproduction

Run `PYTHONPATH=. venv/bin/python sprint/a11/extension.py` from the repository root with assertions, SymPy and pplpy. The summed estimate additionally uses [rigid.py](rigid.py). All finite chamber and polytope comparisons are rational. No statement here establishes the optimal number of omissions for the density conclusion.
