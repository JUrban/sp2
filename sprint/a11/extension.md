# The density bound survives two or three more omissions

Use the [incomplete-star setting](../../geometry/incomplete.md) with separation $\sqrt2$. Let $A$ be any **nonempty subset** of the packing. For each $p\in A$ choose an orthogonal image of $R$ and, except for at most $k$ directions, distinct sites of $A$ other than $p$ within $\epsilon$ of the indicated positions about $p$. Choices are local. Sites outside $A$ need only obey separation.

**Theorem.** For some uniform $\epsilon>0$ the following bounds hold. Each is sharp and its only periodic equality case up to isometry is the indicated root lattice.

| Dimension | $R$ | $k$ | Required neighbors in $A$ | Upper number density of the whole packing |
|---:|:---:|---:|---:|---:|
| 5 | $D_5$ | 4 | 36 of 40 | $1/2$ |
| 6 | $E_6$ | 6 | 66 of 72 | $1/\sqrt3$ |
| 7 | $E_7$ | 8 | 118 of 126 | $1/\sqrt2$ |

At zero error $A$ itself lies on a single copy of the root lattice in a common orientation. [Examples](sharp.md) show that the entire packing need not do so even at $k=3,5,6$ respectively, including under saturation and periodicity. The proof here for positive error is qualitative. For explicit tolerances at $k=2,4,5$ see [the quantitative result](explicit.md).

Use $N=|R|$, $d=12,20,32$ for the degree in the root graph (adjacency means inner product one), and $\Lambda=\mathbb Z R$. Let $P$ denote its Voronoi cell of volume $V_0$ and squared radius $G=5/4,4/3,3/2$. We use the [cell calculation](../../geometry/root-cells.md), including the dominant chamber and its numbering. The finite checks below are in [extension.py](extension.py), with [recorded output](extension.log).

## 1. Orientation agreement at zero error

First set $\epsilon=0$ and include among the selected neighbors of each colored site $p\in A$ **all** sites of $A$ at its prescribed root positions. Call a contact vector $w$ outside its chosen root system an extra contact. It forces omission of
$$
 D=Z(w)=\{r\in R:\langle w,r\rangle>1\}
$$
in the site's coordinates. We prove that at most $2,2,3$ extra contacts are possible respectively. In dimensions five and six, if two occur then the $k$ omitted directions have pairwise nonnegative inner products.

### Two finite tests used below

Use coordinates $b$ of pairings with the simple roots, with metric $A_0^{-1}$ for their Gram matrix $A_0$. Fold $w$ into the dominant chamber. Order positive roots by their simple coefficients componentwise. Then $D$ consists of positive roots and is upward closed. Starting at the empty set, add any maximal positive root outside the current set until the stopping condition holds, ignoring duplicates. This visits every possible set before stopping since every upward closed set has such an ordering. For each visited $D$ before stopping, form
$$
 Q_D=\{b\ge0:\langle b,r\rangle\le1\quad(r\in R\setminus D)\}.
$$
Pairings here use the indicated metric. It suffices to impose the maximal positive roots outside $D$.

A second operation bounds a nonconvex subset of a polytope. Given vertices $x_i$ and a convex function $f$, points in their convex hull satisfying $f(x)\ge0$ belong to the image under $a\mapsto\sum a_i x_i$ of
$$
 a_i\ge0,\qquad\sum a_i=1,\qquad\sum a_i f(x_i)\ge0.
$$
This follows by convexity. The image is the convex hull of the surviving vertices and the interpolations along simplex edges crossing the cut. This is the function `cut` in the checker.

### Counting extra contacts

For the contact test stop when $|D|>k$. The checker proves boundedness of each remaining $Q_D$. If all vertices have squared norm below two or are roots, strict convexity excludes $w$. When the maximum squared norm equals two, only actual vertices with that norm and the required strict violation set can qualify. For all surviving cases the checker verifies $|D|\in\{k-1,k\}$ in dimensions five and six and $|D|\in\{6,7,8\}$ in dimension seven. Sets of size below $k$ are cliques. Sets of size $k$ have all pairings nonnegative.

For a fixed $D$ there is at most one extra contact with that violation set. To see this drop the chamber inequalities and impose additionally $\langle b,r\rangle\ge1$ on $D$. On the resulting bounded polytope apply the cut with $f(x)=\|x\|^2-2$. In each case every pair of points in the output list has pairing at least one, strictly above one if both are nonroots. Any squared-norm-two nonroot uses at least one nonroot point in its representation by strict convexity. Thus two such contacts with the same $D$ would have pairing above one, violating separation.

All extra contacts at the site have violation sets contained in the same at most $k$ omissions. At most one can have size $k$. Two distinct sets of size $k-1$ would share $k-2$ roots.

* In dimension five the checker finds a single dominant possibility of size three. It generates that set's Weyl orbit by reflections and verifies that two distinct images share at most one member.
* In dimensions six and seven the checker verifies that every root outside a surviving $(k-1)$-set is adjacent to fewer than $k-2$ of its members.
* In dimension seven every surviving size-six case forces a vertex $w$ with $\langle w,r\rangle=3/2$ on the six-set. Two such contacts must share at least four violations. For four shared roots the contacts have equal projection $6/\sqrt{20}$ on the unit direction of the sum of those four roots. Their pairing is then at least $2\cdot6^2/20-2>1$.

This proves both assertions about extra contacts.

### Comparing the two frames

Suppose $p$ selects $q$, and set $p=0,q=r\in R$ in the first frame. At $q$ we see the contacts $-r$ and $s-r$ for every selected neighbor $s$ of $r$ in the first root graph. The neighbors occur in pairs $s,r-s$. Write $h=2,2,3$ for the respective extra contact bounds. If $-r$ were an extra contact, at most $h-1$ of the $s-r$ contacts could be extra. Since $k+h-1<d/2$, some complete pair would belong to the second root system. The pair has pairing $-1$ so its sum $-r$ would belong too. Thus $-r$ is a root, and $q$ selects $p$.

Knowing $r$, either member of a pair of adjacent directions gives both by reflection and negation. Let $f$ count whole pairs around $r$ in the first frame which are not in the second root system. The reverse count agrees by common degree and central symmetry. Of the $2f$ directions at the first site at least $2f-h$ are omitted, since each present direction there gives an extra contact at the second site. Thus $2f\le k+h$. In dimensions five and six equality is impossible. Indeed equality requires two extras at both ends, hence pairwise nonnegative omissions. But then the $k$ omissions among the $f$ pairs would have to be drawn at most one per pair, and $k>f$ in either equality case.

The checker fixes $r$ by transitivity, discards any $1,3,5$ pairs respectively, and verifies that the surviving pairs and $r$ generate $R$ under reflections. The numbers of cases are $6,120,4368$. This proves agreement except possibly in dimension five when $f=2$.

### The remaining five-dimensional comparison

Write $D_5=\{\pm e_i\pm e_j:i<j\}$, with $r=e_1+e_2$. The pairs are $\{e_1+\sigma e_j,e_2-\sigma e_j\}$, for $3\le j\le5$ and $\sigma=\pm1$. If the four surviving pairs use all three indices $j$, they generate $D_5$. Indeed one index occurs with both signs. The two signs together with $r$ generate the full $D_3$ on those coordinates (differences already give $e_1-e_2$). Its reflections include permutations and even sign changes. Thus either sign for a new index along one old coordinate generates all its pairs with old coordinates, and their differences supply the remaining roots.

Hence in a disagreement the surviving pairs use exactly two indices, generating the coordinate $D_4$ on the first four coordinates after renaming. The reverse description gives the same common $D_4$ since the comparison list is the same up to signs. Any further common root would generate $D_5$ with it. With $e_5$ normal to this common hyperplane, the other system's exterior roots have form $u\pm e_5$ with $u$ a unit vector pairing integrally with $D_4$. Its coordinates are all integral or all half-integral by the roots $e_i\pm e_j$. Integral coordinates would give a further common root, so $u$ has four entries $\pm1/2$.

An exterior contact from this other frame would force omission of the four roots $\operatorname{sign}(u_i)e_i\pm e_5$ with the same normal sign as the contact. This is a clique identifying the contact uniquely, so at most one exterior contact from the other frame is possible at either site. In fact there are none. Otherwise the resulting clique of omissions could suppress at most one member of each of the two exterior pairs, leaving at least two exterior contacts at the opposite site.

Consequently any disagreement requires **all four** exterior directions adjacent to the step to be omitted at both ends. At $p$ these are $e_1\pm e_5,e_2\pm e_5$. Now take $s=e_1+e_3$, present and selected at both ends since both omit only the four exterior directions. Of the four omissions at $p$ only two are adjacent to $s$. Likewise at $q$ only two omissions are adjacent to $s-r=-e_2+e_3$. Neither comparison with the site $s$ can disagree, a contradiction.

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

There are three alternatives, up to Weyl action. The table uses fundamental weights $\omega_i$ (the coordinate unit vectors in simple-pairing coordinates).

| Type | Vector in 5D | Vector in 6D | Vector in 7D |
|---|---|---|---|
| Cross, $\lambda$ | $\omega_4+\omega_5$ | $\omega_1+\omega_6$ | $\omega_6$ |
| Triangle, $b$ | – | $\omega_4$ | $\omega_3$ |
| Cluster, $v$ | $\omega_1,\omega_4,\omega_5$ | $\omega_1,\omega_6$ | $\omega_7$ |

* In the cross case $w=\lambda$ is a lattice vector of squared norm four, $x=\lambda/2$, and $D=Z(\lambda)$ has size $2n-4$. The site has at least $2n-2$ nearest lattice positions. Relative to $z$ these include $0,\lambda$ and every root in $D$, all at distance one since $\langle r,\lambda\rangle=2$ on $D$ by integrality and Cauchy–Schwarz.
* In the triangle case $w=b$ has squared norm six, $x=b/3$ and $D=Z(b)$. Two roots pair to three with $b$ and thus also give nearest positions.
* In the cluster case the closure of $D$ under marking contains $X(v)=\{r\in R:\langle v,r\rangle=1\}$, and
$$
 \|x-v/2\|^2<1/2,\qquad \|x-v\|^2<\|v\|^2. \tag{2}
$$

To check this, run the chamber enumeration above stopping only at spreading sets. In $Q_D$ test the strictly convex function $\|w\|^2-2\langle w,\theta\rangle$ where $\theta$ is the highest root. If bounded with no nonzero vertex giving a nonnegative value, (1) is impossible. When the only such vertex is the indicated $\lambda$ or $b$ giving equality, strict convexity forces exactly that vector. This test can overcount sets because $Z(w)$ is then fixed.

In all remaining cases including unbounded polyhedra, the checker finds a listed $v$ with $X(v)$ in the closure and proves (2). Here $x$ is dominant since $w$ is, so $x$ lies in the simplex of corners $0,\omega_i/m_i$ where $m_i$ are the simple coefficients of $\theta$. For any positive root $r$ outside $D$ one has $\|x\|^2-2\langle x,r\rangle\ge0$. Use this convex function in the cut of §1 on that simplex. The checker tries maximal such $r$ and accepts when the cut list proves the first inequality of (2) everywhere and the second on all nonzero list points. Convexity gives both for every possible $x\ne0$. The numbers of visited sets are $45,95,146$ including stopped sets. The largest certified upper bounds for the first squared distance in (2) are $25/64,13/27,1307/2888$ respectively.

### Compatibility checks and clusters

At one vacancy two forced mark sets must have nonspreading union. Generate all Weyl images of the listed vectors and their sets $Z(\lambda),Z(b),X(v)$. Fixing the first by symmetry and testing all second sets, the checker verifies these implications.

* A triangle set is compatible only with itself and identifies $b$ uniquely.
* Two compatible cluster sets coincide, with the same $v$. A compatible cross set is contained in the cluster set and $\langle\lambda,v\rangle=2$. In particular such a cross displacement $x=\lambda/2$ satisfies (2) as well.
* Two compatible cross sets for $\lambda,\lambda'$ with $\langle\lambda,\lambda'\rangle\le0$ require dimension six or seven and $\lambda'=-\lambda$.

For each listed cluster vector $v$ put $g=\|v\|^2$. If $X(v)$ is marked about $z$, all positions in
$$
 z+K(v),\qquad K(v)=\{v-u: u\in Wv\},
$$
are vacant, where $W$ is the Weyl group. Indeed the checker forms these lattice vectors, starting with $0$ and $X(v)$ vacant, then marking each position adjacent to more than $k$ already vacant ones. This exhausts $K(v)$. At every $c\in K(v)$ the root directions to its neighbors in the cluster are precisely $X(v-c)$. Consequently every off-lattice site with nearest position $z+c$ satisfies (2) in its displacement from $z+c$ with $v-c$ in place of $v$ by compatibility.

## 3. Collisions and an unused lattice position

**Collision rule.** If distinct packing sites share a nearest lattice position $z$, both are off the lattice by separation. A triangle case is impossible by compatibility and uniqueness of its vector. Neither site can be a cluster case, since (2) and compatibility would put both in the same open ball of radius $1/\sqrt2$. Two cross sites require $\langle\lambda,\lambda'\rangle\le0$ by separation. Thus they are opposite cross sites about $z$ in dimension six or seven, and no third is possible.

The graph assigning each site to its possible nearest positions admits an injection. In a finite inclusion-minimal Hall violation every available position must have at least two incident sites from the violating set, since a site with a private position could be removed. Each site would then have at least ten choices and each position at most two claimants, impossible by counting. Finite Hall matching and a diagonal subsequence give an injection for the countable set. The displacement is bounded by $\sqrt G$, proving upper number density at most $1/V_0$. Together with §2 this excludes two components of selected edges. Hence all of $A$ belongs to one component and uses this lattice.

**Unused position rule.** For any injective nearest assignment, within distance 42 of the assigned position of every off-lattice site there is an unassigned position.

In the triangle case or five-dimensional cross case the other nearest positions cannot be shared, by the collision rule and the distance in the triangle case. For a cross site $y$ in dimensions six or seven with no such unused position, follow all its other nearest positions to their assignees. There are at least nine and they are again cross sites by the collision rule. Repeat for 20 steps. All required positions are within 42 of the starting assigned position since each step between sites has length two. Each site has at most one predecessor (the other claimant of its assigned position), so there are at least $9^{20}$ distinct endpoints at depth 20 by tracing paths backwards. Yet the packing bound in radius 40 about $y$ gives at most $(1+40\sqrt2)^7<9^{20}$ sites.

In the cluster case, if every position of the forced cluster $z+K(v)$ had an assignee, there would be $|K(v)|$ separated sites in the closed ball of radius $\sqrt g$ about $z+v$, at least one strictly inside. Indeed any assignee at its own lattice site is on the boundary and any off-lattice assignee is strictly inside by (2) at that vertex. This is impossible by the next spherical bounds.

Normalize radii to unit directions about the ball center. No site is at the center since $\sqrt g<\sqrt2$. The pairings are at most $1-1/g$, strictly so when either radius is below $\sqrt g$, because $(a^2+b^2-2)/(2ab)$ increases in either positive radius up to $\sqrt g$. Use the following polynomials, nonpositive on $[-1,1-1/g]$.

| $n$ | $g$ | Cluster size | $f(t)$ | $f_0$ |
|---:|---:|---:|---|---:|
| 5 | 1 | 10 | $t(t+1)$ | $1/5$ |
| 5 | $5/4$ | 16 | $(t+3/5)^2(t-1/5)$ | $16/125$ |
| 6 | $4/3$ | 27 | $(t+1/2)^2(t-1/4)$ | $1/16$ |
| 7 | $3/2$ | 56 | $(t+1)(t+1/3)^2(t-1/3)$ | $8/189$ |

For $m$ directions write $S_j$ for the sum of $j$-th powers of all ordered pairings. These are squared norms of sums of tensor powers. One has
$$
 S_2\ge m^2/n,\qquad S_3\ge 3S_1/(n+2),\qquad S_4\ge 3m^2/(n(n+2)).
$$
The first follows by trace. For the second project onto the tensor $u_i\delta_{jk}+u_j\delta_{ik}+u_k\delta_{ij}$ for $u$ the sum of the directions. Its squared norm is $3(n+2)\|u\|^2$ and the pairing with the sum of third powers is $3\|u\|^2$. For the last use the sum of the three pairwise products of Kronecker deltas on four indices, of squared norm $3n(n+2)$ and pairing $3m$ with the sum of fourth powers.

Expanding the polynomials gives $m^2f_0\le\sum f\le m f(1)$ in each case, with equality forcing $S_1=0$. In particular the last polynomial expands to $t^4+4t^3/3+2t^2/9-4t/27-1/27$, so its negative linear coefficient is covered by the cubic estimate. At $m=|K(v)|=f(1)/f_0$ all distinct pairings are zeros of $f$. An interior site's direction could pair with others only at zeros strictly below $1-1/g$. Even the largest of these smaller zeros is less than $-1/(m-1)$, contradicting zero row sum. This proves the unused position rule.

## 4. Stability of nearest assignment

We give details since exact lattice containment fails. All limits below are local limits of point sets with labels. Existence of subsequences follows from separation, bounded local counts and diagonal extraction on growing balls, retaining orthogonal frames at colored sites. Sites at bounded distance persist after subsequence extraction. Color exactly $A$.

First, there is a constant $\eta>0$ such that in every exact configuration as above, with its aligned lattice, the following hold. Call a position $s$-near for a site if its distance is at most the minimum distance to the lattice plus $s$.

1. No position is $\eta$-near for three sites.
2. If a nearest position of $y$ is $\eta$-near for a different site, then $y$ has at least ten exact nearest positions.

Otherwise use a sequence with $\eta\to0$, placing the position at zero and the colored lattice in fixed coordinates. Every lattice position lies in or adjacent to $A$, so a nonempty colored exact limit persists. The first assertion follows from the collision rule. For the second, the limiting pair must be opposite cross sites. For large indices the marks $Z(\lambda)$ and $Z(-\lambda)$ at zero are all forced by strict distance below $\sqrt2$ to the corresponding sites. The site with nearest position zero cannot be a triangle case by compatibility. A cluster case would require both opposite cross sets to lie in the same $X(v)$, impossible since they contain opposite roots. Thus the site is cross with at least ten nearest positions, proving the second assertion.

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
