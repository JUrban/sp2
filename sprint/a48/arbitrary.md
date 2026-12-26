# Explicit tolerances for four, six and eight omissions

Use the hypotheses and notation of [the extended incomplete-star theorem](../a11/extension.md). The following is an explicit version with deliberately loose constants.

**Theorem.** Suppose a packing $Y$ of minimum separation $\sqrt2$ contains a nonempty subset $A$ such that at every $p\in A$, in a frame $U_p$ of its choice, there are distinct selected neighbors in $A$ to error at most $\xi=10^{-3000}$ at all but $k$ of the prescribed root positions. Then the upper number density of the whole packing is at most the value in the table. The bound is attained by the root lattice, with uniqueness up to isometry for periodic equality. The [average error estimate](../a11/average.md) holds with coefficient $10^{-26}$.

| System | $N$ | $d$ | $k$ | Required neighbors | Number density |
|---|---:|---:|---:|---:|---:|
| $D_5$ | 40 | 12 | 4 | 36 | $1/2$ |
| $E_6$ | 72 | 20 | 6 | 66 | $1/\sqrt3$ |
| $E_7$ | 126 | 32 | 8 | 118 | $1/\sqrt2$ |

This argument retains the chamber, reflection, compatibility, cluster and polynomial tests of the [earlier proof](../a11/extension.md). Its new inputs are the [rational margin checks](margins.py), [bounded chart construction](cross.md) and perturbation estimates below. Here $G=5/4,4/3,3/2$ is the squared root polar radius, $V_0=2,\sqrt3,\sqrt2$ is the volume per lattice site, and $Z(w)$ denotes roots pairing strictly above one with $w$.

## 1. Approximate extra contacts

Use $\rho=10^{-3000}$ or $10^{-1400}$ and $\sigma=10^{50}\sqrt\rho$. At any member of $A$ call another packing site exceptional at this scale if it is within $\sqrt2+2\rho$ and its displacement is farther than $\sigma$ from every ideal root. There are at most $h=2,2,3$ such sites respectively. In dimensions five and six, if there are two, exactly $k$ labels were omitted and their pairings are all nonnegative.

Here are details justifying the needed quantitative version of the earlier extra contact test. At a site in its frame, the vector $w=y/(1+5\rho)$ of a possible exceptional displacement $y$ satisfies
$$
 \|w\|^2\ge2-20\rho,\qquad D=Z(w)\subseteq\{\text{omitted labels}\}
$$
by separation from the selected neighbors. Indeed for any selected ideal root $r$, $\|y-r\|\ge\sqrt2-\xi$ since $y$ is exceptional, so
$$
 \langle y,r\rangle\le\|y\|^2/2+\sqrt2\xi\le1+3\sqrt2\rho+2\rho^2<1+5\rho.
$$
Fold into the dominant chamber and use the polytope $Q_D$ of the earlier proof. Put $\mu=10^{-8}$. The checker enumerates all these upward closed $D$ of size at most $k$. All relevant contact polytopes below have vertices of norm at most ten, and all strictly negative vertex differences $\|v\|^2-2$ used for exclusion have magnitude at least $\mu$.

* If the vertices of $Q_D$ have squared norm at most two, one vertex $z$ has squared norm exactly two and distance at most $\sqrt{20\rho}$ from $w$. Indeed the barycentric mean of $2-\|v\|^2+\|v-w\|^2$ is $2-\|w\|^2$. The vertex cannot be a root. Use $D'=Z(z)\subseteq D$ as the assigned violation set. The checker verifies this set survives the earlier exact contact test, and that each violated pairing at $z$ is at least $1+\mu$.
* Otherwise put $D'=D$, also a surviving set. Every seven-dimensional case of size six is of the first kind, with all six pairings at $z$ equal to $3/2$.

For each assigned set $D'$ now use the full polytope with pairings at least one on $D'$ and at most one elsewhere, dropping chamber constraints. Apply the earlier simplex cut with values $f(v)=\|v\|^2-2$ at the vertices, giving a convex hull of a list $W$. In the first case $z$ already lies in this hull. In the second case there is a $z$ in the hull within $10^{12}\rho$ of $y$. Indeed $w$ belongs to the polytope and has a convex decomposition with average $f$ at least $-20\rho$. If needed, mix in at most $20\rho/\mu$ weight of a vertex with positive $f$ to make the mean nonnegative. When no such vertex exists, the total weight on negative vertices is at most $20\rho/\mu$ and may instead be moved to a zero vertex. Such a vertex then exists by the gap. These changes and rescaling cost at most $20\cdot20\rho/\mu+10\rho$ in distance.

The checker verifies that all pairings in $W$ are at least one, and pairings of two nonroots are at least $1+\mu$. These full-polytope lists transport by Weyl symmetry, including between different representatives of the same assigned set, since all vertices and crossing pairs are used. Thus two exceptional sites sharing $D'$ in the original coordinates are impossible, as follows.

Let $u$ be the weight outside the roots in a convex decomposition of $z$ over $W$, and $m$ the largest weight on a root. If $u<1/2$, the variance of the combination is at least $(1-u)(1-u-m)$ by root spacing. It is at most $100u+e$ with $e=0$ in the first case and $e=10^{13}\rho$ in the second, by the lower bound on $\|z\|^2$. Thus $1-m\le201u+2e$, so $z$ is within $20(201u+2e)$ of a root. In the first case $z$ is at least $\mu/\sqrt2$ from every root since at least three labels have pairing at least $1+\mu$. Consequently $u\ge10^{-15}$. In the second case $u\ge10^{-6}\sigma$ since $y$ is exceptional. These bounds are automatic if $u\ge1/2$.

For a pair the pairing of the two comparison points is at least $1+\mu uu'$. But the original displacements have pairing at most $1+6\rho$ by separation. Two second cases give an excess at least $10^{-20}\sigma^2$, larger than the total error $10^{13}\rho$. If either is a first case the excess is at least $10^{-29}\sigma$, larger than $100\sqrt\rho$ bounding the total error, since the first-case comparison point is within $6\sqrt\rho$ of the original displacement. This proves uniqueness per assigned violation set.

The remaining counting argument of [the exact proof](../a11/extension.md), §1, now applies to the assigned subsets of the omitted labels, without any requirement that every omitted label be an actual violation. In particular two distinct seven-dimensional size-six cases would share at least four violations. The two comparison points would both have projection $6/\sqrt{20}$ along the normalized sum of four of those roots, forcing pairing at least $1.6$ and violating separation even with the stated errors. The exact restrictions on size $k-1$ sets and nonnegative pairings at size $k$ give both assertions of this section.

## 2. Agreement across selected edges

At a selected step $p\to q$ write $p=0$, $q=r+e$ in the first frame $R$ with $\|e\|\le\xi$. Denote the other root system by $S$. Use subscripts 1 and 2 for the scales of §1 in increasing order.

At $q$ the reverse step and shared sites for each selected label adjacent to $r$ are within $\sqrt2+2\rho_1$. Thus there is $s_0\in S$ within $3\sigma_1$ of $-r$. Indeed if the reverse step is exceptional, at most $h-1$ shared sites are exceptional. Since $k+h-1<d/2$ one entire pair from $s,r-s$ has matches in $S$. Their pairing is $-1$ by integrality and their sum supplies the match to the reverse step.

Gather **all** pairs of labels from $R,S$ within $10\sigma_2$ of each other. These paired lists have identical Gram matrices by integrality. There exists an orthogonal $U$ carrying each matched vector of $S$ to its partner in $R$ with $\|U-I\|\le10^6\sigma_2$. To check the bound, take a basis of the matched span from at most seven independent vectors of $S$. Its Gram determinant is a positive integer and the trace twice the rank. The least singular value of the basis matrix is above $1/100$ by the arithmetic-geometric mean inequality. Thus the induced isometry on this span differs from the identity by at most $3000\sigma_2$. Map an orthonormal basis successively to its desired images, rotating in the orthogonal complement of the previous images. Each rotation can have operator difference from identity equal to the current distance of the two unit vectors. In dimension one the same statement holds with a sign change. The accumulated bound after $j$ steps is at most $(2^j-1)3000\sigma_2$.

The systems $R$ and $S'=US$ now share $r=-Us_0$. Around $r$ their noncommon neighboring directions come in $f$ whole pairs on each side as in the exact proof. Each selected noncommon neighbor $s$ at $p$ yields an exceptional site at $q$ at scale 2, since $s-r$ is noncommon and therefore farther than $10\sigma_2$ from $S$. Conversely a selected neighbor $v\in S$ of $s_0$ with $Uv$ noncommon gives a displacement at $p$ within $3\sigma_1+2\xi$ of $v-s_0$. This last root has $U$-image outside $R$, hence it is farther than $10\sigma_2$ from $R$. These sites are within $\sqrt2+2\rho_2$ since $\sigma_1=10^{-1450}$.

Thus $2f\le k+h$. In dimensions five and six equality would use two exceptional sites at both ends, with all $k$ omitted labels in the $f$ pairs at each. This violates nonnegative pairings of omissions since $k>f$. The [reflection tests](../a11/extension.md) leave only the possible disagreement in dimension five with $f=2$.

In this last case the exact common hyperplane argument applies to $R,S'$. They share a coordinate $D_4$ containing $r=e_1+e_2$, with the other system's exterior roots $u\pm e_5$ where each entry of $u$ is $\pm1/2$. A selected noncommon adjacent label would thus give at the other end a contact within $10^7\sigma_2$ of an exterior root in the alternative frame. This forces omission of all four labels pairing to $3/2$ with that root by the strict distance gap. The clique of four omissions identifies the exterior root, so at most one such selected label from the opposite site can occur. But those omissions leave at least two of the adjacent exterior labels selected, giving a contradiction at the other end. This reasoning is symmetric by using either coordinate $D_5$ frame for the common $D_4$.

Hence a disagreement in this comparison requires all four adjacent exterior directions omitted at each end. Use the intermediate label $s=e_1+e_3$ as in the exact argument. Both $s$ at $p$ and $s-r$ at $q$ in the corrected frame $S'$ are selected, giving the same actual site by separation. Only two omissions at each source are adjacent to its step toward this site. Applying the preceding dichotomy to each of those two selected edges excludes disagreement on either. Aligning via the intermediate site proves the following bound in all cases. Across a selected edge the frames can be relabeled to differ in operator norm by at most
$$
 \alpha=10^{-640}.
$$
Indeed $2\cdot10^6\sigma_2<\alpha$.

## 3. A reference set

Use [the bounded chart argument](cross.md), §2, with the following constants. Take $D_0=10^8$ selected steps, $M=3\cdot10^7$ and local label error $\delta=10^{-600}$. The path error $D_0\xi+\sqrt2\binom{D_0}2\alpha$ and frame drift $D_0\alpha$ are below $10^{-620}$. Spread absences in a vacancy shell at threshold $k$, since a potential occupied site already lacks the vacancy. A closed graph neighborhood spreads by [the exact check](margins.py) in at most $N\le126$ rounds. Hence a position within 600 of an anchor is reached or adjacent to a reached site at depth $M$, since $126\cdot600^2/2<M$. In particular every point lies within three of $A$.

For two anchors at distance at most 100 count reached sites of each chart in the same ball of radius 503 about the first. Each initially considered lattice position in radius 500 absent at depth $M+2$ has at least $d-k+2$ reached neighbors at depth $M+1$, and each of these accounts for at most $k$ absences. Thus the two charts intersect by the same integration bound, since in each row
$$
 2\frac{d-k+2}{d+2}\frac{(498/504)^n}{V_0}>
 \frac{n+2}{2\operatorname{vol}(B_1)}.
$$
This follows by substitution using $\pi>3.14$. The common site gives frame agreement to $2\cdot10^{-620}$ and translation agreement modulo lattice labels to $10^{-616}$.

Take a maximal one-separated subset $\Gamma$ of the candidate positions $p+U_p v$ with $p\in A$, $v$ a lattice vector of length at most ten, including $A$. As in the chart proof, every member of $\Gamma$ within 80 of an anchor has an injective lattice label in that chart to error $\delta$. All positions within 70 are represented. Every point lies within $\sqrt G+\delta$ of $\Gamma$. A label is vacant if its representative is outside $A$. Within 50 the threshold-$k$ vacancy rule holds exactly on labels, and every vacancy has an occupied neighbor. A vacancy's set of vacant root neighbors therefore cannot spread. For each collision or cluster below take a single chart about an anchor within three of the initial packing site. All sites and positions in that comparison, including the other claimants and cluster assignees, lie within ten of this anchor. At later branching steps one may choose a new chart since links and assignments are defined by actual distances to the same set $\Gamma$.

## 4. Quantitative classification at a nearby position

Let $s=10^{-110}$. Link every site to the members of $\Gamma$ at distance at most its minimum distance to $\Gamma$ plus $s$. For such a link take $z$ the reference label and $x$ the displacement of the site from $z$ in a chart as above. Write $s'=0$ for an actual nearest choice, otherwise $s'=s$. We need the classification only when $\|x\|\ge10^{-75}$. The representative of $z$ is then vacant by separation. Put
$$
 u=s'+\delta,\qquad w=\frac{2x}{\|x\|^2+10\delta},\qquad D=Z(w).
$$
All labels in $D$ are vacant directions since they give squared distances below $2-10\delta$ to the ideal positions. Also $\langle x,r\rangle\le1+10u$ for all roots by comparison with the neighboring representatives. Thus $x'=x/(1+10u)$ lies in the lattice cell. Fold into the dominant chamber.

For this nonspreading set $D$ the [margin checker](margins.py) proves one of two alternatives.

**Extremal vertices.** The polytope $Q_D$ is bounded with vertex norms at most ten. At each vertex $v$ the value
$$
 F(v)=\|v\|^2-2\langle v,\theta\rangle
$$
is at most $-\mu$ or zero, with equality only at zero or at a listed cross or triangle vector $\lambda,b$ from [the exact classification](../a11/extension.md), §2. Here $\theta$ is the highest root. Since $w\in Q_D$, $\|x\|\ge0.01$ by the formula for $w$ and the assumed lower bound on $\|x\|$. We have
$$
 F(w)\ge-\frac{40\delta}{(\|x\|^2+10\delta)^2}
         -\frac{40u}{\|x\|^2+10\delta}\ge-10^{11}u.
$$
As in §1, the variance identity gives a zero-value vertex within $\sqrt{10^{11}u}$ of $w$, necessarily nonzero since $\|x\|\le\sqrt G+s+2\delta$. Inverting, $x$ differs from $\lambda/2$ or $b/3$ by less than $10^{-45}$, and by less than $10^{-280}$ for an actual nearest choice. Indeed $2w/\|w\|^2$ differs from $x$ by $10\delta/\|x\|$ and inversion scales pairwise distances by $2/(\|w\|\|v\|)$. The corresponding $Z(\lambda)$ or $Z(b)$ is contained in $D$ by the vertex inequalities.

**Cluster.** Otherwise the checker finds a listed $v$ with $X(v)=\{r:\langle v,r\rangle=1\}$ included in the spreading closure of $D$. It uses the simplex of the dominant lattice cell with the earlier cut $f(t)=\|t\|^2-2\langle t,r\rangle$ for a root $r$ outside $D$. The output points $t$ satisfy
$$
 \|t-v/2\|^2\le1/2-\mu,\qquad
 \|t-v\|^2\le\|v\|^2-\mu\quad(t\ne0),
$$
with the first inequality checked also at zero. In a barycentric decomposition of $x'$ the mean of $f$ is at least $f(x')\ge-100u$ by the choice of $D$. All strictly negative corner values are at most $-\mu$. Moving at most $100u/\mu$ weight from negative corners to zero gives a point in the cut hull within $10^{11}u$ of $x$. Its weight on nonzero list points is at least half its norm, since all list points have norm below two. Therefore
$$
 \|x-v/2\|^2\le1/2-10^{-9},\qquad
 \|x-v\|^2\le\|v\|^2-10^{-9}\|x\|. \tag{1}
$$
Indeed the squared-distance errors are below $10^{12}u$ and $\|x\|\ge10^{-75}$.

## 5. Injective assignment and unused positions

Two sites linked to the same position each have displacement norm above $0.1$ from its label by separation. The [compatibility tests](../a11/extension.md) apply directly to the forced mark sets because the vacancy rule on labels is exact. A triangle can coexist only with the same triangle vector, impossible by separation. A cluster can coexist only with the same cluster or a cross with $\langle\lambda,v\rangle=2$. Such a cross also satisfies (1), since its ideal squared distances are $\|v\|^2/4$ and $\|v\|^2-1$. Thus both sites would lie in one open ball of radius $1/\sqrt2$. Two cross sites require $\langle\lambda,\lambda'\rangle\le0$ by integrality, separation and the $10^{-45}$ accuracy. The compatibility tests leave only opposite cross sites in dimension six or seven, with no third claimant possible.

If a site's actual nearest position is shared in this graph, the site has a cross label there. The $10^{-280}$ accuracy of an actual nearest choice ensures that all $2n-2$ positions from the cross calculation are linked. Indeed the ideal distances to $z,z+\lambda$ and $z+r$ for $r\in Z(\lambda)$ are all one and the comparison errors are much smaller than $s$. Hence the minimal Hall violation argument of [the extension](../a11/extension.md) gives an injection using the links. In a finite minimal violation every linked position is shared there, so each site would have at least ten choices but every position at most two claimants. The countable result follows by diagonal extraction.

Put $\tau=10^{-32}$. For any site moved by at least $\tau$ by this injection consider an **actual nearest** choice in $\Gamma$, even if different from its assigned position. Its displacement $x$ in this nearest classification has norm at least $\tau/2$.

**Triangle or five-dimensional cross.** In a triangle case there are at least three linked positions at distance within $10^{-270}$ of $\sqrt{2/3}$, by the earlier calculation and nearest accuracy. None can be shared since sharing requires distance within $10^{-44}$ of one. Likewise the alternative nearest positions in a five-dimensional cross case cannot be shared. At least one nearby position is unassigned.

**Cluster.** Use the same set $K(v)$ of $m=10,16,27,56$ positions as in [the exact proof](../a11/extension.md). All are forced vacant relative to $A$, and the corresponding sets $X(v-c)$ are marked at each vertex $z+c$. The site under consideration has squared distance at most $g-10^{-43}$ from $z+v$, where $g=\|v\|^2$, by (1). If every vertex had an assignee, their squared distances would all be at most $g+10^{-73}$. Indeed for displacement below $10^{-75}$ this is immediate. Otherwise apply (1) at that vertex by the compatibility tests. Taking the initial site and enough of these assignees to make $m$ distinct sites gives the contradiction below.

For that contradiction normalize the $m$ sites to unit directions about $z+v$. Every radius exceeds $0.1$ by separation. Their distinct pairings are at most $a+10^{-72}$ for $a=1-1/g$, and at most $a-10^{-45}$ in the row of the initial site. This follows by monotonicity of $(r^2+t^2-2)/(2rt)$ in each positive radius up to the above upper bound. Its derivative in $r^2$ is $(r^2-t^2+2)/(4r^3t)$, above $0.02$ throughout the range. Use the four polynomials and first moment $S_1$ of [the exact cluster proof](../a11/extension.md), §3. They give
$$
 m f(1)+S_1/10\le \sum f(t_{ij})\le m f(1)+20m^2\cdot10^{-72}.
$$
Here $m f(1)=m^2 f_0$ and each polynomial has derivative of magnitude at most 20 on $[-1,1]$. Thus the row sums of the Gram matrix are each bounded in magnitude by $\sqrt{S_1}<10^{-32}$. The initial row must contain an off-diagonal entry at least $-1/5$ since $m\ge10$. At such an entry $f(t)\le-10^{-47}$ from the displayed factorizations in the exact proof. This loss exceeds every possible positive off-diagonal contribution combined, a contradiction.

**Six- or seven-dimensional cross.** If no nearby position is unassigned, follow at least nine linked alternatives to their assignees. Each new site shares its assigned position, hence is within $10^{-44}$ of distance one from it. Its actual nearest choice therefore also permits the classification, and it too has assignment displacement above $\tau$. Use its actual nearest choice at each stage. A cluster or triangle encountered gives an unused position within five of that site, as just proved. Otherwise one can branch for 20 steps. Every step between sites has length below $2.6$. All required positions including any resulting unused one are within 60 of the original assigned position. Every site has at most one predecessor since its assigned position has at most one other claimant. Hence all $9^{20}$ or more endpoints at depth 20 are distinct, exceeding the bound $(1+52\sqrt2)^7$ by disjoint balls.

Thus some unassigned position lies within 60 of every assigned position of displacement at least $\tau$.

## 6. Density

Move just the sites of assignment displacement at least $\tau$ to their positions. The numerical estimates of [the extension proof](../a11/extension.md), §5, now apply directly with local chart error $3\tau$. Indeed any radius-four list uses distinct reference labels and each endpoint is within $\tau+\delta$ of its label. Each moved site is within 61 of a missing-star site, following a shortest root path in the local chart to the unassigned position. With an anchor within three, all these labels are within 70 and represented. The path stays within the endpoint radius by nonnegative pairings of steps, and the first missing position yields a missing prescribed neighbor by the distance gap. Thus all endpoints of too-close pairs are within 63 of missing-star sites. The packing count $(1+63/0.7)^7<10^{14}$ still gives the same loss bound. Movement is below three, so the [average estimate](../a11/average.md), density conclusion and equality characterization follow unchanged.

For the additional checks run `PYTHONPATH=. venv/bin/python sprint/a48/margins.py` from the repository root with assertions, SymPy and pplpy. See [the recorded output](margins.log). The proof also uses `sprint/a11/extension.py`, `sprint/a11/rigid.py` and the linked earlier arguments.
