# Numerical tolerances in dimensions five through seven

Keep separation $\sqrt2$ and the notation of [incomplete stars](../../geometry/incomplete.md) and [stability](../../geometry/stability.md). A selected root neighbor differs from its ideal displacement in some orthogonal frame by at most the tolerance. Frames may vary independently at every site. Each of the next two hypotheses suffices for the sharp upper number density and periodic equality characterization.

* **Incomplete stars at tolerance $10^{-31}$.** There is a nonempty subset $A$ of packing sites, each with at least $N-k$ selected neighbors in $A$.
* **Defects at tolerance $10^{-36}$.** Call a site good if it has all $N$ selected neighbors in the packing. There is a pair of good sites within $3/2$ of each other and each site that is not good (a defect) has at most $B$ defects within $3/2$, excluding itself. Alternatively require just one good site and replace $B$ by $d-1$.

| System | $N$ | $k$ | $d$ | $B$ | Sharp upper number density |
|---|---:|---:|---:|---:|---:|
| $D_5$ | 40 | 2 | 12 | 16 | $1/2$ |
| $E_6$ | 72 | 4 | 20 | 28 | $1/\sqrt3$ |
| $E_7$ | 126 | 5 | 32 | 46 | $1/\sqrt2$ |

Among periodic packings equality forces the root lattice up to isometry. The tolerances are sufficient and have not been optimized. The [exact containment thresholds](sharp.md) concern zero error.

## Quantitative shell facts

Use $R$ for the roots, $\Lambda$ for their lattice and $P$ for the lattice Voronoi cell. Write $N[j]$ for the closed neighborhood of $j$ in the root graph. Spreading at threshold $k$ means marking all roots eventually by synchronously marking every root with at least $k$ marked neighbors. Put $Z(w)=\{r\in R:\langle r,w\rangle>1\}$. The following refinements of the [two finite shell tests](../../geometry/incomplete.md) use the dominant chamber, where $\theta$ is the highest root.

1. If $|Z(w)|\le k$, the dominant representative of $w$ is a convex combination of $\theta$ and points of squared norm at most $15/8$.
2. If $Z(w)$ does not spread in four rounds, then
$$
 \|w\|^2\le (7/4) \max_{r\in R}\langle w,r\rangle .
$$
3. At threshold $k$, $N[j]$ spreads in at most three rounds. At threshold two any pair of distinct nonopposite roots spreads in at most five rounds.

For (1) and (2) [the checker](gaps.py) visits the same upward closed sets of positive roots as the previous proof. A possible $Z(w)$ omitted by the stopping rule either has size above $k$ in (1), or contains a set spreading in at most four rounds in (2). For each remaining set $D$ it checks all vertices of the bounded polytope defined by the dominant chamber and $\langle w,r\rangle\le1$ for positive roots outside $D$. It suffices to keep the maximal such roots. The maxima of the squared norm off $\theta$ in (1) are $3/2,11/6,15/8$. The maxima of $\|w\|^2/(2\langle w,\theta\rangle)$ over nonzero vertices in (2) are $5/8,5/6,7/8$. Convexity gives the claimed bounds. The graph checks in (3) fix one root by transitivity. See [the recorded output](gaps.log).

## From approximate contacts to compatible frames

Use tolerance $0<\epsilon\le10^{-31}$. At any site with at most $k$ omissions, every other packing site at distance at most $\sqrt2+2\epsilon$ has displacement within $500\epsilon$ of some root in its frame. For an unselected site with displacement $y$, separation from each selected site gives
$$
 \langle y,r\rangle\le \|y\|^2/2+\sqrt2\epsilon\le 1+5\epsilon
$$
for the selected ideal roots, by $\|y-r\|\ge\sqrt2-\epsilon$. Apply (1) to $w=y/(1+5\epsilon)$. Since $\|w\|^2\ge2/(1+5\epsilon)^2$, convexity bounds the weight away from $\theta$ by $160\epsilon$. The diameter bound $2\sqrt2$ and rescaling give the claim.

Across any selected edge between sites having such stars the second frame can be relabeled by an automorphism of $R$ to differ from the first by operator norm at most $15000\epsilon$. In first-frame coordinates let $r$ be the step. The reverse step and shared sites give second-frame roots within $502\epsilon$ of $-r$ and the vectors $s-r$ for every selected $s$ adjacent to $r$. These ideal vectors generate $R$ by reflections. Indeed the adjacent $s$ occur in pairs $s,r-s$, at most $\lfloor k/2\rfloor$ whole pairs are lost, and one representative suffices given $-r$, as in [the reflection check](../../geometry/check_incomplete.py).

The matched root pairings are integral and differ by less than one, hence agree. The orthogonal map carrying the ideal comparison list onto its matches therefore carries the entire root set onto the second root set. To bound its deviation from the identity, choose $n$ independent comparison roots as columns of a matrix $C$. Its Gram determinant is at least the lattice determinant squared, hence at least two. The trace is $2n$, so the least squared singular value is at least $2((n-1)/(2n))^{n-1}>1/100$ by the arithmetic-geometric mean inequality. The claimed bound follows from $10\sqrt n\cdot502<15000$.

For full stars, every site within $3/2$ is selected. Otherwise separation gives $\|y\|/\sqrt G\le\|y\|^2/2+\sqrt2\epsilon$ by the polar radius $\sqrt G\le\sqrt{3/2}$, impossible for $\sqrt2\le\|y\|\le3/2$. Thus the full-star alignment bound across any such edge improves to $100\epsilon$ using $3\epsilon$ instead of $502\epsilon$.

## Bounded charts for incomplete stars

Start at any $a\in A$ with its chosen frame as coordinates. Follow arbitrary selected edges within $A$, aligning frames successively. Every path of length at most 110 ends within
$$
 \Delta=2\cdot10^8\epsilon
$$
of its ideal lattice endpoint, by summing $\epsilon+15000j\sqrt2\epsilon$ at steps $j+1$. Any two such paths have identical actual endpoints exactly when their ideal endpoints coincide, by separation in both sets. Let $T_m$ consist of the ideal endpoints at depth at most $m$. Every member of $T_m$ has at least $N-k$ root neighbors in $T_{m+1}$ when $m<110$.

If $z\notin T_{m+h}$ and a set of positions $z+r$ is absent at that depth, each round of threshold-$k$ spreading at $z$ gives positions absent at the preceding depth. Indeed the center $z$ already counts as an omission. In particular if $z$ is equal or adjacent to a member of $T_m$, each lattice neighbor $t$ of $z$ is equal or adjacent to a member of $T_{m+3}$, provided $m+3\le110$. Otherwise $z$ is absent at depth $m+3$, and the entire closed neighborhood of $t-z$ is absent in the shell there. Fact (3) contradicts the member of $T_m$.

For any point within seven of $a$ take a nearest lattice position $z$. Its norm is at most $7+\sqrt{3/2}$, so a shortest root sum has at most 34 terms, by the nonnegative-pairing argument in [the cell proof](../../geometry/root-cells.md). The last paragraph gives $z$ equal or adjacent to some member of $T_{102}$. In particular **every** point of space is within three of $A$. Otherwise by continuity choose a point at distance exactly three and an attaining anchor $a$. The preceding bound gives distance at most $\sqrt{3/2}+\sqrt2+\Delta<3$.

Now take a packing site $y$ within seven of $a$, written $z+u$ with $u\in P$. If $z\in T_{106}$ then $\|u\|\le\Delta$ by separation. Otherwise for $z+r\in T_{106}$ one has $\|u-r\|\ge\sqrt2-\Delta$. Hence the roots in
$$
 Z\left(2u/(\|u\|^2+3\Delta)\right)
$$
are absent in that shell. They cannot spread in four rounds since $z$ has a neighbor in $T_{102}$. Fact (2) gives
$$
 \|u\|^2\le (7/8)(\|u\|^2+3\Delta)\min(1,\sqrt2\|u\|),
$$
so $\|u\|\le21\sqrt2\Delta\le30\Delta$. These lattice labels are injective by separation. For any packing site $p$, choose an anchor within three and translate the labels by that of $p$. This gives a chart on radius four with error $60\Delta\le10^{-20}$. The [volume estimate](volume.md) with no faulty pairs proves the result.

## Reducing the defect hypothesis to two omissions

Here use $\epsilon=10^{-36}$, and call sites within $3/2$ of one another neighbors. In the one-good-site variant, its selected shell cannot be all defects, since each would have $d$ defect neighbors there. Thus there is a good pair as in the main variant.

Take a connected component $\Omega$ of the good neighbor graph containing an edge. Define $A$ to include $\Omega$ and all defects with two distinct neighbors in $\Omega$ joined within $\Omega$ by a path of at most $N$ edges. We prove that $A$ meets the incomplete-star hypothesis with at most two omissions and tolerance $10^5\epsilon$.

**A defect $p\in A$.** Use one of its two witnessing good neighbors as the initial frame. Align the other along the given path. Both see $p$ in their full stars and so lie at distinct root labels about $p$ to error at most $(1+100N\sqrt2)\epsilon$. Starting with these good labels $T$, force every position of $N[T]=\bigcup_{j\in T}N[j]$ about $p$ using the stars at $T$. Add every good site thus obtained to $T$, aligning it along the forcing edge, and repeat until stable.

For details on the errors, all frame paths to members of $T$ have length at most $2N$ since each new label is added just once. The position error for an aligned good member is at most $(1+200N\sqrt2)\epsilon$ by using its reverse step to $p$. Each newly forced position therefore has error at most twice this, below $10^5\epsilon$. Different labels give different sites and repetitions agree by separation. Every forced site is a neighbor of $p$. When good, its aligned reverse step to $p$ gives the same label by the root spacing. This proves the bounds inductively.

At termination $|N[T]\setminus T|\le B=3d/2-2$ since all those sites are defect neighbors of $p$. Apply the [boundary lemma](../../geometry/crystallization.md). It gives $|R\setminus N[T]|\le1$ and $|N[i]\cup N[j]|\ge 3d/2+1$ for distinct labels. There is a connected component $T_*$ of the induced graph on $T$ such that all but at most one $j\in R$ satisfy
$$
 |N[j]\cap T_*|\ge2. \tag{5}
$$
Indeed, if $z$ is missing from $N[T]$, then $T\subset R\setminus N[z]$ with at most $B-d=d/2-2$ omissions there. Each $j\ne z$ has at least $d/2$ labels of $N[j]$ outside $N[z]$, giving two in $T$. If nothing is missing, two labels each meeting $T$ in at most one member of their closed neighborhoods would require at least $3d/2-1>B$ omissions. In either case there is at most one isolated member of $T$. Two nontrivial components are impossible by applying the boundary lemma to one component, whose external boundary has size at most $B$. If an isolated member $i$ exists, nothing is missing from $N[T]$, and outside $N[i]$ at most $B-d$ labels are absent from $T$. Thus removing $i$ leaves (5) for every $j\ne i$. This proves the claim.

Each label in (5) is forced, and its site lies in $A$. For a defect the two witnesses in $T_*$ are joined by a path of length at most $N$, with every graph edge giving a neighbor pair. Thus at most one root direction fails at $p$.

**A good $p\in\Omega$.** In its selected shell mark every label whose site does not lie in $A$. At least one label is unmarked by the definition of $\Omega$. Each unmarked site has at most one marked graph neighbor. For a good unmarked site this follows since all its graph neighbors are good neighbors in $\Omega$ or have the two adjacent good witnesses consisting of that site and $p$. For an unmarked defect, use its just-proved star with at most one omission. Every graph neighbor is at distance at most $\sqrt2+2\epsilon$ and therefore within $500\cdot10^5\epsilon$ of a root there by the approximate contact bound. By separation each root can account for only one such site, and every selected root already has its site in $A$. Consequently the marks are closed under threshold-two spreading. Fact (3) leaves at most two marks. This completes the reduction.

For the additional finite checks run `PYTHONPATH=. venv/bin/python sprint/a11/gaps.py` and the command in [volume.md](volume.md).
