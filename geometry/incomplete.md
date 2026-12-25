# A subset of incomplete root configurations suffices

Use minimum separation $\sqrt2$. For the root system $R$ in the table let $\Lambda$ be its integer span. Consider **any nonempty subset** $A$ of the centers of a packing. At each $p\in A$ suppose we can choose an orthogonal map $U_p$, a subset $R_p\subset R$ with at most $k$ roots omitted, and distinct $q_r\in A\setminus\{p\}$ satisfying
$$
 \|q_r-p-U_p r\|\le\epsilon\qquad (r\in R_p).
$$
The orientations and the missing directions may vary arbitrarily. There are no assumptions on sites outside $A$ beyond packing. In particular no regular pair or complete star is required.

| Dimension | $R$ | $k$ | Required neighbors in $A$ | Sharp upper number density for the whole packing |
|---:|:---:|---:|---:|---:|
| 5 | $D_5$ | 2 | 38 of 40 | $1/2$ |
| 6 | $E_6$ | 4 | 68 of 72 | $1/\sqrt3$ |
| 7 | $E_7$ | 5 | 121 of 126 | $1/\sqrt2$ |

**Theorem.** For $\epsilon=0$ the whole packing is contained in a single isometric copy of $\Lambda$, and if saturated it equals that lattice. For some fixed positive $\epsilon$ depending only on the row, the upper number density still obeys the sharp upper bound in the table. The only periodic equality case is the lattice up to isometry. The density is sharp by taking the full lattice. We make no optimality claim about the numbers of omissions.

## 1. Two tests for missing directions

Use the graph on $R$ with adjacency given by inner product 1, degree $d=12,20,32$ respectively. Start a set of marked roots and iteratively mark any vertex with at least $k$ marked neighbors. Say the initial set spreads if eventually every vertex is marked.

Write $P=\{u:\langle u,r\rangle\le1,\ r\in R\}$, the [lattice Voronoi cell](root-cells.md). The following facts are verified below.

* If $\|w\|^2=2$ and $w\notin R$, then $Z(w)=\{r\in R:\langle r,w\rangle>1\}$ has more than $k$ members.
* For every nonzero $u\in P$, the set $Z(2u/\|u\|^2)$ spreads. The closed graph neighborhood of any one root also spreads.

Here is the finite verification. Fold $w$ into the dominant chamber and use coordinates $b$ of its pairings with the simple roots. Order positive roots by their coefficients in the simple-root basis, componentwise. Then $Z(w)$ is upward closed and consists of positive roots. Use the same Cartan matrix $H^{-1}$ as in the [cell computation](root-cells.md), so $\|w\|^2=b^\top H b$. The highest root $\theta$ maximizes $\langle w,r\rangle$.

Starting from $D=\varnothing$, we work under the hypothesis $D\subseteq Z(w)$. In the first test stop if $|D|>k$, and in the second stop if $D$ spreads. Otherwise form the polyhedron
$$
 b\ge0,\qquad \langle w,r\rangle\le1
 \quad\text{for all maximal positive roots outside }D.
$$
This contains all candidates for which $Z(w)=D$. The checker proves boundedness in each case by inspecting every generator. In the first test every vertex has squared norm below two or is a root. By strict convexity this excludes any nonroot of squared norm two. In the second test every nonzero vertex satisfies
$$
 \|w\|^2-2\langle w,\theta\rangle<0.
$$
Convexity extends the strict inequality to all nonzero points of the polyhedron. This excludes $w=2u/\|u\|^2$ for $u\in P\setminus\{0\}$ since $\langle u,\theta\rangle\le1$. In either test a candidate must violate one of the maximal-root inequalities. Branch by adjoining each such root to $D$. This proves exhaustiveness, including equality on chamber walls.

## 2. Orientations along contact edges

Take $\epsilon=0$. Every contact at $p\in A$ lies in its chosen root orientation by the first test. Indeed an extra vector $w$ of squared norm two would be too close to each root in $Z(w)$, of which at least one is occupied.

If $p,q\in A$ touch, use coordinates $p=0,q=r\in R$. The second orientation contains $-r$. For every neighbor $s$ of $r$ in the root graph that is present in $A$, it contains $s-r$ as well, since $s$ touches $q$. By reflection in $r$ and negation it therefore contains both $s$ and $r-s$. The $d$ neighbors come in such pairs, so at most $\lfloor k/2\rfloor$ pairs can be lost. In each possible case the remaining directions together with $r$ generate $R$ by reflections. To verify this fix $r$ by transitivity, discard exactly $\lfloor k/2\rfloor$ pairs, and close one representative of each retained pair and $r$ under all reflections in available vectors. Each closure has size $|R|$, forcing agreement. Smaller losses retain one of these generating sets.

Thus a connected component $C$ of the contact graph of $A$ lies on one copy of $\Lambda$ in a common orientation. Each of its positions lacks at most $k$ prescribed neighbors in $C$.

## 3. Vacancies and exclusion of other positions

Call a position of $\Lambda$ vacant if it does not belong to $C$. Center the root graph at a vacant position $z$. Mark the roots whose translated sites are vacant. The set of marks is closed under the spreading rule, since any remaining member of $C$ already has the missing neighbor $z$ and cannot lack $k$ others in the graph.

Every lattice position belongs to $C$ or touches $C$. Otherwise along a lattice path from $C$ find a vacant position $z$ touching $C$, followed by a vacant position $z+r$ with no neighbors in $C$. The closed neighborhood of $r$ in the shell at $z$ is vacant. It spreads, contradicting the neighbor of $z$ in $C$.

Now suppose there is a packing center off the lattice. Take a nearest lattice position $z$ and write the center as $z+u$. We have $0<\|u\|^2\le\max_{x\in P}\|x\|^2\le3/2$, so $z$ is vacant. All $r$ with $\langle r,2u/\|u\|^2\rangle>1$ give positions $z+r$ strictly closer than $\sqrt2$ to the center and hence vacant. These marks spread by the second test. This again contradicts $z$ touching $C$. This proves exact containment. All vacant lattice positions can be filled under containment, proving the saturation statement.

## 4. Uniform perturbation

Color the points of $A$ in a sequence with $\epsilon\to0$. In each pointed limit, whenever a colored point survives, the colored set satisfies the exact hypotheses by compactness of the orthogonal group and local finiteness. By §3 every point of space in that limit lies within $\sqrt{3/2}+\sqrt2<3$ of a colored point, using a nearest lattice position and, if necessary, a step to $C$.

For all sufficiently small tolerances every point of space must therefore be within three of $A$. Otherwise choose points at distance exactly three by continuity, using nonemptiness of $A$. A limit there retains a colored point but has none strictly closer than three, a contradiction. It follows that **every** pointed limit is contained in a copy of the lattice.

Now apply §§2–4 of the [uniform density proof](stability.md) to the entire packing. Those steps use only this last property of pointed limits. The error there measures the full configuration at a site, including all directions omitted here. A missing neighbor in the limit gives a strict volume gain. A complete limiting configuration gives either slack from a neighboring error or the positive first variation. The resulting summed bound proves the stated density and equality conclusions for some positive tolerance.

## Finite calculation

Run **python geometry/check_incomplete.py** with SymPy and PPL. The first number of each pair below counts all distinct upward closed sets visited, the second counts those where the stopping rule succeeds. [Recorded output](incomplete.log).

| Dimension | Reflection cases | Contact test | Spreading test |
|---:|---:|---:|---:|
| 5 | 6 | 5, 2 | 3, 1 |
| 6 | 45 | 9, 3 | 11, 3 |
| 7 | 120 | 9, 2 | 12, 3 |
