# Reading Li with the 16-dimensional problem in mind

28 December 2026. Revisited [Li, version 2](https://hexagonmath.org/2612.02146v2) and the separate [individual cell paper by Aquila](https://hexagonmath.org/2612.04522v1). This is a reading note on the mathematical arguments. I have not independently verified their computer-assisted proofs. All lengths here are for unit balls.

## Two inequalities and where each is sharp

Write $a=\sqrt2$ and $w(d)=((2a-d)_+/(2a-2))^3$. For $p$ in a packing $\Lambda$, let $B(p)$ be the sum of $w$ over distances from $p$ to the other sites. For finite $X\subseteq\Lambda$, Li's Theorem 1.1(a) says

$$
\left|\bigcup_{p\in X} B_a(p)\right|
\ge 8 |X|+\tfrac16\sum_{p\in X}(24-B(p))\ge8|X|.
$$

The second inequality follows pointwise from Proposition 2.1. Equality in the count forces a regular 24-cell. A count of 24 is attained in scaled $D_4$. By taking large regions the volume inequality becomes sharp there too. The first inequality is on a union. It need not assign any particular set of volume eight to an individual site in advance. Aquila's Theorem 1 addresses the stronger assertion about individual Voronoi cells.

## What goes into the pointwise step

Sections 2, 7 and 8 of Li bound the positive support and move neighbors outward to normalize the mass in a hypothetical counterexample. The proof controls what is omitted beyond the closest 24. If there is a large omitted term one can mark its direction. Otherwise many terms are needed, making the sum of their two-thirds powers informative. Positivity on directions, triples and pairs of directions tested against other pairs constrains the total radial excess $\sigma$ of the nearest 24 to below $10^{-4}$. The final rigidity estimate is linear in $\sigma$, hence the omitted weight is at most $54(52\sigma)^3$. The nearest 24 lose at least $\sigma$. These inequalities force zero excess in that range.

The number of points matters when interpreting [our barrier](edge/README.md). Two pairs of directions around a center can involve **five** centers. The rational witnesses in the paper test a specified family on at most four. The proof in four dimensions also uses localization and rigidity outside that family.

In dimension sixteen any sharp positive contact count with support ending at $\sqrt6$ would imply an unrestricted kissing bound of 4320. The similar cubic weight with cutoff $\sqrt8$ is false as a sharp pointwise estimate, even with both inner shells intact. See the [explicit configuration](localcell/README.md). For a cutoff of $2\sqrt3$ there is a necessary ratio between the weights at $1+\sqrt3$ and $\sqrt8$. It excludes all powers at least sixteen. The test by itself does not exclude the cubic at that longer cutoff.

## What goes into the volume step

In Sections 3–5 and 9 of Li the open neighborhood is partitioned into sectors labeled by at most five points. At circumradius below $\sqrt2$, distinct radius vectors have strictly negative scalar products. Relevant labels have interior circumcenters. Each sector contributes a nonnegative proportion of a full cell's score. The full score is the volume less twelve times the sum of angular fractions at vertices, plus one third of the weighted sum of angular fractions at edge midpoints. The angular comparison for four and five sites uses the sum over several pieces of a full cell.

There are three separate problems in dimension sixteen.

1. For a sharp bound on the union of balls one needs radius at least $\sqrt3$. At Barnes–Wall there are holes of that radius and a smaller choice misses positive volume in each period. At $\sqrt3$ the strict negative-product observation fails already for the triangle with vertices $0,2e_1,2e_2$.
2. A score inequality on every simplex with a companion mean count over all congruent subsets is subject to the [three incompatible simplices](starcell/README.md). The obstruction allows nonnegative weights on all faces, with additional freedoms specified there. An inequality averaged over adjacent cells or using special choices of subdivision remains a possibility.
3. At a single center the lower bound sixteen on Voronoi volume is false even with both inner shells present and in a saturated periodic packing. The [smaller cell](localcell/localcell.pdf) is a direct geometric example, independent of any method of proving the inequality.

## What still looks useful

The first target is a disjoint allocation inside balls of radius $\sqrt3$, allowing volume to cross a Voronoi face. If a family of central neighborhoods forces enough space for its members, try to prove the same with a quantitative loss as those neighborhoods deteriorate. The [earlier assignment](../solo16/stars/stars.pdf) uses agreement out to $\sqrt{12}$. The [new test](localcell/insert/plan.md) asks for much less information at the central site.

This geometry does not require the scalar Fourier comparison with a discarded outer tail. In that setting [the gap theorem](uniqueness/ranges/README.md) already applies to $D_4$ as well as to dimension sixteen. Li's proof shows why the failure of one comparison does not imply a growing radius is necessary for every method.
