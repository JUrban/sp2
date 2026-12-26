# Five omissions and a sharp condition on the other sites in dimension five

Use minimum separation $\sqrt2$. Let $A$ be any nonempty subset of the packing $Y$. At every site of $A$ require 35 or more prescribed $D_5$ root neighbors in $A$ at tolerance $\epsilon$, with an independent orthogonal frame at each site. A neighbor at a prescribed position has Euclidean error at most $\epsilon$. Require also that every site of $Y\setminus A$ have **at least 17** neighbors in $A$ at distance at most $\sqrt2+\epsilon$.

* At zero tolerance the whole packing lies in a single copy of $D_5$. The threshold 17 for containment is sharp even if the 35 is increased to 36.
* For all sufficiently small $\epsilon\ge0$ the upper number density is at most $1/2$, and periodic equality forces $D_5$ up to isometry. The [average error estimate](../a11/average.md) holds with coefficient $10^{-7}$. In particular these conclusions hold when **every** site has 35 prescribed neighbors, by taking $A=Y$.

In the second claim the positive tolerance is uniform but not evaluated. This extends the [35-neighbor alignment theorem](align5.md) to a density condition. The corresponding sharp density bound with **no** condition on $Y\setminus A$ remains open at 35 neighbors.

## Why 17 suffice

**Lemma.** A point outside $D_5$ has at most 16 lattice sites at distance exactly $\sqrt2$.

Translate by an integer vector so the point has all coordinates in $[0,1)$. The lattice now consists of the integer vectors of one prescribed coordinate-sum parity. Let $j$ be the number of fractional coordinates, all strictly between zero and one. For $j=0$ the point is an integer of the wrong parity and the squared distances are odd.

Assume $1\le j\le5$. In the remaining $5-j$ coordinates a lattice site at squared distance two must have zero entries except for at most one $\pm1$, since the fractional coordinates contribute strictly positively.

If these $5-j$ coordinates are all zero, the number of possibilities is at most $2^{j-1}$. Indeed there are this many parity patterns in the fractional coordinates, and no pattern can occur twice. The squared distance between distinct sites with that pattern is at most eight, so their difference is either a signed doubled unit vector or twice a root. In the first case equidistance forces an integer entry of the point in a fractional coordinate. In the second the point must be the midpoint and hence integral.

If one of the $5-j$ entries is $\pm1$, the lattice site's other $j$ entries form a binary pattern of fixed parity at squared distance one from the fractional coordinates. There are at most $2^{j-1}$ such patterns, each giving $2(5-j)$ possibilities. The combined counts already give at most 16 when $j=1,2,5$.

* For $j=3$ there are at most three such binary patterns. The four of a given parity form a tetrahedron with unique circumcenter $(1/2,1/2,1/2)$ and squared circumradius $3/4$. The combined count is at most $4+4\cdot3=16$.
* For $j=4$ the eight patterns of that parity form four complementary pairs. More than four patterns would include a complementary pair. Such a pair has distance two, forcing the fractional coordinates to be its midpoint. At $(1/2,1/2,1/2,1/2)$ the squared distances to integer vectors are odd, so the first case with all remaining entries zero contributes nothing. The combined count is at most $\max(8+2\cdot4,2\cdot8)=16$.

This proves the lemma. Now [align5.md](align5.md) puts $A$ on one lattice, and the lemma immediately puts every remaining site there as well.

## Positive tolerance

At any packing site consider a chart on the radius-four ball by distinct lattice labels, with the center labeled zero. At tolerance tending to zero, these charts exist uniformly to error $10^{-20}$. Otherwise take a sequence of counterexamples centered at violating sites, and pass to a pointed limit retaining the subset, selected neighbors and frames. Separation, local finiteness with uniform local bounds and compactness of the orthogonal group permit this by diagonal extraction. The limiting subset is nonempty since a site outside it has nearby members of it. Both neighbor hypotheses persist at zero tolerance, including the 17 distinct sites for each outside point. Thus the whole limit lies in a lattice. Its labels also apply to all sufficiently late terms on the violating ball, by taking the limit on a larger ball and retaining distinct sites by separation. This is a contradiction.

The [summed volume estimate](../a11/volume.md) now applies directly with no too-close pairs, and the [average estimate](../a11/average.md) follows just as there. This gives the stated density and equality conclusions. The lattice itself attains the bound.

More generally, at zero tolerance one may admit sites in successive rounds whenever they have 17 contacts among those already admitted. Every site thus reached lies on the same lattice. At small positive tolerance, allowing any fixed number of rounds preserves the argument with a tolerance depending on that number. Keep the round numbers as labels when taking the limit.

## Sharpness for containment

Take $y=(1,1,1,1,0)/2$. Delete the eight lattice sites with fifth coordinate zero and the other four entries binary of even sum. Insert $y$. Its squared distances to lattice sites are integers, with precisely the deleted sites at squared distance one. It has 16 contacts among the remaining sites, with fifth coordinate $\pm1$ and the remaining binary pattern of odd sum.

Every surviving lattice site loses at most four prescribed neighbors. The multiplicities of losses one, three and four are $112,32,16$, with no other positive values. See the [direct enumeration](nearest5.py) and [output](nearest5.log). Repeat the operation with periods $20\mathbb Z^5$. The changes are disjoint. The remaining lattice sites constitute $A$, and any affine lattice containing them contains the origin since $2e_1$ and $4e_1$ remain. Its distance one from $y$ precludes containment in an isometric copy of $D_5$.
