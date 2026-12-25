# Independently oriented D9 layers in dimension ten

**Theorem.** Take separation $\sqrt2$ and let each layer in $\mathbb R\times\mathbb R^9$ be a whole isometric copy of $D_9$ perpendicular to the first axis. Each layer may have its own rotation and offset. Count the disjoint layers with multiplicity at each height. Three consecutive layer occurrences span at least $\sqrt3/2$. Consequently the sharp upper number density is $2/\sqrt3$. Periodic equality forces double layers at spacing $\sqrt3/2$.

The [common-lattice case](../local/d8-line-fibers.md) supplies a matching construction. This value for the layer family is below the known unrestricted number density $5/4$ in this normalization.

## An individual pair

Use the coordinates of one layer, called the reference, with the other written as $t+UD_9$. Use the varying rows from [the eight-dimensional layer argument](rotated-d8.md), now in nine internal dimensions. The same proof shows that the nonvarying rows are signed coordinate vectors. If the translation lattices differ, the number $k$ of varying rows is at least two. The other $9-k$ rows determine identical unoriented coordinate axes on the two sides. There is a $k$-dimensional orthogonal transformation on the remaining axes after permuting coordinates.

Let $g$ be the projected gap. For a varying row the mean squared rounding error over the layer, modulo the unit grid, is at most $1/8$ as before. If $k\ge4$, set aside four varying rows and correct rounding parity on the remaining five. Their total contribution is at most $\max_{0\le m\le1/2}(5m^2+1-2m)=5/4$. Thus $2-g^2\le4/8+5/4$, so $g\ge1/2$.

For $k=2,3$ the infimum of the **sum** of squared rounding errors over the varying coordinates is bounded above by
$$
 \eta_2=1/10,\qquad \eta_3=11/36.
$$
For $k=3$ each varying row has circle projection order at least three, possibly infinite. Indeed an order-two projection makes twice the row an element of $D_9^*$ supported on at most three coordinates. Such an integral vector of squared length four must be twice a signed coordinate vector. Thus each mean is at most $1/12+1/54=11/108$.

For $k=2$ let $V$ be the remaining orthogonal map of two coordinates. The projection of $D_9$ onto two coordinate axes is all of $\mathbb Z^2$, since another coordinate can fix parity. Thus the infimum in question is the squared distance to a translate of
$$
 G=\mathbb Z^2+V\mathbb Z^2 .
$$
This group is invariant under a quarter turn. If nondiscrete it has arbitrarily short nonzero vectors, which with their quarter turns span arbitrarily fine square grids. Otherwise choose a shortest nonzero vector. It and its quarter turn generate $G$, since subtracting their integer multiples leaves a remainder of length at most $1/\sqrt2$ times that shortest length. The index $[G:\mathbb Z^2]$ is at least five. Otherwise multiplying a nonintegral unit column of $V$ by that index would give an integer vector of integer length at most four with both coordinates nonzero. No such vector exists by enumerating the squares $1,4,9,16$. The square lattice $G$ therefore has covolume at most $1/5$, hence squared covering radius at most $1/10$.

Write $F=9-k$ and $1/2-d_i$ for the rounding error magnitude of each fixed coordinate of $t$, with $0\le d_i\le1/2$. These magnitudes are the same throughout the other layer. Correct parity in a fixed coordinate of largest error. The separation constraint gives
$$
 \sum_{i=1}^{F}(d_i-d_i^2)-2\min_i d_i
 \ \le\ g^2-2+F/4+\eta_k=:E .
$$
The left side is at least $\sum d_i/6$ and at least $\max d_i/2$, using $F\ge6$ and $d_i-d_i^2\ge d_i/2$. In particular
$$
 g^2\ge3/20\quad(k=2),\qquad g^2\ge7/36\quad(k=3).
$$

## Three layers

Suppose three layers have gaps $a\le b$ after a possible reversal of the line, with $a+b\le\sqrt3/2$. If any two have a common translation lattice, express their coset labels and any point of the third in that torus. All three pairwise torus separations satisfy the lower bounds for the projected gaps. The [coordinate sum estimate](../local/d8-line-fibers.md) therefore gives
$$
 9\ge12-2(a^2+b^2+(a+b)^2)\ge12-4(a+b)^2\ge9.
$$
Equality requires $ab=0$ and $a+b=\sqrt3/2$.

Suppose now that all three translation lattices differ. Use the middle layer as the reference for each endpoint. Since $a^2\le3/16<7/36$, the first pair has exactly two varying rows. It follows that
$$
 b\le\sqrt3/2-\sqrt{3/20}<12/25<1/2 .
$$
The second pair has two or three varying rows. At least four coordinate axes of the middle layer are therefore common to all three. The two error budgets satisfy
$$
 E_a+E_b\le a^2+b^2-3/10
 \le 3/20+(\sqrt3/2-\sqrt{3/20})^2-3/10 < 2/25.
$$
The second inequality follows by maximizing a convex quadratic on $\sqrt{3/20}\le a\le\sqrt3/4$ with $b=\sqrt3/2-a$.

On the shared axes the coordinate differences between the endpoints are within $d_i^{(a)}+d_i^{(b)}$ of integers, because both offsets are close to half integers. The sum of their squared rounding errors is at most
$$
 (2E_a+2E_b)(6E_a+6E_b)<12(2/25)^2.
$$
Measure the second endpoint in coordinates of the first, keeping the shared axes. There are at most five other coordinates. At least one of these varies since the two endpoint lattices differ. Set it aside at mean cost at most $1/8$ and round the rest, correcting parity on the remaining at most four nonshared axes. There is at least one such axis since at least two vary. Their total cost is at most $\max_{0\le m\le1/2}(4m^2+1-2m)=1$. This gives squared internal distance at most
$$
 12(2/25)^2+1/8+1<5/4\le 2-(a+b)^2,
$$
a contradiction.

Thus every two-step span is at least $\sqrt3/2$, with equality requiring a coincident pair. The uniform cube count and periodic averaging in [the D8 proof](rotated-d8.md) apply unchanged, using layer covolume two and the new length threshold. At a periodic maximum each two-step span is minimal, so the layers occur in pairs spaced by that threshold. Two layers of each pair have common translation lattice by the individual gap bounds.
