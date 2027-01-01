# Making the excess isotropic

The [overloaded row](excessrow.pdf) can have **any** limiting normalized occupancy $\alpha$ in $[0,1)$ at its center, with limiting contributions from all 240 directions equal and excess ratio $1+(1-\alpha)/8$. More precisely, for each such $\alpha$ there is a sequence of fully periodic packings on $E\oplus E$, $E=E_8/\sqrt2$, with horizontal cell volume $V$ and with the central row occupied. Write $a_y$ for the number of horizontal positions at vertical position $y$ modulo the horizontal periods. Then

$$
 \frac{16a_0}V\longrightarrow\alpha,\qquad
 \frac{a_r}V\longrightarrow\frac{9(1-\alpha)}{8\cdot240}
 \quad(r\in E,\ |r|=1).
$$

## Proof

Use the construction on page one of the paper, before insertion of the central row. Its 288 sites per horizontal volume 256 are on the vertical unit shell. Act by all the symmetries of $E$ in the vertical factor. This finite group acts transitively on the roots by irreducibility. All configurations have common vertical periods $8E$, since $2E$ lies in the integer lattice in this model. Their average thus gives the same count in all 240 directions, with total $9/8$ per unit volume. Also use a configuration with only the central row and its $8E$-translates, taking every point of $2E$ horizontally in those rows. This has central contribution exactly one after multiplying by sixteen.

Tile a horizontal period cube of even side by an array of congruent cubes of even side tending to infinity. Use a proportion tending to $\alpha$ of the second kind, always at least one cube, and distribute the remaining cubes as equally as possible among the rotations of the first kind. Let the number of cubes also tend to infinity. Delete within horizontal distance one of every boundary. Between cubes the separation is now at least two, including under periodic repetition. For each configuration the deleted proportion by volume tends to zero by lattice counting, uniformly because the number of templates is finite. Counts therefore have the claimed limits.

In particular, a continuous correction to the row score that vanishes for equal masses at all unit steps cannot prove the sharp bound just by testing the average directional counts of one row. The same holds for any correction uniformly of smaller order than the central deficit as $\alpha$ tends to one. The example does not address the inter-row average.

## Check of the average in the unrotated version

In the [finite anchored example](words.log) at $h=3$ the central row has score 790 and each neighboring row has score at most 587 against the target of 768. Indeed the four-bit sign positions each see four neighbors with one sign flipped and the central row. The two sets of sixteen sign positions lie in perpendicular subspaces, at squared distance two from each other. The weighted average in Proposition 2 of the [positive theorem](rows16.pdf) therefore has room to spare.
