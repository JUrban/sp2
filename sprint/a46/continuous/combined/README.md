# A three-edge planar criterion with arbitrary continuous shifts

This combines the [continuous triangle estimates](../proof.md) and [variable radial cutoff](../large/README.md) in one allocation. It does not need a partition, global labeling or estimated small tolerance.

**Planar theorem.** On a finite planar set $F$ let $X_{pq}=|p-q|^2$. Classify each pair by this table.

| Edge type | Required lower bound |
|---|---|
| I | $X\ge1$ |
| O | $X\ge K=5/4$ |
| N | $X\ge h$ for a chosen symmetric $h\in[1/4,1]$ that can depend on the pair |

Use $T=113/100$, $C=36/25$. Types I and O are called selected. Require the following rules on triangles.

1. With an I edge, the other two are either both selected or both N. In the latter case, if the I edge has $X<T$, require the two $h$ values to differ by at most
$$
 M(X)=\tfrac12\left(1-\sqrt{1-7(X-1)}\right).
$$
2. With two or more I edges, require the three squares to sum to at least four. If the third edge is O its square must exceed $C$. Both requirements in this rule are needed only for a triangle in an open disk of radius $R=1/\sqrt2$.
3. With two O edges and an N, require $h\ge1/2$.
4. With two N edges and an O of square at most $C$, require their two $h$ values to sum to at least $561/500$.
5. With three N edges, require the sum of the three $h$ values to be at least $5/2$.

Then
$$
 |F|\le2\,\mathrm{area}\!\left(\bigcup_{p\in F}B(p,R)\right).
$$
It suffices to classify pairs at distance at most $12/5$ and to impose the rules when all three distances are at most $12/5$. This radius covers every comparison in [the proof](proof.md).

## Application to common-frame D7 layers in dimension nine

Take separation $\sqrt2$, and write $S_{pq}$ for the sum of absolute coordinate rounding errors of the shift difference. The theorem gives a sharp upper number density of one under the following two conditions, imposed only on projected pairs at distance at most $12/5$.

* No $S$ lies strictly between $3/2$ and two.
* For $1/2\le S\le3/2$ the squared planar gap is at least $5/4$. For $1/2\le S<311/250$ it exceeds $36/25$.

The second condition is automatic if the indicated shifts round to integers of even sum, including ties that allow a choice of parity. This follows by the convex sum-of-squares estimate of [the exact criterion](../README.md). **There is no parity restriction for $S<1/2$ or for $S\ge2$.** These conditions cover all common-frame half-grid examples. For shifts outside that discrete family they allow both short odd pairs varying continuously and compact ordinary pairs with $S$ not a multiple of $1/2$.

For the proof use I for $S<1/2$, O for $1/2\le S\le3/2$, and N for $S\ge2$. On N take $h=2-S/2$. These pair lower bounds follow from the hypotheses and the [rounding argument](../large/README.md#consequence-for-continuous-d7-shifts). A type I displacement changes $S$ to a third site by strictly less than $1/2$, giving rule 1, with the modulus from the same rounding argument. With two I edges all three $S$ values are at most one, so their three squares sum to at least four, again by that argument. A third edge of type O then has $S<1$, hence square above $C$. Two O edges give $S\le3$ on the third edge, proving rule 3. For rules 4 and 5, use the sum of the three rounding sums at most seven. A compact O edge has $S\ge311/250$, giving lower sum $4-(7-311/250)/2=561/500$ in rule 4. The [window count](../../../a01/README.md) gives the density result, attained by [the four-class packing](../../../../local/d7-four-shift-fibers.md).

## Example outside the half-grid

Use four shifts modulo $D_7$ with three initial vectors
$$
 0,\qquad
 b=(1/2,1/2,1/2,0,0,0,0),\qquad
 c=(0,0,0,1/2,1/2,1/2,1/2).
$$
Add $a=e_1+(1/10,-1/10,0,0,0,0,0)$. The pair from zero to $a$ is type I with odd rounding. The pair from $a$ to $b$ has $S=1.3$ and internal square $0.57$ by the rounding tie. The pair from $a$ to $c$ has $S=2.2$. All other $S$ values are half-integral. As an example of planar positions one can use $(0,0)$ for zero, $(1.1,0)$ for $a$, $(0,1.3)$ for $b$ and $(1.1,1.3)$ for $c$. The shifts and positions give a packing and may be repeated at a large period.

See [uniform tolerance](tolerance.md) for independent perturbations of the continuous shifts, including the case where the actual squared gaps on O edges fall just below $5/4$.

[Periodic equality](equality.md) in the continuous-shift corollary permits two checkerboard grids with an arbitrary relative shift satisfying two separation inequalities, as well as the binary parallel rows.
