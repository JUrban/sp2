# Can we count nonintegral products by the first time they occur?

December 29, 05:36 UTC. This is a new way to test whether [the angular model](../../link/README.md) can occur. The long-term question is how to recognize local arithmetic in an arbitrary packing from other conditions or density. This test initially assumes a restriction on short distances.

## Dimension upper bound

Order the rows of a Gram matrix of radius-two vectors in dimension sixteen. Mark a row if it realizes a nonintegral product in some column in which all earlier entries are integers. The [proposed dimension estimate](../plan.md) would give at most 64 marks. If the witness in each marked column has product in $(-2,-15/8]$, mark only those rows. This gives at most 42 since the order of such a product modulo one is at least eight.

With $r$ independent vectors pairing integrally with all rows and columns, start and end the projections on the lattice they generate. The cost in the dimension term drops to $2(16-r)$. The budget for finite index factors becomes $4^{16-r}$ times the determinant of their Gram matrix. In particular use paired contacts. Estimate their rank by the absolute bounds on lines in smaller dimensions. Try to exploit the Gram determinant as well.

## Geometric lower bound

Order by decreasing height along a random direction. A product at $x,y$ in the target range may mark $x$ if the height of $y$ in the projection perpendicular to $x$ is relatively large. The chance of two candidates at $x$ is controlled by one triple. The chance that a competitor of greater height already marked the column of $y$ is controlled by a different triple. For either cost the only significant terms in the first experiment are those where the third product is two.

With $J$ candidates and $L$ ordered instances of loss to a competitor, the indicator of success at the row is at least
$$
 \frac{2(J-L)}{k+1}-\frac{J(J-1)}{k(k+1)}
$$
for any positive integer $k$. Integrate each term. At the sampled data about 240 detections would be expected against an allowance of 42. A first reoptimization at the existing cutoff also looks unfavorable to the model. The competition at products below $-2$ must be included.

## Next tests

Use inequalities for the projected partners to absorb the triple terms into a mean count. Test the resulting count against [the earlier density proof](../../../solo16/annulus/partners/README.md). Aim to require the extra distance restriction only among contacts at high-count sites. Verify the integration using spherical cap intersections and piecewise constant thresholds. Investigate shifts and tolerances after checking the exact result. Continue to separate a conditional improvement from any step that actually supplies the distance hypothesis.
