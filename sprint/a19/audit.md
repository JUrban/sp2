# Replay and audit of the earlier transfer

I ran [the prior checker](../a02/certify.py) from the project root and reproduced 404 and 653 certified turn boxes, 388 and 350 short intervals and 9 and 10 long intervals in dimensions 5 and 6 respectively. Its rounded upper endpoints agree with its report.

I checked the following less direct steps in that proof.

* In the upper bound on the largest barycentric coordinate, the weighted degrees sum over all incident edges. Nonnegativity bounds each degree by the sum of all the others. Replacing the other leading coordinates by the largest coordinate therefore gives the stated bound after cancellation.
* In the hinge estimate, the upper bound for the inverse operator on the centred subspace uses the positive spectral bound on each excess edge. Both denominators stay positive. The box code uses the lower left endpoint for the total error budget and the upper right for the sizes of the projected displacements. The switch of endpoint in the positive linear term in the estimate of the minimum normal length is justified by concavity on the enlarged interval.
* In the polygon estimate the apparent issue at small tangent is covered by the slack. The negative term is bounded below by minus 0.31 times the tangent, whose absolute contribution below 0.58 is less than 0.18.
* In the mixed case the key ratio is decreasing since the sign of its derivative is the sign of the final squared radius plus the two-face squared radius minus twice the maximum penultimate squared radius. The strict comparison in that checker implies the desired sign.
* The second degree truncation of the six-dimensional kernel has the claimed coefficients from the simplex second moments. The lower bound on the logarithmic derivative and the bound on its derivative give a positive second derivative throughout the stated range.

I found no error in those steps. The external pointwise volume inputs are inherited. I did not independently verify them.
