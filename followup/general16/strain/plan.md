# Local expansion from contacts

Goal as of 20:55 UTC on December 27. In the notation of the [contact star paper](../../solo16/stars/stars.pdf), suppose each marked site of an arbitrary packing has, through radius seven, a sufficiently small perturbation of a globally full model. Reference packings and local orientations may vary. Write $b_x$ for the sum of squared lengths minus four on the 4320 perturbed contacts at $x$. Try to allocate, within radius $\sqrt3$ of each marked site, disjoint volumes
\[
           16 + b_x/135 - C b_x^2 .
\]
The coefficient $1/135$ would match uniform dilation to first order. Aim to keep all other unit balls and allow surplus on the contact boundary of any finite subset. The desired conclusion is local and should not require a global matching assumption. This would extend the previous sharp local volume theorem to a positive tolerance.

1. Use the full radius-$\sqrt8$ patch and the even squared distances to check agreement of reference frames whenever marked charts interact.
2. Interpolate the actual positions smoothly in reference coordinates. Near each site use the affine fit to its contact star. Infinitesimal jamming and the common contact span should bound the metric errors by sums of the nonnegative $b_x$ nearby.
3. Put stress on the contact segments by integrating the outer product of the contact vector along each segment. Smooth on very short radii. Its mean is the identity after scaling, and its divergence is zero. Solve a periodic Poisson equation to express the difference from the identity as two derivatives of a tensor antisymmetric in two pairs of indices.
4. Contract against the strain $(Df^\top Df-I)/2$ for the interpolation $f$. After integration by parts only quadratic errors in the interior should remain. For the contact stress itself Jensen's inequality controls the segment average by the actual endpoint separation. Use smooth partitions and cancellation over neighboring charts for all boundary terms.
5. The outer cutoff cannot simply be enlarged. In the interior, points losing coverage in radius $\sqrt3$ should lie very close to farthest Voronoi vertices, so the loss is higher order. On the boundary pay the errors from small regions assigned in the model to omitted neighbors, still covered by the marked centers. Use the existing finite matching argument for simultaneous allocation.
