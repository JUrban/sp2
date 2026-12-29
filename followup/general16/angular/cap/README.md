# Quadratic weights and finite clusters

[Nine-page proof](heights.pdf) · [LaTeX](heights.tex) · [Derivation](plan.md)

* **Second moments.** In dimension $d\ge3$, among $2d$ unit balls the sum of squared distances of the centers to their centroid is at least $4d$, with equality only on the regular cross-polytope. At $d+2$ balls the minimum is $2d+2+4/d$, attained only by a triangular bipyramid in dimension three and its higher-dimensional analogues. No outer radius or cosphericity is assumed. The proofs use minimum distance $\sqrt2$, so multiply their moments by two for unit balls.
* **Stability.** At $2d$ points the worst distance to a matching cross-polytope is at most $2d$ times the second moment excess for sufficiently small excess. Page 4 gives explicit constants in the proof normalization.
* **Weighted spherical caps.** For any kissing configuration of directions in dimension $n\ge9$, use squared height along any one axis in the positive hemisphere. The quadratic weight of Corollary 5 is sharp both for the simplex and the cross-polytope in the projected dimension. It extends an elementary bound to heights below $1/\sqrt2$.
* **A pair in an arbitrary 16-dimensional packing.** Use separation one. For each third center let $v$ be the sum of its squared distances to the endpoints minus two. If the pair has squared distance $2+2D$ with $D\ge0$, then
  $$\sum (1-v/a)_+\le \max(16, 30-(30-40a)D/a)\qquad(0<a\le 1/28).$$
  This coefficient tends to the best possible thirty. At $a=.016$ it improves [the earlier local coefficient](../../flat/criterion.md) from 23.3 to 29.36. The proof uses a sharper bound on a coordinate of an affine dependence for 17 through 29 contributors. From 30 on the second moment identity pays for the small axial coordinates.

The arguments are analytic. These are local results with no new claim on the density of infinite packings. They await independent review. Historical priority for the moment estimates is undetermined.
