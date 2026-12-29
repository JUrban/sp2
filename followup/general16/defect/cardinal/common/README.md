# Changing the orientation in the signed energy inequality

[Twelve-page proof draft](common.pdf) · [LaTeX](common.tex) · [Plan and progress](plan.md) · [Order-two moment test](moments.py) · [Output](moments.log)

Keep the sampling lattice $X$ equal to Barnes–Wall of minimum two. In either even unimodular lattice $M$ containing $X$, use **any finite subset of the other fifteen cosets together**. Each input point may be moved independently by a sufficiently small amount, keeping mutual distances at least two. Theorem 1 proves
$$
 \sum_{y,z}f_y f_z C(y+d_y-z-d_z)
          > \sum_{x\in X}\left(\sum_y f_y C(x-y-d_y)\right)^2
$$
for arbitrary nonzero real weight vectors, with the [signed interpolation function](../README.md). In addition one can put any masses at the exact sites of $X$, which do not change the difference. The tolerance is existential.

A coordinate permutation followed by an integer translation on page 1 gives a different orientation for which the theorem applies. This extends the [one-translate estimate](../phase/README.md) in one direction. The simultaneous motion of sites in $X$ is treated in the follow-ups below. Arbitrary relative orientations and the sign for all finite separated sets are still open. The sign of this energy on counting measures would suffice for the general density bound. The present input hypotheses already give the sharp density bound by earlier results.

## Review points

* Sections 2–5 use the graph of root-distance pairs. A component with all stars full can be exchanged separately. Its input side has a Korn inequality using **all** its contact edges. An eight-dimensional exchange inside a single slice is needed in the product case.
* Sections 6–8 pay for independent movements, including at a change of component. Full stars give a symmetric tensor that can be distributed with positive weights over the full contact list. The indicator in (7.3) may jump. The coefficient at a jump has to include the displacement squared.
* In Sections 9–12 the mixed term of first order reduces to a root-shell term by an identity on the second moments. The nonlinear remainder needs symmetry of a first moment, and the zero contribution of every translated kernel on a difference of two references. The ratio argument in Lemma 6 is used even for weights with signs.
* Sections 13 and 14 transfer the quadratic term to $X$, where [the earlier Hessian inequality](../bend/README.md) applies. Other dependencies are the [modular proof](../../../../solo16/modular.pdf) on the equality patterns and periodic motions, plus [the two radial derivatives](../phase/phase.pdf).

Run `python -B moments.py` here with NumPy to check Lemma 8 on all 65,536 sign characters of each grid. The proof in the paper does not need this test. All 12,870 zeros in the first case and 18,225 in the second gave second moments $-4I$ and $120I$ on the first two shells. This is an internal check on one calculation. The analytic argument awaits independent review.
**Update.** [Moving shared sites](adjoint/README.md) now handles all sixteen cosets simultaneously in the $D_{16}^+$ case, including moving the shared sites.
The [product-grid paper](adjoint/product/README.md) supplies the matrix estimate for $E_8\oplus E_8$, with a different coefficient on the root correction.
