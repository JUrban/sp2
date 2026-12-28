# Can short distances force longer ones?

The [three-point witness](../../uniqueness/cyclic/README.md) has seven short distances and an absolutely continuous tail. The full Gram matrix of a contact shell has rank at most sixteen. Could that force longer distances to be discrete?

Let $v_i$ be unit contact directions, with small harmonic moments through degree four. Put $t_{ij}=v_i\cdot v_j$. Differentiate the Gram matrix in tangent velocities $u_i$ orthogonal as a tuple to rotations. Estimate
\[
  \frac12 \sum_{i,j} (t_{ij}+.28) \dot t_{ij}^2
\]
from below. The constant term sees the frame operator. The linear part involves the third moment and a permutation of two indices of $\sum_i v_i\otimes v_i\otimes u_i$. That permutation has quadratic form at least minus half the squared norm on tensors symmetric in their first two indices. Remove the trace before applying this observation and use the fourth moment on trace-free quadratic forms. This should give a positive lower bound for typical stars of the witness. The sign above makes the longer distances unnecessary.

If this works, the short entries pin the whole matrix for a well-balanced star, locally up to rotations. A compact family with a uniform lower bound should give just finitely many exact long entries. Use a short polynomial on the seven angles to show there must be many long entries. Test all constants exactly before drawing a conclusion.

The goal is a structural test for arbitrary configurations with concentrated short distances. Failure of the particular witness to be a distribution of contact stars would give such a test. It would leave the separate question of a four-point extension as positive measures open.
