# A finite test for positive allocations at 288 points

December 29, 23:43 UTC. The [positive smoothing](../../defect/cardinal/mean/README.md) suggests a strong target. Can $U_a$ itself be an allocation, meaning $\sum_P U_a\le1$ at every location? Near the largest smoothing parameter there is an obstruction. The 288 directions of nine mutually unbiased orthonormal bases with negatives can sit at squared radius $8/3$ with separation two. Their combined contribution at the origin appears to exceed 1.17. This question is stronger than the autocorrelation test at a center. There the same 288 directions would have to move out to squared radius four and they could make only a small contribution.

[Cohn, de Laat and Leijenhorst](https://arxiv.org/abs/2403.16874) prove optimality, uniqueness and universal optimality for the 288 points **on the sphere**. To understand the effect of this example in the present problem we would like an estimate allowing arbitrary radii. First try the conjectured minimum moment 768 at size 288 with antipodal symmetry and no radius restriction. If this works, try a sum with a continuous weight without fixing the count. Test the strength on counterexamples before pursuing the harder case with no symmetry. The main question remains the general packing bound.

## Potential route with antipodes

Use 144 lines with unit directions $v_i$, squared radii $s_i=\frac83(1+z_i)$ and $\sum z_i\le0$. For distinct indices
$$
 t_{ij}^2=(v_i\cdot v_j)^2\le u_{ij}
 =\frac{(s_i+s_j-4)^2}{4s_i s_j}.
$$
At all $s_i=8/3$ the quartic test $t^4-t^2/16$ is sharp. The naive extension with coefficients positive semidefinite by harmonic degree loses at second order when the radii vary. Instead, use nonnegative radial weights close to $w_i=1-1.4 z_i$. In $\sum w_i w_j(t^4-u_{ij}t^2)$ expand the quartic as a fourth harmonic, a frame term and a scalar. The scalar term seems to give a gain $0.9\sum z_i^2$ at second order after subtracting the cost of the diagonal. The frame term loses about $0.21$ times that variance before allowing for the operator norm of the second harmonic Gram matrix. At equality the Gram matrix is a projection. In general one can control its norm by the defects of the second and fourth moments, using the positive fourth harmonic term a second time.

* Investigate this estimate on $2\le s_i\le3.5$ first. At most one $s_i$ can be below two. The large radii should be manageable with truncation.
* Test a linear support inequality in squared distance. An extension allowing arbitrary numbers of antipodal lines at a time would give a genuine allocation on centrally paired configurations. Use an explicit inequality with a nonlinear remainder if the line fails.
* Keep numerical formation and the proof distinct. Verify the 288 configuration and the interval signs for $U_a$ independently.
## Reduction at 23:48 UTC

It now looks feasible at all radii. The scalar term must pay for a negative interaction of the second harmonic with radial marks. Use the actual fourth moment tensor to bound the frame operator on traceless symmetric matrices, with error at most a fifth the second harmonic norm plus the fourth harmonic norm. This is stronger than positivity in either degree separately. The gain disappears when a few lines are very short. Subtract an extra nonnegative multiple of the separation deficit on the short rows. If there is a single squared radius below two, replace it by two for the angular estimate and use a larger row multiplier on it. The angular cost of every contributing pair can only increase.

The last estimate is a Cauchy inequality on sums of low-order residuals of the radial coefficients. To bound it by pointwise estimates one uses the cumulative number of very short lines. For $0<t\le1/4$ at most $(5-8t)/(t(2-5t))$ lines can have squared radius at most $(8/3)(1-t)$, by the quadratic frame bound. Integration appears to give a budget of 11 for the sum of all the negative radial deviations, in units of $8/3$. The needed pointwise inequalities are rational in the squared radius on four bounded intervals and an unbounded interval. Verify these first and try to simplify them into a hand proof.

An affine allocation bound tangent to the number 288 with this quartic test would have cutoff at squared radius $7/2$. This is a poor target. The set of 512 paired directions in a deep hole at squared radius three would receive more than the proposed bound. We need the number of points fixed, or a more flexible radial charge.
