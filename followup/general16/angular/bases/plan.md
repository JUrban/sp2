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
