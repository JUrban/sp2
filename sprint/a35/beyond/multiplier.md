# A finite spherical multiplier inequality

The obstructions in [the spectral proof](spectral.md) concern
numerical quotients. Here we verify the corresponding packing
upper bound in the single stabilizer graph for any positive
definite scalar polynomial multiplier, including positive
mixtures of normalized Gegenbauer polynomials.

Use the single-type finite representation hypotheses of
[the graph formulas](../longer.md) and
[the Casimir calculation](../../a34/casimir.md).
Write $J$ for the **full** normalized graph.
Let $W$ be a polynomial with $W(1)=1$ such that $W(x\cdot y)$
is a positive semidefinite kernel on the sphere.
Take $-1<s<1$, $c\ge\sup_{-1\le t\le s} W(t)$, and
any nonnegative finite trial $v\ne0$ with
$$
 \overline W=\frac{v^T W(J)v}{\|v\|^2}>c,\qquad
 P=\frac{(\sum_\lambda \sqrt{D_\lambda/d}\,v_\lambda)^2}{\|v\|^2}.
$$
Then the size of every spherical code with maximum inner product
at most $s$ satisfies
$$
 A(n,s)\le \frac{(1-c)P}{\overline W-c}.
$$
The usual projection consequently gives the packing estimate
$\mathcal B_W$ of [the spectral proof](spectral.md).

In particular, one may take $W$ to be a normalized zonal harmonic.
For a direct positivity check, choose a real orthonormal basis of
the restrictions of homogeneous harmonic polynomials of degree $k$
to the sphere with its uniform probability measure. The sum of the
basis products at two points is a positive semidefinite kernel,
rotation invariant by change of basis. Its diagonal is the dimension
of the space, which is positive by the example
$\operatorname{Re}(x_1+i x_2)^k$.
With one point fixed at $o$ the kernel is a polynomial in
$t=x\cdot o$, by averaging each monomial in the transverse coordinates
at radius $\sqrt{1-t^2}$, where odd monomials vanish.
Dividing by the diagonal gives a polynomial $W$ with $W(1)=1$.
Applying the ambient Laplacian to $|x|^k W(x\cdot o/|x|)$
gives (1) of [the harmonic proof](harmonic.md).
Thus it is the claimed normalized harmonic.

## Why the multiplier matrix is nonnegative

For each label $\lambda$ write the ordinary normalized spherical block
$$
 K_\lambda(x,y)=\frac{\sqrt{D_\lambda}}{d}
                      \phi_{\lambda,x}^*\phi_{\lambda,y}
$$
using the transported isometric embeddings of the same stabilizer
module of dimension $d$. These are positive semidefinite kernels.
The integrated Hilbert–Schmidt inner products over two independent
uniform points are $\delta_{\lambda\nu}$ by representation
orthogonality. Multiplication by $t=x\cdot y$ gives the full
graph $J$ as in [the matrix proof](matrix.md). Thus with $H=W(J)$,
$$
 W(t)K_\lambda(x,y)=\sum_\nu H_{\nu\lambda} K_\nu(x,y).
$$
The sum is finite for each $\lambda$. Its inner product with
$K_\nu$ gives $H_{\nu\lambda}\ge0$.
Indeed $W(t)K_\lambda$ is positive semidefinite by tensor products
and the integrated inner product of two positive semidefinite
kernels is nonnegative. One can sample independent uniform points
and take the trace of the product of their two positive block
matrices, divided by the square of the sample size. In expectation
the diagonal contribution vanishes in the limit.
The matrix $H$ is symmetric as $J$ is symmetric.

For actual finite computations, include every vertex within
$\deg W$ steps of the trial support and compute the indicated
polynomial there before taking its principal submatrix on the support.
This gives the exact answer since no walk of the required length
can leave that enlarged set. Restricting $J$ to the support
**before** polynomial evaluation is justified for nonnegative
power coefficients as a lower estimate by deleting walks.
For signed power coefficients that justification does not apply.

## The simplex

Write $b_\lambda=\sqrt{D_\lambda/d}$.
On the support of $v$ maximize $w^T(H-cI)w$ over $w\ge0$
with $\sum b_\lambda w_\lambda=1$.
The maximum $\beta$ exists by compactness, and
$\beta\ge(\overline W-c)/P>0$.
At a maximizer extend $w$ by zero and put $r=(H-cI)w$.
Vary toward the normalized mass at a single site.
Then $r_\lambda\le\beta b_\lambda$ on the trial support,
with equality wherever $w_\lambda>0$ by summing against $w$.
At all remaining sites $r_\lambda=(Hw)_\lambda\ge0$.
Consequently $r$ is everywhere nonnegative.

Put $K=\sum w_\lambda K_\lambda$. The identities show
$(W(t)-c)K=\sum r_\lambda K_\lambda$, a positive semidefinite kernel.
Its pointwise Hilbert–Schmidt inner product with $K$ gives the
positive semidefinite scalar kernel
$$
 F(t)=(W(t)-c)\|K(x,y)\|_{\rm HS}^2 .
$$
Here positive semidefiniteness follows from the tensor product of
the two kernels by evaluating on the vector $\sum e_j\otimes e_j$
in each fiber. The squared norm is invariant under rotations,
since transport only changes the orthonormal frames in the fibers.
The integrated mean of $F$ is $r^T w=\beta$, while $F(1)=1-c$
by the normalization. The sum of $F$ on all ordered pairs of
$M$ points is at least $M^2\beta$, by testing the signed measure
equal to their counting measure minus $M$ times uniform probability.
This test also follows by approximating the uniform measure by an
independent sample as above. The sign condition gives the upper
bound $M(1-c)$ for a code. This proves the claim.

Uniform limits of such polynomial multipliers retain the result
using the integral definition of $\overline W$ and thresholds
enlarged by the uniform approximation errors, which tend to zero.
