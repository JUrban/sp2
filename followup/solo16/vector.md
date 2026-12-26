# Replacing the scalar root shift by a vector

This modification is optional. [vectors.json](vectors.json) proves the 16-dimensional upper bound **0.022779015372612**, with [primary](vectors-primary.log) and [independent](vectors-independent.log) replays. The stronger [frontier certificate](frontier.json) selected different kernels and does not need this step.

Keep the conventions of [the common-neighbor proof](common-neighbors.md) and [its harmonic extension](layers.md). The zeroth projected block of the kernel factors as
\[
 F_0(x,y,t)=\langle \phi(x),\phi(y)\rangle,\qquad
 \phi(x)=G_0^{1/2}Y_0(x).
\]
Here \(G_0\) includes the cap scale. At the root, all other projected blocks vanish. Set \(a=\phi(1)\). For any rational vector \(v\) of compatible length choose \(b=G_0^{1/2}v\). Condition on retaining neighbor \(i\). For the zeroth block subtract the nonnegative square
\[
 \left\|a-(1-q_i)b+\sum_{j\ne i}q_j\phi(x_{ij})\right\|^2
\]
from the expected quadratic form. For higher blocks use the usual square on the mean vector. The difference for all blocks contains the usual diagonal variances plus
\[
 (1-q_i)\left(2\langle a,b\rangle-(1-q_i)\|b\|^2+
       2\sum_{j\ne i}q_j\langle b,\phi(x_{ij})\rangle\right).
\]
As before, multiply by \(q_i\), sum and use symmetry in \(i,j\). The weight in the triangle test and the coefficient of the variance now become
\[
 f(x)=F(x,x,1)+2v^\mathsf T G_0 Y_0(x),\qquad
 A=1+\sum_{j\ge1}a_j+2v^\mathsf T G_0Y_0(1)-J,\qquad
 J=v^\mathsf T G_0v.
\]
There is also a nonnegative term \(J\sum_i q_i^2(1-q_i)\) on the right of (1). We retain this term in every record with a vector. It changes the inner radial allowance to
\[
 \alpha\left[(2M-N+A)q+(J-A)q^2-Jq^3\right].
\]
The remaining terms, including the outer layer price, are unchanged. The earlier scalar rule uses \(v=\lambda Y_0(1)\) and drops the last variance term. If a vector is stored it takes precedence over the scalar shift. Both replays recheck positivity, all triangle types and the line inequalities using the effective \(f\).

[vector.py](vector.py) computes an approximate orthonormal basis for the image of the Gram matrix using Chebyshev interpolation and the endpoint. [boost.py](boost.py) projects the endpoint vector subject to sampled constraints and limits the step using the exact Bernstein coefficients. Retain the scalar setting on any outer layer that fails after the change, or fit a shorter step. The stored coordinates determine all the requisite quantities by rational matrix multiplication. No square root or numerical eigensolver is used to check the vector.

~~~sh
cd followup/solo16
python -B check_mid.py vectors.json
python -B cross_mid.py vectors.json
~~~
