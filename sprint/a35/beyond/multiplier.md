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
For example on the one-row graph take the fourth normalized zonal
harmonic and use just the trivial label. The full multiplier has
zero diagonal entry there by harmonic orthogonality. Restriction
first gives $W_4(0)=3/((n-1)(n+1))>0$, an overestimate.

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

## Several stabilizer types and signed paths

There is a mixed version for the same scalar multipliers.
It uses positive semidefinite matrices in place of scalar entries
of $H$, including when the power coefficients are signed.

Fix a finite stabilizer list $\mathcal M$ as in
[the matrix graph theorem](../../a57/matrix.md), and a finite
set $S$ of ambient labels each interlacing at least one listed type.
Use the real tensor branching hypotheses of [the matrix proof](matrix.md)
with $p$ ambient and at most $p-1$ stabilizer rows, $n\ge2p+4$.
Strict inequalities, a rectangular support and a common set of
eligible types are unnecessary for the signed version here. Write $K_\lambda(A)$ for the normalized
kernel with blocks
$$
 K_\lambda(A;x,y)_{\mu\mu'}
 =\frac{\sqrt{D_\lambda} A_{\mu\mu'}}
        {\sqrt{d_\mu d_{\mu'}}}\,
       \phi_{\lambda\mu,x}^*\phi_{\lambda\mu',y}.
$$
For labels outside the support omit blocks with either embedding
missing. Let $\circ$ denote entrywise multiplication.

There are symmetric real matrices $D^W_{\nu\lambda}$ on $\mathcal M$,
zero on missing rows and columns, such that
$$
 W(t)K_\lambda(A)=\sum_\nu K_\nu(D^W_{\nu\lambda}\circ A),\qquad
 D^W_{\nu\lambda}=D^W_{\lambda\nu}\succeq0 . \tag{5}
$$
In fact the coordinate formula of [the matrix proof](matrix.md)
gives the expansion for $t$ with entries
$(D_\lambda/D_\nu)^{1/2} c_{\lambda\nu}(\mu)c_{\lambda\nu}(\mu')$
from the two signed contractions. We take zero where either is
absent. For each fixed $\mu,\mu'$ the individual normalized blocks
are orthonormal in the integrated Hilbert–Schmidt inner product
over the two points. Self-adjointness of multiplication by $t$
therefore gives symmetry in $\lambda,\nu$.
For general $W$ apply its polynomial to this full signed graph
separately at each $\mu,\mu'$ using only labels supporting both types.
The same finite padding rule as above applies. This proves the
expansion and both symmetries.

To prove positivity, apply the expansion to the all-ones matrix.
The left side is a positive semidefinite kernel, since a positive
matrix argument gives a Gram kernel by factoring the matrix.
Take the integrated inner product with $K_\nu(zz^T)$ for any real $z$.
By orthogonality the result is $z^T D^W_{\nu\lambda}z$, which is
nonnegative by the sampling argument above. This proof uses no
simultaneous choice of signs.

## Varying type sets and matrix weights

We allow arbitrary stabilizer multiplicity spaces $U_\mu$.
Use the full fiber $\bigoplus E_\mu\otimes U_\mu$ and interpret
$A_{\mu\mu'}$ in the definition of $K_\lambda(A)$ as a matrix
block tensoring the indicated spherical coefficient. The product
$D\circ A$ scales each full matrix block by $D_{\mu\mu'}$.
It preserves positivity for positive semidefinite $D$ by the
Schur product theorem after repeating its rows and columns.
Equation (5) holds blockwise, and orthogonality gives the ordinary
Hilbert–Schmidt inner product of the coefficient matrices at
equal ambient labels. This is the normalization of
[the matrix proof](matrix.md).

Let $I_\lambda$ consist of all types occurring at $\lambda$.
On $\bigoplus_{\mu\in I_\lambda} U_\mu$ use **any** real positive
semidefinite symmetric matrix $Y_\lambda$ of Hilbert–Schmidt norm one.
Extend by zero on the missing types. Put
$$
 L_{\lambda\nu}=D^W_{\lambda\nu}\circ Y_\nu,\qquad
 A_{\lambda\nu}=\sqrt{D_\lambda D_\nu}
    \sum_\mu\frac{\operatorname{tr}
          ((Y_\lambda)_{\mu\mu}(Y_\nu)_{\mu\mu})}{d_\mu}.
$$
Each $L_{\lambda\nu}$ is positive semidefinite supported on
the common types. It need not equal $L_{\nu\lambda}$.
The real scalar matrix $A$ is symmetric with nonnegative entries
and positive diagonal. By orthogonality of distinct stabilizer
embeddings, the squared diagonal norm of
$K_w=\sum_{\lambda\in S} w_\lambda K_\lambda(Y_\lambda)$
is $w^TAw$, whereas its integrated squared norm is $w^Tw$.

For $v>0$ on $S$ set $N=\sum v_\lambda^2$ and put
$$
\begin{aligned}
 P&=v^T A v/N,\\
 q_W&=\inf_{z_\lambda^T Y_\lambda z_\lambda=1}
 \frac1N\sum_{\lambda,\nu\in S}v_\lambda v_\nu
 \sqrt{(z_\lambda^TL_{\lambda\nu}z_\lambda)
       (z_\nu^TL_{\nu\lambda}z_\nu)} .
\end{aligned}
$$
Each $z_\lambda$ uses its full eligible coordinate space,
including null directions when $Y_\lambda$ is singular.
The infimum is finite and nonnegative. The sum is over ordered
pairs, including loops. For $-1<c<q_W$ with $W(t)\le c$ for $-1\le t\le s$ we get
$$
 A(n,s)\le \frac{1-c}{q_W-c}P . \tag{6}
$$

The universal and row-dependent lower estimates on the projected
objective apply as before. Indeed take $K=K_v$, of price $P$.
At each $\lambda$, draw a unit eigenvector $e$ of $Y_\lambda$
of eigenvalue $y>0$ with probability $y^2$, using a fixed orthonormal
eigenbasis. Then $z_\lambda=e/\sqrt y$ is admissible and
$\mathbb E z_\lambda z_\lambda^T=Y_\lambda$.
The two factors under each square root have equal expectation,
since
$$
 \operatorname{tr}(Y_\lambda L_{\lambda\nu})
       =\operatorname{tr}(Y_\nu L_{\nu\lambda})
$$
by (5). By Cauchy–Schwarz,
$$
 q_W\le\frac{\sum_{\lambda,\nu}v_\lambda v_\nu
                \operatorname{tr}(Y_\lambda L_{\lambda\nu})}{N}
     =\overline W
$$
by (5) and integration. In particular $q_W\le1$.

## Proof of the mixed bound

Adapt the fixed-point step of
[the matrix graph theorem](../../a57/matrix.md).
Let
$$
 a_\lambda=1+c+\frac{(q_W-c)N(Av)_\lambda}{(v^T A v)v_\lambda},
 \qquad
 T_\lambda(w)=\inf_{z^T Y_\lambda z=1}\sum_{\nu\in S}
             w_\nu z^T L_{\lambda\nu}z .
$$
The function $T_\lambda$ is continuous on the closed nonnegative cone
even when $Y_\lambda$ is singular. Upper semicontinuity follows
from the infimum of linear functions. For lower semicontinuity
observe that if $w_i\to w$ in this cone, then for every $0<\eta<1$
eventually $w_i\ge(1-\eta)w$ componentwise. Use monotonicity and
homogeneity of $T_\lambda$.
For $\epsilon>0$ the map on the unit simplex with coordinates
$(w_\lambda+T_\lambda(w)+\epsilon)/a_\lambda$ normalized to sum
one is continuous and has a positive fixed point by Brouwer.
Let $R$ be its normalizing sum before division.
Multiply $R a_\lambda w_\lambda=w_\lambda+T_\lambda(w)+\epsilon$
by $v_\lambda^2/w_\lambda$ and sum. Arithmetic-geometric means
on the two orientations of each nondiagonal pair, with simultaneous
approximating vectors for the finitely many $T_\lambda(w)$, give
$R(1+q_W)N\ge(1+q_W)N$ after sending the approximation errors
to zero at this fixed positive $w$.
Take a convergent subsequence of the fixed points as $\epsilon$
decreases to zero. Since $R\ge1$ this gives a nonzero $w\ge0$ with
$$
 \sum_{\nu\in S} w_\nu L_{\lambda\nu}
 \succeq (a_\lambda-1) w_\lambda Y_\lambda .
$$
Indeed the scalar bound on $T_\lambda(w)$ gives the inequality
by rescaling vectors with positive $Y_\lambda$ norm. On null
vectors it follows from positivity. This holds on the eligible
coordinates, hence also on the entire fiber of multiplicities
since the missing rows and columns are zero.

Now $K_w$ is positive semidefinite.
By (5), $(W(t)-c)K_w$ is a sum of Gram kernels, including the terms
outside the support. Its integrated inner product with $K_w$ is at
least
$$
 \frac{(q_W-c)N}{v^TA v}
 \sum_{\lambda\in S}\frac{(Av)_\lambda w_\lambda^2}{v_\lambda}
 \ \ge\ \frac{(q_W-c)N}{v^TA v}\, w^TA w .
$$
The last inequality uses nonnegativity of the entries of $A$,
pairing the two orientations by arithmetic-geometric means.
On the diagonal this inner product is $(1-c)w^TA w$.
Use the same signed-measure test as for a single type to get (6).

When $W(t)=t$, all types are common of multiplicity one,
$Y_\lambda=Y/\|Y\|_{\rm HS}$ with $\operatorname{diag}Y=1$,
and simultaneous positive signs are available,
$L_{\lambda\nu}=C_eYC_e/\|Y\|_{\rm HS}$ on each edge. The formula
recovers the mixed inequality used in [the upper construction](mixture.md).
