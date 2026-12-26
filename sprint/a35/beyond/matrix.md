# Graph barrier for unrestricted positive matrix coefficients

The [Airy lower estimate](lower.md) holds as stated for a wider class
of angular quotients. The number of stabilizer types is arbitrary and
their branching multiplicities in the fiber need not be bounded.
This fact also lets us remove a small-angle hypothesis by
[latitude restriction](latitude.md).

## Matrix quotient

Let $G=SO(n)$ and let $H=SO(n-1)$ fix a unit vector $o$. Use the
real tensor representations and branching assumptions in
[Astra 34's calculation](../../a34/casimir.md).
Fix a row count $p$ with $n\ge2p+4$. Consider any finite-dimensional
orthogonal $G$-module $V$ with at most $p$ rows in each irreducible
constituent. Let $E$ be an orthogonal $H$-module with at most $p-1$
rows in each irreducible constituent. Use any nonzero intertwiner
$\Phi:E\to V$ over $H$. Write
$$
 K(g)=\Phi^*\rho_V(g)\Phi,\qquad
 t(g)=\langle o,g o\rangle,\qquad
 A(t)=\|K(g)\|_{\rm HS}^2 .
$$
Bi-equivariance makes the last expression a function of $t$.
With Haar probability measure set
$$
 N=\int_G A(t(g))\,dg,\qquad
 P=A(1)/N,\qquad q=\int_G t(g) A(t(g))\,dg/N .
$$
Then the bounds (1) of [the barrier](barrier.md) and
[the Airy estimate](lower.md) hold for this $P,q$.

To prove this, decompose $E=\bigoplus_\mu E_\mu\otimes U_\mu$ and
$V=\bigoplus_\lambda V_\lambda\otimes W_\lambda$ into irreducibles
and multiplicity spaces. For each pair of interlacing labels use an
isometric embedding $\phi_{\lambda\mu}:E_\mu\to V_\lambda$.
By branching, the corresponding block of $\Phi$ is
$\phi_{\lambda\mu}\otimes B_{\lambda\mu}$, with zero map when
the labels do not interlace. Normalize the resulting Gram matrices by
$$
 A_{\lambda,\mu\nu}
 =\frac{\sqrt{d_\mu d_\nu}}{\sqrt{D_\lambda}}
      B_{\lambda\mu}^* B_{\lambda\nu}.
$$
Each matrix $A_\lambda$ is positive semidefinite on $\bigoplus U_\mu$.
Conversely all finite collections of such matrices with the stated
zero blocks arise by choosing the $W_\lambda$ large enough.
By irreducible orthogonality,
$$
 N=\sum_{\lambda,\mu,\nu}\|A_{\lambda,\mu\nu}\|_{\rm HS}^2,\qquad
 PN=\sum_\mu\frac1{d_\mu}
         \left\|\sum_\lambda\sqrt{D_\lambda}\,A_{\lambda,\mu\mu}
         \right\|_{\rm HS}^2 . \tag{1}
$$
Indeed the unnormalized spherical block
$\phi_{\lambda\mu}^*\rho_\lambda(g)\phi_{\lambda\nu}$
has integrated squared norm $d_\mu d_\nu/D_\lambda$ by averaging
the middle projection. The different $\lambda$ give orthogonal
matrix coefficients. At $g=I$ the only surviving blocks have
$\mu=\nu$.

## The cost estimate with a sum over all stabilizers

At fixed $\lambda$, let $X_{\lambda\mu}$ be the site coordinate
$X_\lambda$ in [the moment proof](moments.md) for type $\mu$.
The key strengthening of the single-type calculation is
$$
 \sum_{\mu\prec\lambda}\frac{d_\mu}{D_\lambda}
                  \exp(X_{\lambda\mu})\le1, \tag{2}
$$
where the sum uses interlacing stabilizers with at most $p-1$ rows.
In fact the midpoint and trapezoid estimates and (4) of
[the barrier proof](barrier.md) bound each summand by
$$
 (p-1)!\,\frac{V(g^2)\prod_j 2g_j}{V(h^2)}
 \cdot\frac{\rho\prod_j\sqrt{g_j^2-b^2}}{\prod_i h_i}.
$$
The second factor is at most 1 by interlacing. The first factors
sum to **exactly one**. The subintervals
$[(g_j-1/2)^2,(g_j+1/2)^2]$ in the determinant proof of (5)
there tile $[h_{j+1}^2,h_j^2]$ as the label varies, and all choices
can be made independently. This proves (2).

Now write $v_\lambda^{\mu\nu}=\|A_{\lambda,\mu\nu}\|_{\rm HS}$.
Positivity gives $(v_\lambda^{\mu\nu})^2\le
v_\lambda^{\mu\mu}v_\lambda^{\nu\nu}$ by applying Hilbert–Schmidt
Cauchy–Schwarz to the two positive products in the Gram factorization.
Thus for each $\lambda$,
$$
 \sum_{\mu,\nu}(v_\lambda^{\mu\nu})^2
       e^{(X_{\lambda\mu}+X_{\lambda\nu})/2}
 \le\left(\sum_\mu v_\lambda^{\mu\mu}e^{X_{\lambda\mu}/2}\right)^2
 \le\sum_\mu (v_\lambda^{\mu\mu})^2 D_\lambda/d_\mu .
$$
The last step is precisely (2). The cross terms in the second
expression of (1) are nonnegative by positivity. Therefore
$$
 \sum_{\lambda,\mu,\nu}
       (v_\lambda^{\mu\nu})^2 e^{(X_{\lambda\mu}+X_{\lambda\nu})/2}
 \le PN . \tag{3}
$$

## Angular estimate

For the unnormalized spherical block with types $\mu,\nu$, multiply
by $t$ and decompose the two tensor factors $o\otimes\phi_{\lambda\mu}$
and $o\otimes\phi_{\lambda\nu}$ into the vector tensor product.
By the coordinate identity of [the Casimir calculation](../../a34/casimir.md)
the coefficient at each neighboring label $\kappa$ has magnitude
$\sqrt{T_{\lambda\kappa}(\mu)T_{\lambda\kappa}(\nu)}$.
Other components vanish since the probabilities sum to one on the
full graph. After the normalization in (1), detailed balance gives
the magnitude $\sqrt{J_{\lambda\kappa}(\mu)J_{\lambda\kappa}(\nu)}$.
Cauchy–Schwarz on the multiplicity blocks and arithmetic-geometric
means imply
$$
 Nq\le\frac12\sum_{\mu,\nu}
 \left(\langle v^{\mu\nu},J(\mu)v^{\mu\nu}\rangle+
       \langle v^{\mu\nu},J(\nu)v^{\mu\nu}\rangle\right).
 \tag{4}
$$
The bound needs no simultaneous sign conventions on the edges.
Each trial vector is extended by zero to the full graph in that term.

Use the squared-entry law $(v_\lambda^{\mu\nu})^2/N$ on triples.
At a triple use the coordinate
$$
 t_{\lambda\mu\nu}=\log P-(X_{\lambda\mu}+X_{\lambda\nu})/2 .
$$
Equation (3) gives $\mathbb E e^{-t}\le1$.
Crucially, on every common edge the increments of $X_{\lambda\mu}$
and $X_{\lambda\nu}$ agree exactly, because the stabilizer terms in
$X$ are constant over the graph. Thus the ground-state test by
$F(t_{\lambda\mu\nu})$ from [the Airy proof](lower.md) is valid
in both Rayleigh forms of (4). On exits one uses the increment
for the relevant type, because values outside the trial are zero.
We obtain
$$
 1-q\ge \mathbb E\big[(Z'_{\lambda\mu}(t_{\lambda\mu\nu})
                         +Z'_{\lambda\nu}(t_{\lambda\mu\nu}))/2\big].
$$
Apply the two local log inequalities there with this common $t$,
average first over the two types and then over triples. The two
$X$ terms average to $\log P-t$. The same exponential tail estimate
and Jensen step prove (1) of [the Airy proof](lower.md).
Using the constant function $F=1$ instead gives the exact
[finite barrier](barrier.md).

## Included objectives

A single-type graph trial $v$ is given by the scalar coefficients
$A_\lambda=v_\lambda$. The same formulas also bound
[Astra 57's matrix graph objective](../../a57/matrix.md) with
$A_\lambda=v_\lambda Y$ and one copy of each selected type.
Here the matrix definition of $P$ agrees with its cost.
Choose the simultaneous signs proved there. For $C_e$ as in that proof,
the exact matrix angular quotient is
$$
 q=\frac{2\sum_e v_\lambda v_\kappa\operatorname{tr}(Y C_e Y C_e)}
         {(\sum_\lambda v_\lambda^2)\operatorname{tr}(Y^2)}.
$$
The minimum $q_{\rm mix}$ in that objective is at most this number.
Indeed restrict all of its unit vectors to a common vector $z$.
The resulting numerator is the quadratic form with matrix
$2\sum_e v_\lambda v_\kappa C_eY C_e$, with norm defined by $Y$.
Its minimum generalized Rayleigh quotient is at most the ratio of
the traces after multiplying the numerator and denominator matrices
by $Y$. This is exactly the displayed expression. Hence any lower
bound on the objective with $q$ applies also with $q_{\rm mix}$.
