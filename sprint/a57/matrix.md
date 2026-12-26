# A finite graph inequality with several stabilizer types

Here is a way to gain a polynomial factor in the dimension by mixing
a family of interlacing stabilizer weights. It also gives a finite
inequality for unequal, widely separated choices of stabilizer weights.
See [the numerical application](mixed.md) for effective exponents.

## Setup

Let a finite rectangular box of ambient weights $\lambda$ with $p$
rows strictly interlace **every** member of a finite family $\mathcal M$
of stabilizer weights $\mu$ with $p-1$ rows. Assume all listed lengths
positive and $n\ge 2p+4$. Let $D_\lambda$ and $d_\mu$ be the representation
dimensions and $J_e(\mu)$ the symmetric transition weight on a unit
edge $e$. We may take any induced subgraph of this box.
Use the real representations and multiplicity-one facts of
[the Casimir calculation](../a34/casimir.md).

Let $Y$ be any real positive definite matrix indexed by $\mathcal M$,
with diagonal 1. Write $\|z\|_Y^2=z^TYz$. For edge $e$ put
$C_e=\operatorname{diag}_\mu\sqrt{J_e(\mu)}$. Given a positive
vector $v$ on the subgraph, put $N=\sum v_\lambda^2$,
$B=\sum\sqrt{D_\lambda}v_\lambda$ and
$$
 q=\min_{\|z_\lambda\|_Y=1}\frac2N
 \sum_{e=\{\lambda,\nu\}}v_\lambda v_\nu
 \|C_e z_\lambda\|_Y\|C_e z_\nu\|_Y,
 \qquad P=\frac{B^2}{N}\frac{\sum_\mu 1/d_\mu}{\operatorname{tr}(Y^2)}.
 \tag{1}
$$
This minimum is simultaneous over one real vector at each vertex.
For $-1<s<q$ the size of any spherical code in $S^{n-1}$ with
off-diagonal inner products at most $s$ satisfies
$$
 A(n,s)\le\frac{1-s}{q-s}P. \tag{2}
$$

If $\lambda_1+p-1\le n-2p$ on the graph then $0\le q<.95$.
Indeed choose all $z_\lambda$ equal to the same coordinate basis
vector and use the [first-row estimate](README.md#1-graph-bound-and-the-first-row).
With $s=q-2(1-q)/n$ the [annulus argument](../a34/README.md)
then gives for any packing
$$
 \log\Delta_n\le 1+\log((n+2)/2)-\log(1-.9^n)+\log P+
 \frac n2\log((1-q)/2). \tag{3}
$$

## Consistent signs

Put $W=\mathbb R^n$ and fix a unit vector $o$. Let
$\phi_{\lambda\mu}:E_\mu\to V_\lambda$ and
$U_{\lambda\nu}:V_\nu\to W\otimes V_\lambda$ be isometric
intertwiners at the stabilizer and ambient groups, respectively. Write
$$
 U_{\lambda\nu}^*(o\otimes\phi_{\lambda\mu})
 =c_{\lambda\nu}(\mu)\phi_{\nu\mu}.
$$
These coefficients are nonzero and their squares are the directed
transition probabilities. We claim the signs of the maps can be
chosen to make all coefficients positive **simultaneously**.
This requires a compatibility check around the squares in the box.

Consider two different row increments, from $\lambda$ to
$\omega=\lambda+\mathbf e_i+\mathbf e_j$. The two paths give an
orthonormal basis of the multiplicity space of $V_\omega$ in
$W\otimes W\otimes V_\lambda$ by the vector tensor product rule.
The swap of the two vector factors has a one-dimensional $+1$
eigenspace there. Indeed the pair of contractions at
$o\otimes o\otimes\phi_{\lambda\mu}$ gives a nonzero invariant
vector, with entries the products along the two paths. If the swap
were the identity on the multiplicity space, both paths would land
in $\operatorname{Sym}^2_0(W)\otimes V_\lambda$ since the trace
part contains no $V_\omega$. For factors $a,b$ let $T_{ab}$ be the
Casimir coupling, half the difference between the joint and summed
individual Casimirs. Then $T_{12}$ would be scalar by the symmetric
traceless restriction and $T_{13}=T_{23}$ by the swap. Their sum
$T_{12}+T_{13}+T_{23}$ is scalar by the total Casimir.
This would make $T_{23}$ scalar, yet the two paths give its distinct
eigenvalues $\lambda_i-i+1$ and $\lambda_j-j+1$.
This proves the assertion about the eigenspace.

Consequently the ratio of the two path products is independent of
$\mu$. Fix a reference stabilizer weight and choose the signs of
the upward $U$ to make all its contractions positive. For every other
$\mu$ now choose the signs of $\phi_{\lambda\mu}$ from the lower
corner by positive upward propagation. Any two monotone paths to
a vertex differ by swaps on squares, so this is consistent. Choose
reverse intertwiners by normalized adjoints as in the Casimir
calculation. This gives positive reverse coefficients as well.
Transport these identities to other directions $x$ by a rotation
sending $o$ to $x$, choosing the same rotation for all maps at $x$.

## A positive vector

There exists $w\ge0$, $w\ne0$, such that for every $\lambda$
$$
 \sum_{\nu\sim\lambda}w_\nu C_eY C_e
 \succeq \left(s+\frac{(q-s)N\sqrt{D_\lambda}}{Bv_\lambda}\right)
 w_\lambda Y,\qquad e=\{\lambda,\nu\}. \tag{4}
$$
To see this put $a_\lambda=1+s+(q-s)N\sqrt{D_\lambda}/(Bv_\lambda)>0$
and define
$$
 T_\lambda(w)=\min_{\|z\|_Y=1}\sum_{\nu\sim\lambda}
 w_\nu\|C_e z\|_Y^2 .
$$
For $\epsilon>0$, divide $w_\lambda+T_\lambda(w)+\epsilon$
by $a_\lambda$ in each coordinate and normalize the result to sum
one. This is a continuous self-map of the compact simplex, so there
is a positive fixed point by Brouwer. Write $L$ for the sum before
normalization there. With minimizing vectors $z_\lambda$, multiply
$$
 L a_\lambda w_\lambda=w_\lambda+T_\lambda(w)+\epsilon
$$
by $v_\lambda^2/w_\lambda$ and sum. For each reversed pair of
terms apply the arithmetic-geometric mean inequality. This gives
$$
 L(1+q)N\ge N+2\sum_e v_\lambda v_\nu
 \|C_e z_\lambda\|_Y\|C_e z_\nu\|_Y\ge(1+q)N.
$$
Thus $L\ge1$. Passing to a convergent subsequence of fixed points
as $\epsilon\downarrow0$ proves (4), including coordinates where
the limit vanishes.

## Kernels

For a positive semidefinite matrix $A$ indexed by $\mathcal M$
define a kernel on the fiber $\bigoplus E_\mu$ with blocks
$$
 K_\lambda(A;x,y)_{\mu\mu'}=
 \frac{\sqrt{D_\lambda} A_{\mu\mu'}}{\sqrt{d_\mu d_{\mu'}}}
 \phi_{\lambda\mu,x}^*\phi_{\lambda\mu',y}.
$$
It is a Gram kernel by factoring $A$ as a Gram matrix. For
$t=x\cdot y$, orthogonal projection onto the ranges of the
$U_{\lambda\nu}$ and the consistent signs give
$$
 t K_\lambda(A)=\sum_{\nu\sim\lambda} K_\nu(C_e A C_e)
    +\text{a Gram kernel}.
$$
Indeed detailed balance gives
$(D_\lambda/D_\nu)^{1/4}c_{\lambda\nu}(\mu)=\sqrt{J_e(\mu)}$.
Set $K=\sum_\lambda K_\lambda(w_\lambda Y)$.
By (4), $(t-s)K$ is the sum of an extra Gram kernel and
$$
 \sum_\lambda K_\lambda\left(
  \frac{(q-s)N\sqrt{D_\lambda}}{Bv_\lambda} w_\lambda Y\right).
$$

For any two Gram kernels their pointwise Hilbert–Schmidt inner
product sums to a nonnegative number over all ordered pairs of
points, by the squared-norm identity. Moreover on a set of $k$
points
$$
 \sum_{x,y}\langle K_\lambda(Y;x,y),K_\lambda(Y;x,y)\rangle_{HS}
 \ge k^2\operatorname{tr}(Y^2).
$$
Indeed put $Z_\mu=\sum_x\phi_{\lambda\mu,x}\phi_{\lambda\mu,x}^*/d_\mu$.
Expanding the left side gives
$D_\lambda\sum_{\mu,\mu'}Y_{\mu\mu'}^2\operatorname{tr}(Z_\mu Z_{\mu'})$.
Each $Z_\mu$ has trace $k$. Subtract $kI/D_\lambda$ inside each
factor. The centered contribution is nonnegative by the Schur
product theorem and the Gram matrix of centered operators. The
constant contribution is exactly the claimed right side.

Write $B_w=\sum_\lambda\sqrt{D_\lambda}w_\lambda$.
The squared norm of $K(x,x)$ is $B_w^2\sum_\mu 1/d_\mu$ by
orthogonality of the different stabilizer summands and $Y_{\mu\mu}=1$.
Applying these observations to a code gives
$$
 k(1-s)B_w^2\sum_\mu1/d_\mu
 \ge\sum_{x,y}(t-s)\|K(x,y)\|_{HS}^2
 \ge k^2\operatorname{tr}(Y^2)\frac{(q-s)N}{B}
       \sum_\lambda\frac{\sqrt{D_\lambda}w_\lambda^2}{v_\lambda}.
$$
The last sum is at least $B_w^2/B$ by Cauchy–Schwarz. This proves
(2).
