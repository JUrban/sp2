# Gaussian curves and the packing benchmark

For the [matrix entropy criterion](entropy.md), a family of curves
on a single real variable has
$$
 \inf E e^{-2D}=4 .
$$
Here the infimum is for the Gaussian kernels below, interpreted by
finite approximation. In particular
$$
 \boxed{\quad\limsup_{n\to\infty}\Delta_n^{2/n}\le e/(2\pi).\quad}
$$
This recovers the benchmark exponent by a heat multiplier, ordinary
Gaussian integration and finite permutation symmetries. It does not
use any spherical or orthogonal-group representation estimates.
It gives no strict exponential saving over the benchmark.

## Curves

Choose $p\ge1$, a diagonal $p$ by $p$ matrix $B$ with entries
$0\le b_j<1$, and a real column $u$ of length $p$. Set
$$
 K=(I-B^2)^{-1},\qquad v=(I-B)u,\qquad
 a=1+2u^T(I-B)u,\qquad
 M=\begin{pmatrix}a&v^T&v^T\\v&I&-B\\v&-B&I\end{pmatrix}.
$$
For each $x\in\mathbb R$ use the real symmetric integral kernel on
$L^2(\mathbb R^p)$
$$
 A(x;y,z)=C\exp\left(-\tfrac14 (x,y,z)^T M (x,y,z)\right).
$$
Normalize so $\int\operatorname{tr}A(x)^2\,dx=1$.
Completing the square replaces $y,z$ by $y+ux,z+ux$ in the
lower block and leaves $x^2$ in the quadratic form, so $M>0$.
The kernel is positive semidefinite by expanding $\exp(y^TBz/2)$
in powers of its nonnegative-coefficient monomials in the products
$y_j z_j$. Termwise integration is justified first for test functions
of compact support, then by continuity of the Hilbert–Schmidt operator.
The squared kernel is a centered Gaussian density of precision $M$.
Thus
$$
 E=\int\|\partial_x A\|_{\rm HS}^2=a/4
$$
by the variance of the first component of $M(x,y,z)^T$.

## Entropies by elementary traces

Let $S(R)=-\operatorname{tr}R\log R$ for a positive trace-one
operator. Define
$$
 H(r)=(1+r)\log(1+r)-r\log r,\qquad
 h(s)=H((\sqrt s-1)/2)\quad (s\ge1).
$$
We will use
$$
 S\left(\int A(x)^2\,dx\right)=\operatorname{tr}h(K+uu^T),\qquad
 S(A(x)^2/\varphi(x))=\operatorname{tr}h(K),
 \qquad \varphi(x)=\frac{e^{-x^2/2}}{\sqrt{2\pi}} .
 \tag{1}
$$
Indeed the $y$ covariance under the squared kernel is $K+uu^T$,
and conditional on $x$ it is $K$ with mean $-ux$.
For either operator, let $\Sigma$ be this covariance and translate
the mean to zero. The kernel at $y,y'$ is the diagonal value at
$(y+y')/2$ times $e^{-|y-y'|^2/8}$. This follows by adding the
two quadratic forms before integrating the common variables, since
the diagonal $y$ block of $M$ equals $I$.
In a basis diagonalizing $\Sigma$ it therefore factors, with
one-dimensional factors for eigenvalues $s$ given by
$$
 R_s(y,y')=(2\pi s)^{-1/2}
 \exp\left(-\frac{(y-y')^2}{8}-\frac{(y+y')^2}{8s}\right).
$$

For completeness the trace of the $l$th power is the cyclic Gaussian
integral
$$
 \operatorname{tr}R_s^l
 =\prod_{j=0}^{l-1}\left(\cos^2(\pi j/l)+s\sin^2(\pi j/l)\right)^{-1/2}
 =\frac{(1-r)^l}{1-r^l},
 \qquad r=\frac{\sqrt{s}-1}{\sqrt{s}+1}.
$$
The first equality diagonalizes the cyclic differences and sums on
the Fourier basis. For the second, each factor inside parentheses
is $|1-r e^{2\pi i j/l}|^2/(1-r)^2$.
The integral is valid for $l\ge2$ by the Hilbert–Schmidt product
formula. Positivity and trace one also follow by directly factoring
the Gaussian kernel as a sum of rank-one terms using its mixed
exponential. The sum of their traces is the integral on the diagonal.
Thus the eigenvalues are $(1-r)r^j$, $j\ge0$, ignoring zeros.
Indeed the spectral probability measure assigning mass $\lambda$
at every eigenvalue $\lambda$ has all moments specified by these
traces, and polynomials are dense on $[0,1]$. Its entropy is $h(s)$.
This proves (1).

In particular the conditional expression from the entropy criterion is
$$
 D=-\tfrac12\log(2\pi e)
       +\operatorname{tr}h(K+uu^T)-\operatorname{tr}h(K).
 \tag{2}
$$

## The remaining one-dimensional integral

For $0<t<1$ put
$$
 W(t)=1+u^T(K-t^2 I)^{-1}u,\qquad w(t)=\frac4\pi\sqrt{1-t^2}.
$$
Then
$$
 \operatorname{tr}h(K+uu^T)-\operatorname{tr}h(K)
         =\tfrac12\int_0^1\log W(t)\,dt,\qquad
 a=\int_0^1 w(t)W(t)\,dt .
$$
For the first identity $2h(s)=\int_0^1\log[(s-t^2)/(1-t^2)]\,dt$
by differentiation for $s>1$ and continuity at $1$.
Use the rank-one determinant formula. For the second,
$\int_0^1 w(t)/(s-t^2)\,dt=2(1-\sqrt{1-1/s})$
by $t=\sin\theta$, valid also at $s=1$.
Thus
$$
 E e^{-2D}
 =\frac{\pi e}{2}\frac{\int w W}{\exp\int \log W}
 \ge \frac{\pi e}{2}\exp\left(\int_0^1\log w(t)\,dt\right)
 =4 . \tag{3}
$$
This is Jensen's inequality, with $\int_0^1\log(1-t^2)\,dt=2\log2-2$.

To approach equality, put $y=1-t^2$. The identity
$$
 y^{-1/2}=\frac2\pi\int_0^\infty\frac{dz}{z^2+y}
$$
has positive finite Riemann sums from below increasing to the integral.
For instance use the right endpoints of mesh $2^{-j}$ on $[0,2^j]$.
For a sum $S_j$ use $W=1+C S_j$ with any $C>0$, realized by
diagonal entries of $K$ equal to $1+z^2$ and squared entries of
$u$ equal to the scaled quadrature weights.
The quotient in (3) is invariant under scaling $W$.
Divide by $C$, send $C$ to infinity for a fixed sum and then
$j$ to infinity. The sums are bounded below uniformly by a positive
constant and above by $y^{-1/2}$, so dominated convergence applies to
both integrals. The product $w W$ after rescaling tends to a constant,
establishing the claimed infimum.

## Passing to finite matrix curves

For fixed $p,B,u$ choose real finite-rank orthogonal projections $P_j$
increasing strongly to the identity, and smooth scalar cutoffs
$0\le f_j\le1$ equal to one on $[-j,j]$, zero outside $[-j-1,j+1]$
and with uniformly bounded derivatives.
The fields $f_j P_j A P_j$ converge in Hilbert–Schmidt $H^1$ to $A$
by dominated convergence. Their integrated squares converge in trace
norm to $\int A^2$, by Cauchy–Schwarz and the trace norm product
inequality for two Hilbert–Schmidt operators. Normalize to unit
squared integral. The normalizing factors tend to one.
The integrated matrix entropies have lower limit at least the
entropy of $\int A^2$, by eigenvalue convergence and Fatou's lemma.
For the local terms $\int\operatorname{tr} A^2\log A^2$
there is full convergence. Indeed for any $0<q<1$, the absolute
value of $\lambda\log\lambda$ on a fixed bounded range is at most
$C_q\lambda^q$. Each ordered eigenvalue of a compressed square is
bounded by the corresponding eigenvalue of $A^2$ by the minimum-maximum
principle for the positive operators before squaring.
The latter eigenvalues are $\varphi(x)$ times products of fixed
geometric sequences by (1). Their $q$th powers are integrable
and summable, also after allowing bounded normalizing factors.
This proves the assertion by dominated convergence. Consequently
the lower limit of the finite $D$ values is at least (2), and
the energies converge. Apply [the finite entropy criterion](entropy.md)
and then (3) with the limiting parameters to obtain the packing claim.
