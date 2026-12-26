# Audit of the sharp entropy constant at b80c5cf

I found no mathematical error in [sharp.md](../../a35/beyond/sharp.md). The entropy bound has best possible constant $4n$ for every fixed $n$, with finite matrix size allowed to vary. The Nash bound follows with the stated constant. Sharpness of the Nash bound in each fixed dimension would be a separate claim.

## Heat and regularity

Compression to the range of $\rho$ is legitimate. In a finite basis of its kernel, $\int\|A(x)e\|^2=0$ for every basis vector $e$. Hence $A$ equals its compression almost everywhere, as do the weak derivatives. Its energy $E$ is strictly positive by compact support and normalization. Boundedness gives $R=A^2\in H^1$ with $\partial R=A\partial A+(\partial A)A$ by the weak product rule. The local entropy integral is finite by compact support, finite size and continuity of $x\log x$ at zero.

At each positive semidefinite $X$, the supremum for $M_s$ in the proof is over unrestricted complex matrices. The two off-diagonal entries can be optimized separately even when $Y$ is Hermitian. The supremum over a countable dense set is the same, proving measurability as well as joint convexity. At a zero denominator in the original field, both eigenvalues of $A$ vanish, hence the corresponding entry of the derivative of $R$ vanishes. The paired multiplier calculation gives $I_s(R)\le E/[s(1-s)]$ for $0<s<1$.

For the score interpolation, the cross term of $M_s(X,Y+cX)$ is $2c\sum_{i:x_i>0}Y_{ii}$ in the diagonalizing basis for real $c$, whenever $M_s(X,Y)$ is finite. Its absolute value is at most $2|c|\sqrt{M_s(X,Y)\operatorname{tr}X}$. Thus one can integrate first in the output variable for each fixed input point, using the zero mean score and its second moment $1/t$. The optimizer is $a=n/(n+tI_s(R))$, giving precisely (2).

The positive-time entropy identity uses covariance $tI_n$, so $\partial_t R_t=\Delta R_t/2$. For Hermitian $Y$,
$$
 d\log(X)[Y]=\int_0^\infty (X+uI)^{-1}Y(X+uI)^{-1}\,du,
 \qquad \|d\log(X)[Y]\|\le\|Y\|/\lambda_{\min}(X) .
$$
Taking the trace after multiplying by $X$ gives $\operatorname{tr}Y$. In particular the trace derivative of $X\log X$ has the asserted form without assuming commutation. The support bounds in the source imply for every compact positive time interval
$$
 \lambda_{\min}(R_t(y))\ge c G_t(y)e^{-C|y|},\qquad
 \|\nabla R_t(y)\|+\|\Delta R_t(y)\|\le C(1+|y|^2)G_t(y)e^{C|y|}.
$$
Here $c>0$ may depend on the compressed $\rho$. The log is bounded by $C(1+|y|^2)$ and its first derivatives by a polynomial times $e^{2C|y|}$. This suffices for differentiation under the integral and integration by parts. The log divided difference formula includes repeated eigenvalues by continuity. All the quadratic expressions integrated in $s$ are nonnegative.

For $t\downarrow0$, the bounded approximate identities give convergence at Lebesgue points. Uniform integrability outside a sufficiently large ball follows from $|x\log x|\le C\sqrt{x}$ on bounded intervals and a Gaussian bound on the convolution there, uniform for $0<t\le1$. For $t\to\infty$, the upper matrix bound and operator monotonicity of the log imply
$$
 D_t\le\int \operatorname{tr}R_t(y)\big(\log G_t(y)+C|y|/t\big)\,dy.
$$
The mixed trace with $\log\rho$ cancels because $\int R_t=\rho$. The scalar density is a compactly supported input convolved with $G_t$, so the right side is $-\frac n2\log(2\pi e t)+O(t^{-1/2})$. No uniformity in matrix size is needed for either limit.

## Logarithmic averaging and Nash

Integrating the bound for $I_s(R_t)$ over time from zero to $T$ gives $n\log(1+TI_s(R)/n)$. This is integrable in $s$ by the bound above. The pairing of ordered entries in the proof gives multiplier $2(1+u)/(1-(1-u^2)x^2)$ with $x=|2s-1|$. Uniform $s$ makes $x$ uniform. The weighted integral uses
$$
 \int_0^1\frac{\sqrt{1-x^2}}{1-(1-u^2)x^2}\,dx
 =\int_0^\infty\frac{dt}{(1+t^2)(1+u^2t^2)}
 =\frac{\pi}{2(1+u)}.
$$
This includes $u=0,1$. For $w=2\sqrt{s(1-s)}/\pi$ the integral of each nonzero pair multiplier times $w$ is one, $\int w=1/4$, and $-\int\log w=\log(\pi e/2)$. Jensen at finite $T$ therefore gives
$$
 D\le\frac n2\log\left(\frac{1/(4T)+E/n}{4}\right)+o(1).
$$
The finite-$T$ order also avoids needing a lower bound on $I_s$ to pass a logarithm through a limit.

For the final Jensen step the two marginals of the overlap law give $D$ as stated. Terms of zero weight do not contribute, and all eigenvalues of the compressed $\rho$ are positive. One can avoid any measurable eigenbasis choice by using the squared overlap $\operatorname{tr}(P_i Q_j)$ of the spectral projections for distinct eigenvalues, counted with their ranks through these traces. This proves $e^{-D/2}\le\|\int A\|_{\rm HS}$, hence the second inequality with power $4/n$.

## Sharpness

I checked [the Gaussian construction](../../a35/beyond/gaussian.md). After translating $y,z$ conditionally on $x$ the precision has scalar block $1$ and the remaining inverse precision has $yy$ block $K$. Thus the conditional and unconditional covariances are $K,K+uu^T$. The squared kernel is a Gaussian density, giving energy $a/4$. The local and integrated operator kernels have the claimed midpoint and difference factorization. The cyclic trace of the one-dimensional factor with covariance $s$ is $(1-r)^l/(1-r^l)$ with $r=(\sqrt s-1)/(\sqrt s+1)$, including $l=1$ by the trace-one normalization. These moments characterize the probability measure weighting each eigenvalue by itself on $[0,1]$. They give the geometric spectrum and entropy $h(s)$ in the source.

For the rank-one change, $2h'(s)=\int_0^1(s-t^2)^{-1}dt$ for $s>1$, with the primitive extending to $s=1$. The determinant lemma gives the stated $\int\log W$. Also $\int w(t)/(s-t^2)\,dt=2(1-\sqrt{1-1/s})$ for the Gaussian construction's weight $w(t)=4\sqrt{1-t^2}/\pi$. At $s=(1-b_i^2)^{-1}$ this equals $2(1-b_i)$, as required for the energy. The finite positive quadratures for $(1-t^2)^{-1/2}$ are increasing by dyadic refinement and extension, bounded below uniformly by a positive constant and above by that target. The two limits in the ratio of the weighted arithmetic and geometric means are valid by dominated convergence. They drive $E e^{-2D}$ to $4$.

For each fixed Gaussian construction, cutoff and finite orthogonal compression give convergence in Hilbert–Schmidt $H^1$ and trace norm convergence of the integrated square. The entropy of the latter is lower semicontinuous by Fatou on the ordered eigenvalues. The local terms converge by domination by $C_q$ times the $q$th powers of the original ordered eigenvalues of the square for $0<q<1$, using positivity before compression and the geometric spectra. Hence $\liminf D_j\ge D$ and $\limsup E_j e^{-2D_j}\le E e^{-2D}$. This is the needed direction. Finally for $A_1^{\otimes n}$ evaluated at independent coordinates, normalization persists, $E_n=nE_1$ and $D_n=nD_1$ by tensor products and Fubini. Thus the finite compactly supported class approaches $4n$.
