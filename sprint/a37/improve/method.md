# Radial Laplace design for the packet

The product method benefits from moving the correction **into the Laplace transform of the radial density**. This changes the long-range estimate into vertical-line tests of the exact Gaussian transform from [the stationary spectral obstruction](../../a42/obstruction.md). One may tune several vertical lines simultaneously for different distance ranges.

Let $D_*$ be the desired ratio, $c=(D_*-1)/2$, $g=(1+\ell_*)/4$, $d=1.999999$, $N=dm$. For a spectral density $p(y)$ on Euclidean space consider its probability law $\rho(t)dt$ in $t=\pi\|y\|^2/(mc)$, assuming rotational symmetry. Design it by
$$
 M(a)=\int_0^\infty \rho(t)e^{-mat}dt=(1+a/d)^{-N}\prod_j Q_j((1+a/d)/2)^{N_j}
$$
where $Q_j((1+a/d)/2)$ are real positive quadratics normalized to one at $a=0$. Require $2\sum N_j<N$ for the integer exponents. Expansion in $1+a/d$ gives a real linear combination of gamma densities of rate $N$ and shapes $N-k$, with $k$ a nonnegative integer $<N$. The mass is one. To obtain positivity and the reciprocal bound, establish
$$
 \rho(t)\ge c_0\frac{N^N}{\Gamma(N)}t^{N-1}e^{-Nt}
$$
for $t>0$ with an absolute constant $c_0>0$. This also works for odd $n$ and nonintegral $N$.

Write $J(r)=\sum_j(N_j/N)\log Q_j(r)$ and $a=d(2r-1)$. The needed estimates, with constants to be fixed, have the form
$$
 NJ(r)\ge-C,\qquad
 \sum_j(N_j/N)\log|Q_j(r(1+iu))|-J(r)
 \le \frac{1-\epsilon}{2}\log(1+u^2).
$$
Include $1+r^2J''(r)>\epsilon'$ for the quantitative saddle. On the Bromwich line through $a$ the inverse transform integrand divided by its real-saddle value has modulus at most $(1+u^2)^{-N\epsilon/2}$. The saddle condition $2rt=1-rJ'(r)$ has a positive solution for every $t>0$ by continuity and the degree condition. The vertical-line integral is positive to order $1/\sqrt N$ by a third derivative estimate on the logarithm. Restoring factors and comparing with Stirling gives the stated gamma lower bound.

To convert this to a reciprocal estimate, the radius law under $p_c(y)=c^{-m}e^{-\pi\|y\|^2/c}$ is gamma of rate and shape $m$. The ratio of its square to the lower bound above integrates to the familiar Laguerre quotient with $\alpha=d-1$, now valid for nonintegral $\alpha m$.

## Exact Fourier control from vertical lines

Write $\psi(R)$ for the Fourier transform at $v$ with $R=\pi\|v\|^2/m$. For $\Re w>0$ Gaussian integration and polar coordinates give
$$
 \frac{m^m}{\Gamma(m)}\int_0^\infty R^{m-1}\psi(R)e^{-mwR}dR=w^{-m}M(c/w).
$$
The right hand side is absolutely integrable on each vertical line by $|M(c/w)|\le 1$. For $w=\beta+iy$ define
$$
 \mu(w)=\frac{\log|M(c/w)|}{m}-\log|w|.
$$
If $\mu\le B_\beta$ on the line, then Bromwich inversion there gives
$$
 |\psi(R)|\le \operatorname{poly}(m)\exp\bigl[m(B_\beta+\beta R-1-\log R)\bigr]
$$
uniformly on fixed compact subintervals of $R>0$. For the tails of integration just take $|y|>2e^{-B_\beta}$ and use the power decay. The special choice $\beta=g$ tests precisely the obstruction on its distinguished line.

For a fixed interval $R\in[l,u]$, apply the packet estimate with a Gaussian on this interval of exponent $C=h-g\ge0$. Put $\kappa=h+g$. We need
$$
 B_\beta+(\beta-g)R+hR-1-\log(hR)+E<-\delta
$$
for a fixed positive margin $\delta$, where $E$ denotes any of
$$
 \log\kappa+e_0-l h^2/\kappa,\qquad
 e_j-I_-(\kappa Y_{j+1}),\qquad e_{\rm last}
$$
from the opposite residual cap bounds, with the same notation as the prior product proof. Only the two endpoints of $[l,u]$ need checking by convexity. Summing over finitely many intervals costs a constant factor. The short and infinite ranges admit simpler estimates using positivity of the probability law.
