# Logarithmic radial averaging for sphere packing

**Result.** In each dimension from 97 through 4096 the [certificate table](certificates.csv) gives a strict upper bound on the occupied fraction of space for arbitrary packings. Each is less than **0.323 times** the unweighted spherical projection bound for the specified degree. We also obtain a factor $2/e^2+o(1)$ relative to the same construction at proportional degrees in the regime below. These are comparisons to specified finite formulas. They do not establish priority, improve the exponential rate of those formulas, or solve an exact packing density.

The approach uses spherical codes as in [Cohn and Zhao](https://arxiv.org/abs/1212.5966), and the freedom to weight the radial variable in [Sardari and Zargar, Proposition 3.8](https://link.springer.com/article/10.1007/s00208-023-02738-z). See also [Zargar's factor of $1/e$](https://arxiv.org/abs/2407.10697). Our main ingredients are a weight proportional to the logarithmic distance from the outer radius, an estimate using two inverse moments of the Jacobi roots, and a convex bound that tests all center distances by just two evaluations. The finite proof is independent of asymptotic estimates.

## 1. Spherical polynomial and averaging inequality

Use balls of radius one and write $V_n$ for unit ball volume. Let $\mu$ be the probability measure of the first coordinate of a uniform unit vector in dimension $n$, proportional to $(1-t^2)^{(n-3)/2}dt$. Let $G_j$ denote the Gegenbauer polynomial for $\mu$ normalized at 1. The reproducing kernel for degree at most $k$ at the endpoint 1 is
$$
 K_k(t)=\sum_{j=0}^k h_j G_j(t),\qquad
 h_j=\binom{n+j-1}{j}-\binom{n+j-3}{j-2},
$$
where negative lower indices give zero. This follows from the spherical harmonic addition formula. In particular
$$
 \int K_k(t)q(t)\,d\mu(t)=q(1)\qquad(\deg q\le k).
$$
Thus $K_k$ is orthogonal to lower degrees for $(1-t)d\mu(t)$, so is proportional to the Jacobi polynomial $P_k^{((n-1)/2,(n-3)/2)}$ with positive leading coefficient. Let $s$ be its largest root, with $0<s<1/2$. Set
$$
 p(t)=K_k(t)/(t-s),\qquad F(t)=K_k(t)p(t)=(t-s)p(t)^2 .
$$
The polynomial $p$ has nonnegative Gegenbauer coefficients. Indeed it is proportional to the reproducing kernel at $s$ through degree $k-1$ for $(1-t)d\mu(t)$, since it is orthogonal to all polynomials $(t-s)q$ of degree at most $k-1$ in this measure. The factor of proportionality is positive by evaluating at $s$. In the orthogonal basis $K_j$ the coefficients of that kernel are positive, since $K_j(s)>0$ for all $j<k$ by interlacing. The product $F$ is positive definite on the sphere by the Schur product theorem. Its constant coefficient is $F_0=p(1)>0$ by reproduction. Consequently
$$
 F(1)/F_0=K_k(1)=M_{n,k}:=\binom{n+k-1}{k}+\binom{n+k-2}{k-1}.
$$
The unweighted endpoint projection bound used in the table is $B_{n,k}=M_{n,k}((1-s)/2)^{n/2}$.

Let $N=n-1$ and choose $0<D<4$. Put
$$
 R=\sqrt{2/(1-s)}\,e^{D/(2N)},\qquad w(r)=\max\{0,\log(R/r)\}.
$$
The value at zero is irrelevant. For distinct packing centers $z_i,z_j$, integrate over observation points $y$ with $r_i=\|z_i-y\|$, and $t_{ij}$ the cosine of the angle at $y$. Suppose
$$
 \int_{\mathbb R^n}w(r_i)w(r_j)F(t_{ij})\,dy\le0 . \tag{1}
$$
For any finite set of $m$ centers in a ball of radius $L_0$, the addition formula gives a pointwise lower bound $F_0(\sum_i w(r_i))^2$ on the double sum including the diagonal, almost everywhere. Integrate and use Cauchy–Schwarz on the ball of radius $L_0+R$. By (1),
$$
 F_0\,\frac{(m\int w)^2}{V_n(L_0+R)^n}\le m F(1)\int w^2.
$$
Here $\int w=V_n R^n/n$ and $\int w^2=2V_n R^n/n^2$. Divide and take the upper density limit, with boundary effects disappearing. The result is
$$
 \boxed{\displaystyle \Delta_n\le 2\exp[-nD/(2N)]\,B_{n,k}.} \tag{2}
$$
The same argument for the indicator of the ball of radius $\sqrt{2/(1-s)}$ gives $B_{n,k}$ since the angle cosine is then at most $s$ for centers separated by at least two.

## 2. Pair integral in logarithmic coordinates

Fix center distance $d\ge2$. The measure in the two radii is proportional, with a positive factor independent of the radii, to
$$
 (r_1r_2)^{n-2}(1-t^2)^{(n-3)/2}\,dr_1\,dr_2,
 \qquad t=\frac{r_1^2+r_2^2-d^2}{2r_1r_2}.
$$
Indeed in axial and transverse polar coordinates the transverse radius is $\rho=r_1r_2\sqrt{1-t^2}/d$, the volume factor is $\rho^{n-2}$, and the absolute Jacobian from the two radii to axial position and $\rho$ is $r_1r_2/(d\rho)$. The domain has $|t|\le1$.

Write
$$
 a=N\log(R/r_1),\quad b=N\log(R/r_2),\quad
 x=a+b,\quad y=a-b,\quad v=D-2N\log(d/2)\le D .
$$
Now $a,b\ge0$ and
$$
 t=\cosh(y/N)-(1-s)e^{(x-v)/N}.
$$
With $c=(1-s)/N$, define
$$
 g=(t-s)/c,\qquad
 \psi(t)=\frac{p(t)^2(1-t^2)^{(n-3)/2}}{p(s)^2(1-s^2)^{(n-3)/2}} .
$$
Equation (1) is equivalent to nonpositivity of
$$
 \iint_{\substack{a,b\ge0\\ |t|\le1}} ab\,e^{-x}g\,\psi(t)\,da\,db . \tag{3}
$$

Take a cutoff $T>4$, with $T=16$ in the finite certificates. Write $h=T/N$, $E=e^h$ and $Q=\cosh(h)/(2(1-s)N)$. Check
$$
 (1-s)e^{-D/N}>1/2,\qquad
 \cosh h-(1-s)e^{(T-D)/N}<s . \tag{4}
$$
The condition $t\le s$ is implied by
$$
 (1+u^2)/2-su\le(1-s)e^{-v/N},\qquad u=e^{-x/N},
$$
using $|y|\le x$. The left side is convex. For $v\le0$ the inequality holds at $u=0,1$, hence throughout. For $0\le v\le D$ it holds at $u=0,e^{-h}$ by (4), hence for $x\ge T$. These parts contribute nonpositively.

For $0\le v\le D$ and $x\le T$, the exponential tangent bound and Taylor's formula for cosh give
$$
 -E(x-v)_+\le g\le v-x+Qy^2.
$$
For the lower bound use $e^z-1\le Ez$ on $[0,h]$. Check $QT<1$ and $0<s-cTE\le s+cD<1$. Then $0<t<1$ throughout the retained triangle and $g\le D$. In particular no part of this triangle is lost to infeasible radii.

## 3. A one-sided polynomial bound for the Jacobi factor

Write $A=1-s^2$, $B=1+ns$, $\lambda=k(k+n-1)$. For the other roots $r$ of $K_k$ the Jacobi equation $(1-t^2)K_k''-(1+nt)K_k'+\lambda K_k=0$ and its derivative at $s$ give
$$
 \sum_{r\ne s}\frac1{s-r}=\frac B{2A},\qquad
 V:=\sum_{r\ne s}\frac1{(s-r)^2}
 =\frac{4(\lambda-n)A-B^2-8sB}{12A^2}.
$$
See [the derivative calculation](../notes/jacobi-local.md). Put
$$
 L=\frac{1+3s}{A},\qquad H=\frac32V+\frac{(n-3)(1+s^2)}{2A^2}.
$$
On $[s,1)$ the logarithm of $\psi$ is concave, with derivative $L$ at $s$. Thus $\psi(s+z)\le e^{Lz}$ for $0\le z<1-s$. **On the other side**, for $0\le z\le s$,
$$
 \psi(s-z)\ge 1-Lz-Hz^2. \tag{5}
$$
To prove this, use the elementary inequality
$$
 (1-u)^2e^{2u}\ge (1-u)^2(1+2u+2u^2)
 =1-u^2(1+2u-2u^2)\ge1-\tfrac32u^2\qquad (u\ge0).
$$
Apply it to $u=z/(s-r)$ for each root $r\ne s$. Products of nonnegative factors bounded below by $1-b_i$, $b_i\ge0$, are bounded below by $1-\sum b_i$. The remaining exponential after removing these factors has logarithm
$$
 -2z\sum_{r\ne s}(s-r)^{-1}
 +\tfrac{n-3}{2}\log((1-(s-z)^2)/A)
 \ \ge -Lz-\frac{(n-3)(1+s^2)}{2A^2}z^2
$$
by bounding the second derivative on $[0,s]$. The exponential tangent bound and one more product inequality prove (5), even across other roots.

## 4. Reduction to two scalar checks

Check $LcD\le2h$. On the retained triangle we have the following upper bound on $g\psi(t)$,
$$
 v-x+Qy^2+
 LcE^2\big((v-x)^2+2DQy^2+Q^2y^4\big)
 +Hc^2 E^3 |x-v|^3 . \tag{6}
$$
For $g\ge0$ use $g e^{Lcg}\le g+LcE^2g^2$ and square the nonnegative upper bound on $g$. For $g<0$, (5) gives $g\psi\le g+Lcg^2+Hc^2|g|^3$, and $|g|\le E|x-v|$.

Under $ab e^{-x}\,da\,db$ the marginal of $x$ is $d\nu=x^3 e^{-x}dx/6$. Given $x$, the variable $a/x$ has density $6u(1-u)$ on $[0,1]$. Thus the conditional means of $y^2,y^4$ are $x^2/5,3x^4/35$. Substitute these in (6) and integrate over $0\le x\le T$ with respect to $\nu$. The result is convex in $v$, so it suffices to check negativity at **$v=0$ and $v=D$**. For integers $j\ge0$ the required moments are
$$
 m_j(z)=\int_0^z x^j\,d\nu(x)
 =\frac{(j+3)!}{6}\left(1-e^{-z}\sum_{l=0}^{j+3}\frac{z^l}{l!}\right).
$$
The absolute cube integral is the signed cube integral to $T$ minus twice the signed cube integral to $v$. This proves (1) under the stated checks, with no numerical quadrature and no untested center distances.

## 5. Certificates and limits

Run **python weighted/verify.py**. The [checker](verify.py) uses python-flint Arb enclosures and no search routines. It first verifies the bracket for $s$ using the monic Jacobi recurrence
$$
 q_0=1,\quad q_1=t+1/n,\qquad
 q_{j+1}=\left(t+\frac{n-2}{(2j+n-2)(2j+n)}\right)q_j
 -\frac{j(j+n-2)}{(2j+n-2)^2}q_{j-1}.
$$
At both ends all values through degree $k-1$ are positive. At degree $k$ the signs are negative then positive. Interlacing therefore isolates the largest root. All subsequent inequalities are tested over that enclosure. Both the strict numerical upper bound and its strict ratio to the exact $B_{n,k}$ are checked, including the direction of decimal rounding. The [search](search.py) chooses degrees and brackets heuristically. Optimality of the degree is unnecessary and is not certified. [Full replay log](replay.log).

For the asymptotic assertion take $k/n\to\gamma>0$ with
$\sigma=2\sqrt{\gamma(1+\gamma)}/(1+2\gamma)<1/2$.
The [Jacobi estimates](../notes/jacobi-local.md) give $s\to\sigma$ and $V=o(n^2)$. For each fixed $0<D<4$ choose a fixed $T>4$ so that $m_1(T)/m_0(T)>D$. This is possible since the untruncated mean is four. Conditions (4) hold for all sufficiently large $n$, the second by first-order expansion. The other elementary checks hold as well, including $LcD\le2h$ since $(1+3\sigma)/(1+\sigma)<2$. The integral of (6) tends uniformly in $v\in[0,D]$ to $v m_0(T)-m_1(T)$, strictly negative. Thus (2) gives $\limsup \Delta_n/B_{n,k}\le2e^{-D/2}$ for every such $D$. Letting $D$ increase to four proves the claimed $2/e^2$ comparison. This limit concerns a classical endpoint construction. More recent asymptotic bounds use a different exponential rate.

## Extensions and review

The [explicit tail proof](tail.md) gives a factor below $0.278$ for **every** $n\ge4096$ and $0.05n\le k\le0.07n$. The [projection audit](../notes/audit-weighted.md) gives a separate asymptotic argument that includes interior Levenshtein angles and the optimum within the limiting one-variable radial model. The [arithmetic audit](../notes/audit-weighted-arithmetic.md) includes sample quadratures independent of the finite sign certificate.
