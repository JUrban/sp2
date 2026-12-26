# Independent scalar and radial checks

The proof in [check.py](check.py) uses the [a36 witness data](../a36/) and standard scalar spherical harmonic identities. It loads no solver or verifier routines from that directory. The graph supplies a convenient way to specify polynomials. Their admissibility is checked coefficient by coefficient, including for the graph pilot.

## Constructing the polynomial

In a witness row let $m$ be its representative dimension. Use the doubled-offset transition formula in [representation.md](representation.md) and dimension
$$
 D_{ij}=h_i(m)h_j(m-2)
 \frac{(i-j+1)(i+j+m-3)}{(i+1)(i+m-3)},\qquad
 h_j(m)=\binom{j+m-1}j-\binom{j+m-3}{j-2},
$$
where a negative lower index contributes zero. The checker verifies row sums, support conditions, integrality, and detailed balance on retained edges by integers. It solves the symmetric system $(T_S-sI)\operatorname{diag}(D)^{-1}u=\mathbf1$ on the support. The vertex order is increasing in $i$ and decreasing in $j$ for equal $i$. Symmetric elimination uses each pivot for both its Schur complement and its right hand side. Pivots exclude zero and the back-substituted solution is positive. Eliminate rows from $\sum u_{ij}P_{ij}$ by the formal identities $tP_{i,j-1}=\sum_v T_{(i,j-1),v}P_v$. This specifies the one-row coefficients in [direct.md](../a36/direct.md).

For the top scalar mode start from normalized Gegenbauer polynomials of degree $l$ in dimension $d=m+2k$. Their leading coefficients start at one with ratio $(2l+d-2)/(l+d-2)$ from degree $l$ to $l+1$. The monomial coefficients follow from the Gegenbauer differential equation,
$$
 c_{j-2}=-\frac{j(j-1)}{(l-j+2)(l+j+d-4)}c_j.
$$
Apply the downward polynomial recurrence of [direct.md](../a36/direct.md) to each coefficient of the formal powers of $t$ before recombining. This produces the individual real polynomials $W_r$.

For singleton inputs the multipliers are listed from $k$ down to zero. For grouped inputs, evaluate the literal decimal arrays in [coefficients.py](../a36/coefficients.py) at $x=r(r+m-4)/(k(k+m-4))$. Pair columns $2j,2j+1$ to form the even and odd coefficients of $(1-t^2)^j$ and $t(1-t^2)^j$. The graph pilot uses $Q_r=1$. The checker converts $Q_r(2y-1)=\sum q_j y^j$ of degree $d$ to Bernstein coefficients
$$
 b_i=\sum_{j=0}^i q_j \binom{i}{j}/\binom{d}{j}.
$$
The Bernstein basis on $[0,1]$ is nonnegative and sums to one. If the coefficients do not yet all have strict positive lower bounds, subdivide both halves using de Casteljau averaging and test again. Passing gives $Q_r>0$ throughout $[-1,1]$. Thus
$$
 p(t)=\sum_{r=0}^k h_r(m-2) Q_r(t) W_r(t)^2 \ \ge 0.
$$
The check includes strict $p(1),p(s)>0$.

## Projection signs

Let $\mu_m$ be the distribution of the first spherical coordinate, $G_l$ the normalized degree-$l$ Gegenbauer polynomial. Orthogonality gives $I_{jl}=\int t^jG_l\,d\mu_m=0$ if $j<l$ or the parities differ, and $I_{ll}>0$ by the positive leading coefficient. Applying the self-adjoint operator $(1-t^2)\partial_t^2-(m-1)t\partial_t$ to the two factors gives directly
$$
 (j-l)(m+j+l-2) I_{jl}=j(j-1)I_{j-2,l}.
$$
For each $l$ through the degree of $F=(t-s)p$, a downward Horner calculation checks $\int F G_l\,d\mu_m/I_{ll}>0$. The addition theorem therefore gives positive definiteness on $S^{m-1}$. Restricting to any $S^{n-1}$ with $n\le m$ preserves it. This calculation avoids a small-coefficient cutoff.

For each dimension $n$ independently we integrate $p$ and $tp$ by the even-moment ratio $(j+1)/(n+j)$ from degree $j$ to $j+2$. We use $M_p=\int p\,d\mu_n$ and $F_0=\int tp\,d\mu_n-sM_p$, both required positive. At $n=m$ the second integral difference also must overlap the zeroth Horner projection. For $n<m$, centering any Gram map on the smaller sphere gives the correct constant coefficient. Indeed the scalar product with its spherical mean is constant by rotation invariance and equals the squared norm $F_0$ of that mean.

## Contact-angle bound

Use the notation of [radial.md](../a36/radial.md), with $N=n-1$, $c=(1-s)/N$, $h=T/N$, $E=e^h$, $t_+=s+4c$, $u=\sqrt{1-t_+^2}$, $u_0=\sqrt{1-s^2}$, $\omega=c/u$, $W=\omega TE$. The strict bounds $0<s-cTE$ and $t_+<1$ put the angle on a branch where $|\delta|=|\arccos t-\arccos s|\le \omega |g|$ for $g=(t-s)/c$ in $[-TE,4]$. In particular $|\delta|\le W$.

For $f(\theta)=p(\cos\theta)\sin^{n-2}\theta$ and $P_0=p$, set
$$
 P_{j+1}(t)=(n-2-j)tP_j(t)+(t^2-1)P_j'(t).
$$
The chain rule gives $f^{(j)}(\theta)=\sin^{n-2-j}\theta\,P_j(\cos\theta)$. This allows direct interval evaluation of $|a_j|=|P_j(s)|/(p(s)j!u_0^j)$, the absolute normalized Taylor coefficients. The trigonometric degree is at most $b=\deg p+n-2$. Since $p\ge0$, integrating $|f|$ over one period gives $2M_p/c_n$ even for odd $n$, where $d\mu_n=c_n(1-t^2)^{(n-3)/2}dt$. Thus each Fourier coefficient has magnitude at most $M_p/(\pi c_n)$. Differentiating $M+1$ times and bounding all frequencies by $b$ gives
$$
 H_0=\sum_{j=2}^M |a_j|W^{j-2}
   +\frac{(2b+1)M_p b^{M+1} W^{M-1}}
   {\pi c_n p(s)u_0^{n-2}(M+1)!}
$$
as an upper coefficient of $\delta^2$ in $|f(\theta)/f(\arccos s)-1|\le |a_1\delta|+H_0\delta^2$. The checker computes $\pi c_n$ by the central binomial formula from $c_2=1/\pi$, $c_3=1/2$, $c_{n+2}/c_n=n/(n-1)$. The triangle inequality and $|\sin\theta-u_0|\le|\delta|$ yield
$$
 \left|\frac{p(t)}{p(s)}
  \left(\frac{1-t^2}{1-s^2}\right)^{(n-3)/2}-1\right|
 \le \ell |g|+H g^2,\quad
 \ell=(1+u_0|a_1|)\omega/u,\quad H=H_0\omega^2u_0/u .
$$

## Off-diagonal sign

Write $R=\sqrt{2/(1-s)}e^{D/(2N)}$, $w(r)=\log(R/r)$ on $Re^{-h}<r<R$, zero elsewhere. For two centers of unit balls at separation $d\ge2$ let $r_i$ be their distances from a variable observation point, $t$ the cosine there. In axial and transverse polar coordinates the transverse radius is $\rho=r_1r_2\sqrt{1-t^2}/d$ and the Jacobian to axial position and transverse radius from the two radii is $r_1r_2/(d\rho)$. Multiplication by $\rho^{n-2}$ gives the factor $(r_1r_2)^{n-2}(1-t^2)^{(n-3)/2}$ times a positive constant. Use $a=N\log(R/r_1)$, $b'=N\log(R/r_2)$, $x=a+b'$, $y=a-b'$, $v=D-2N\log(d/2)$. Then
$$
 t=\cosh(y/N)-(1-s)e^{(x-v)/N}.
$$
Writing $\psi$ for the expression inside the preceding absolute value before subtracting one, the pair integral of $w(r_1)w(r_2)F(t)$ has the sign of the integral of $g\psi$ against $ab'e^{-x}\,da\,db'$ on $0<a,b'<T$, $|t|\le1$.

For $v\le0$ or $x\ge T$, the inequality $t\le s$ follows from $|y|\le x$ and convexity of $(1+q^2)/2-sq$ in $q=e^{-x/N}$. The endpoint $q=1$ suffices at the upper end for $v\le0$. The other endpoints $q=e^{-h},e^{-2h}$ are both checked strictly against $(1-s)e^{-D/N}$. Hence these regions contribute nonpositively. For $0\le v\le D$ on $x\le T$, the tangent bound on the exponential and the second derivative bound on $\cosh$ give
$$
 -E(x-v)_+\le g\le v-x+Qy^2\le D,\qquad
 Q=\cosh(h)/(2(1-s)N).
$$
Here $QT<1$ is checked and $y^2\le x^2$. This proves feasibility on the full triangle and applicability of the angular estimate.

Now $g\psi\le g+\ell g^2+H|g|^3$. For negative $g$, use $|g|\le E|x-v|$. Otherwise use $g\le (v-x)_++Qy^2$ with $(v-x)_+\le D$ in the mixed terms. This produces exactly (3) of [radial.md](../a36/radial.md), a convex upper bound in $v$ because only affine terms, squares and absolute cubes depend on $v$. The checker requires both endpoint margins strictly positive after negating that upper bound.

Under the stated measure $x$ has density $x^3e^{-x}/6$ and $a/x$ conditional on $x$ has density $6u(1-u)$ on $[0,1]$. The conditional even moments of $y$ are $3x^{2j}/((2j+1)(2j+3))$. To integrate the absolute cube the checker computes moments on $[0,v]$ and $[v,T]$ separately by integration by parts. All distances are covered without quadrature.

## Density and rounding

For $m_0$ centers inside a ball of radius $L$, integrate the weighted scalar Gram inequality. The off-diagonal terms have nonpositive integrals. Cauchy–Schwarz on the enlarged ball gives
$$
 F_0(m_0\int w)^2\le V_n(L+R)^n m_0 F(1)\int w^2.
$$
Here $V_n$ is unit ball volume. For $z=Tn/N$, integration gives $\int w=V_n R^n(1-(1+z)e^{-z})/n$ and $\int w^2\le 2V_nR^n/n^2$ by extending to the full ball. Dividing and taking the upper density limit yields
$$
 \Delta_n\le A e^{-Dn/(2N)},\qquad
 A=\frac{2(1-s)p(1)}{F_0(1-(1+z)e^{-z})^2}
       \left(\frac{1-s}{2}\right)^{n/2}.
$$
The estimate is uniform in the averaging ball's center. Including balls that intersect its boundary enlarges the initial radius by at most one. Nothing assumes periodicity.

Given a printed decimal $U$, our independent checker sets $D=(2N/n)\log(A/U)+2^{-85}$. It encloses that expression and checks $0<D<4$, the two outer sign conditions, both convex endpoint inequalities, and $0<Ae^{-Dn/(2N)}<U$. Each decimal therefore has its own strict comparison. The checker uses $T=12,M=32$ on singletons, $T=14,M=36$ on groups, and $T=11,M=27$ on pilots. It uses python-flint Arb with $240+\lfloor m/4\rfloor$ bits throughout a witness. Floating point conversions in the diagnostic choice of smallest observed margin and the timing output do not participate in any sign proof.
