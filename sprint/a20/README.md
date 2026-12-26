# Referee audit of the explicit Gaussian bound

**Verdict.** I found no gap in the proof of the operator theorem or the density consequence at commit c598d8661c61581e3f7a75c302394c94998f157c. This concerns $\epsilon=10^{-70}$, $\delta=10^{-71}$ and an unspecified sufficiently large dimension. I checked the [main proof](../lead/exponent/README.md), [arc](../lead/exponent/arc.md), [tilt](../lead/exponent/tilt.md), [weighted extension](../a04/weighted.md) through dyadic summation, and [descent](../a12/descent.md) for this perturbation. The only specialized inputs needed are Peng–Wu (PW) Propositions 1 and 2, with hypotheses as in pp. 3–4 and conclusion of Proposition 2 on p. 7 of the local preprint. The [dependency check](inputs.md) also gives a way to verify both using the estimates already audited here.

**Two wording recommendations.** In §1, apply PW Proposition 1 to any *nonnegative* unit weights that violate the real energy bound. Taking absolute values first suffices for arbitrary real weights. A signed primal need not be a positive measure. Separately, the uniform estimate for $M$ in “Consequences” in the weighted note should say that $q$ is a fixed lower bound with $q e^\delta>p$, or that $\liminf q_m e^\delta>p$. A pointwise strict inequality along a sequence by itself does not give a contradiction to PW Proposition 1. This latter paragraph is outside the proof's dependencies. The arc proof explicitly provides the required fixed margin.

The file [margins.py](margins.py) checks the scalar inequalities using rational arithmetic and elementary series bounds. From the project root run

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 16 venv/bin/python sprint/a20/margins.py
~~~

This is a mathematical review with auxiliary arithmetic checks. It provides no effective threshold or proof-assistant certification.

## Crossing, uniformity and packet cancellation

The finite nonnegative unit family with at least two positive entries gives a nonzero primal measure. The Fourier square in the arc proof is nonnegative, bounded by the family size and locally integrable. Its pushforward is locally finite and has finite transform at all positive real arguments. The real Gaussian identity continues holomorphically with the logarithm real on the positive axis, including half-integral $m$. Dilation by $\lambda$ replaces the primal transform by $f(\lambda^2 z)$, the gap lower bound by $\lambda^2 q$ and the supremum by $\lambda^{-2m}M_0$. Thus the normalized exclusion implies $qM_0^{1/m}<p-\delta$ in the original coordinates.

For any violating nonnegative unit vector, at some $c>0$ the full real energy exceeds $A(1+c^{-m})$, where $A=e^{10^{-37}m}$. Then $c^m f(c)> A+(A-1)c^m$. Renormalization gives gap greater than $(p-10^{-40})e^{10^{-37}}>p+10^{-38}$. This contradicts PW Proposition 1 along any sequence of violations with unbounded dimension. It yields the needed $M\le A$ uniformly, even if the family sizes and vector choices have no common bounds.

For the weighted packet calculation, denote the packet ratio by $D_0=b/a$. In the pairing against the unweighted $J$ packet, the phase for $i,k\in I$ is
$\pi b(\|X_i-X_j\|^2-\|X_k-X_j\|^2)$.
The combined width $1/(2a)$ and the coefficient $K_{\ell/2}$ give the two real factors $K_a(X_i-X_j)K_a(X_k-X_j)$. Summing gives a squared modulus even with the conjugate sign convention. In the $I^2$ norm the modulus of a packet overlap, before the coefficients and after extracting $D_0^{-m}$, is
$$
 K_{(D_0-1/D_0)/4}(P-Q)\sqrt{K_{1/D_0}(P)K_{1/D_0}(Q)} .
$$
Arithmetic–geometric mean and swapping $i,k$ and $j,l$ preserve the weighted coefficients. For fixed $i,j$ the remaining internal kernel compares reflected copies indexed by $k,l$, with coefficients $u_i u_k c_{ik}$ and $u_j u_l c_{jl}$. Gaussian positivity works even at coincident sites. The threshold $(D_0-1/D_0)/4\ge1$ therefore costs at most $2M$. Applying the real bounds at $1/D_0$ and $\ell$ gives
$$
 \|H\|^2\le 8M^3\ell^{-m}\|u_I\|_4^4,\qquad
 \|F\|^2\le 2M\ell^{-m}|J|.
$$
The weighted sum over $J$ costs $\|u_J\|_2^2$ in Cauchy–Schwarz. This reproduces the factor $2\sqrt2 M$ for dyadic classes since one may choose $|I|\ge|J|$ and $\max_{i\in I}u_i^2\le4\|u_I\|_2^2/|I|$.

There are at most $40m+3$ nearby shifts. For distant shifts put $Y_j=X_j-p_0$ for an arbitrary center $p_0$ and $v_j=K_{a/2}(Y_j)$. The exact real energy summands are $v_i^2v_j^2\exp(\pi a\langle Y_i,Y_j\rangle)$. Bounding the exponential below by its tangent at zero gives the squared mass plus $\pi a\|\sum_j v_j^2Y_j\|^2$. Consequently the stated shifted row bound holds for every $a>0$. After the angular factor the far contribution in units of $M\|u\|_2^2$ is at most $2^{2-18.5m}<1$. The sum is below $200m+30$ independently of the number of classes.

The interpolating exponential has modulus $e^{-m\gamma}$ with the sign as printed. On the left wall its damping pays for $(|w|/x)^m$ since $\sin(6y)\ge2y\sin 3$. The far-right closure uses $|E_z|\le N$ for a fixed unit family before taking any limit in $m$. On the target arc write $h=e^{-\pi Y}$ for positive $Y$. Then $10^{-18}<h<2\cdot10^{-14}$, $h<d<3h$, and
$$
 x=\frac1a-\frac{d^2}{aR}\ge Y-13^2\,10^{-30}-10^{-26}/.07^3>Y-.01 .
$$
The interpolation loss is at most $d^2/(8R)$ since $6e^{6(4.41-Y)}<h$. The gain $3d^2/(8R)>10^{-35}$ leaves room for $M$, the polynomial and the unit diagonal with cost $.1^m$. This establishes (1), including the other sign by conjugation.

## Analytic estimates and tilt

After the cancellations at 1 and 0, $Z$ has no zeros or poles inside the stated strip. Reflection gives $Z(1-w)=1/Z(w)$. For the logarithm real on the real interval the derivative identity for $D(w)-D(1-w)$ and evaluation at $1/2$ fix the additive constant. In the contour region $\Re Z>0$, so this is also the branch for crossing. On the right edge $P=1/A$ gives $\partial_y\Re D=A'/A$, and reflection yields the left boundary value. Cauchy's estimates in the descent note have the stated constants. At large height the cotangent error on the disk of radius $.4$ is at most $2e^{.4\pi-\pi |y|}/(1-e^{.4\pi-\pi |y|})$. The prefactor is at most $1+1/9.6$. Thus the derivative errors are bounded by $50e^{-\pi |y|}$ and $250e^{-\pi |y|}$, which suffice for §2. In particular crossing contours have at most polynomial growth apart from $W$ at fixed $m$.

For the rational tilt, $\Re u\ge-.08\sqrt{1+|u|^2}$ gives $|1+u/b|^2\ge .84(1+|u|^2/b^2)$ for $b\ge1$. This excludes poles and implies the stated global and local bounds. Cauchy circles of radius $.04$ suffice for all three derivatives. At $iy$ one has $\Re[i t(1+iX)^{-3}]=t X(3-X^2)/(1+X^2)^3$, giving exactly the factor 2 on the second profile. The endpoint bounds on $X$ follow from $10.5 T\le16.5$ and $13T>20$. The two profile comparisons make the first term nonpositive off the window. The residual term alone gives at most $-(p/2)\min(y^2,1)$. Direct evaluation gives $\psi'(0)=1$ and the constant right boundary real part $-p$.

For the left contour, $J_0=\partial_hJ_0=0$ uses $\Re D=\log A$ and $P=1/A$. At $y=0$, $J_h=D(-h)$. The gradient estimate on $\partial_h^2J_h$ is valid for both variables by holomorphy of $D,Z$ and $a_h\ge1$ there. For $|y|\le10^{-14}$, integrating the tilt derivative horizontally costs at most $10^{10}(\epsilon+10^{-14})<.001$ in the coefficient of $\epsilon^2$. In the subrange $y^2\ge.1\epsilon$ the total rate in units of $\epsilon^2$ is at most $.5001-.999-.015=-.5139$. In the other subrange, set $d=\epsilon-iy$. The identity $Z(1+d)=(1+d)\tan(Td)/d$ gives the stated Taylor coefficients, with $|d|\le\sqrt\epsilon$. Hence $qa_\epsilon\ge(1-T\epsilon/10)(1+.91\epsilon)>1+.7\epsilon$, and $I_+$ contributes at least $.2\epsilon^2$. For the rest of the line the two coarse bounds in §3 suffice. In particular the displacement on the arc is at most $8\epsilon<10^{-30}$.

## Descent, integration and pole

The harmonic sign proof in the descent lemma uses the limits at infinity before applying the strong minimum principle. The cosine comparison on the finite rectangle gives $\Re Z'\ge1/200$ for $|y|\le1$ in the original strip. The real-axis bound $Z'\ge p$ there also follows from $\Im Z'>0$ above the interval and $Z''(s)\ge0$. The two displayed components of $P(w)-P(s)$ follow by expanding $(1-w)\tan(Tw)$. The lower bound on $\Im P$ uses $(5y^2+2v^2)/(11y^2+5v^2)\ge2/5$, so the derivative of the unperturbed drop is at least $vy/500$. For negative $s$ the error bounds $164|s|y$ and $26|s|$ suffice by comparison to $\frac12\log(1+y^2)$. The separate tail estimate at $v<1/20$ also checks out. The horizontal integral has real part at least $-\int_s^1 16(1-r)\,dr=-8v^2$.

For the particular application even the curvature-dependent tail $v/1000$ alone suffices. Here $v\ge\frac12\epsilon^{3/8}>\frac12 10^{-27}=:v_{\min}$, while the perturbation costs at most $77\cdot10^{28}\epsilon$ times $y$ on the inner derivative and $(2\cdot10^{20}+12\cdot10^{28})\epsilon$ on the outer drop. Thus (6) holds. The relation $Z'(s)P_\epsilon'(s)=F_x''(s)$ at the saddle gives strict monotonicity. The upper endpoint error $200\cdot10^{10}\epsilon$ is less than $3\epsilon^{3/4}/4$ and the lower endpoint numerator is negative. The minimum argument for (8) follows by integrating the sign of $D_\epsilon'$ and completing the square near zero.

For $t=Tv$, the integral comparison in (4) gives lower bound $v^2/3$ and upper bound $T^2v^2/3$. Thus $B(x)-1-\log x\le3(p-x)^{3/2}$ for $1/2\le x\le p$. By PW Proposition 2 the high-energy integral divided by $|W|$ is bounded above by
$$
 e^{-mp\epsilon}\big(e^{10m\epsilon^{9/8}+o(m)}+2\big).
$$
The last 2 follows from extracting $e^{-m(b-1)}$ for $b\ge1$ on $x\ge1$. The bound is eventually below $e^{-m\epsilon/2}$. The low-energy integral is absolutely integrable before shifting since $A(y)\le T$, $\nu$ is finite on compact sets and $W$ has Gaussian decay. All estimates use fixed $\epsilon$.

On moving the low-energy integrals the only analytic factors are $W$ and $e^{mF_x}$, with an additional pole during reconstruction. They are regular even to the left of $-\epsilon$. The saddle curvature lies between $v_{\min}/1000$ and 43, with third derivative bounded by 281 on the inner rectangle. After $y\mapsto\sqrt m\,y$, (6) supplies an integrable common majorant on the inner region and the outer contribution is exponentially small. Real symmetry and upward orientation give the positive leading coefficient uniformly. Thus (5) controls a positive integral after loss of at most a constant times $\sqrt m$, giving (7).

The upward right contour minus the upward left contour gives the positive residue. Shifting each individual low-energy integral to $s(x)\pm1/m$ has displacement at most $1/m$ from the saddle line and distance at least $1/m$ from the pole. The residue occurs precisely for $s(x)<u$. At equality the shifted line stays to the right of the pole. The derivative bound $|F_x'|<13$ throughout these shifts gives a factor at most $e^{13}$ for the phase exponential relative to the saddle line. The integrals are measurable by continuity on each branch and are dominated by a constant times $m e^{mF_x(s(x))}$. After division at $u$, the residue integrand is $e^{-mxZ(u)}\le e^{mF_x(s(x))+.501m\epsilon^2}$. The error has the same exponential loss by (8), and $W(u)\ge1$. The total bound is $O_\epsilon(1+m)e^{-.008m\epsilon^2}$, enough for the asserted uniform estimate.

Finally $t_2<1$ and $G$ is decreasing in its positive real argument. At the opposite end Taylor's bound gives $q/Z(-\epsilon/2)\ge1+.3\epsilon$. These two tails and the middle interval force the supremum to tend to zero. This contradicts the normalization uniformly over all finite families.

## Density

For $k^n$ copies of a motif of $h$ centers the per-center frequency for each motif pair and integer translate $j$ is $h^{-1}\prod_a(1-|j_a|/k)_+$. The Gaussian series is summable at each fixed $t>0$. For period matrix $L$, scaling the resulting sum by $t^m$ and taking $t\downarrow0$ gives $h/|\det L|$ by shifted Riemann sums. The removed diagonal vanishes under the scaling. In the arbitrary-packing step take half-open cubes. Repetition with period $S+r$ gives separation along a coordinate between distinct translates. The union of cubes meeting the ball of radius $L_0+r/2$ lies inside the concentric ball of radius $L_0+r/2+\sqrt n S$. This proves the claimed transfer by the two successive limits at fixed dimension. Multiplying by the ball volume and applying Stirling gives the stated excess since $-\log(1-\delta/p)/(2\log 2)\ge\delta/(2p\log 2)>\delta$.
