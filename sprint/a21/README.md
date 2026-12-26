# Referee audit of the displaced Poisson tilt

**Verdict.** I find no gap in the [conversion theorem](../a14/README.md) at `e54038f`. Its proof gives the stated linear gap for every fixed admissible profile and $b$, including the reconstruction across the zero saddle. I checked the relevant portions of [the descent proof](../a12/descent.md) and [Peng–Wu](../../papers/pengwu-sprint.txt) directly. The verification below also checks the map from the stated example profile to the exponent. The packet and interpolation arguments supplying that profile are a separate input.

See also the [audit of the slit and endpoint refinements](additions.md).

The one boundary convention worth making explicit is to assert the **vertical** descent for $-d<s\le 1-r$. At $s=-d$ only real-axis derivatives and the near-zero part of the proof are needed. For piecewise continuous data the imaginary part of the tilt can diverge at a jump on that line. The modulus estimate uses limits of integrals of absolute values, as explained below. The proof already specifies interior saddle lines and an interior limit at the left edge.

[check.py](check.py) verifies the scalar inequalities by rational arithmetic. It bounds $\pi$ by Machin's identity and alternating series, exponentials by positive series with geometric tails, and rational powers by raising positive quantities to the hundredth power. It also integrates the lower bound for the example profile via elementary moments. This is a numerical certificate accompanying the analytic proof.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 17 venv/bin/python sprint/a21/check.py
```

## Inputs from the original contour argument

Write $T=\pi/2$, $p=1/T$. All identities below use the branch of $\log Z$ real on the real interval. The strip $-1<\Re w<2$ has no remaining poles or zeros of $Z$. Differentiation and evaluation at $1/2$ give $D(w)-D(1-w)=\log Z(w)$, with $D'=P Z'$ and $P(w)=w/Z(w)$. In particular the phase in $H$ is correct even for half-integral $m$. With $a_0(y)=\tanh(Ty)/y$, the two boundary values of $\Re D$ are $\log a_0(y)$ on the right and $-\log(1+y^2)/2$ on the left. The first follows by integrating the height derivative since $P(1+iy)=1/a_0(y)$ is real. These are Peng–Wu (11)–(17).

I checked the following quantitative version of (18), (19), (26) used here.

* On the two outer edges at $-1/2,3/2$, the cotangent has modulus one, the rational factor has modulus at most three, and $|D'|\le 2+3\pi/2<7$. Uniform vertical limits allow the maximum principle on expanding rectangles. Cauchy circles of radius $2/5$ give bounds $8,38,300$ for the first three derivatives of $Z$, and $18,88$ for $D'',D'''$.
* On the left of the original strip, $Z(iy)=a(1+iy)$ with $a=y\coth(Ty)/(1+y^2)$. For $y>0$, $a'<0$ and $(ya)'\ge a/(1+y^2)$ by comparing $\sinh(\pi y)/(\pi y)$ with $1+y^2$ from below, and for $y<1$ with $(1+y^2)/(1-y^2)$ from above. The nonconstant Taylor coefficients start between 1 and 2 and decrease. On the right $a_0$ decreases and the derivative of the imaginary part is $T/\cosh^2(Ty)$. The harmonic minimum principle gives $\Re Z'>0$ in the strip and $\Im Z'>0$ in its upper half, using the zero limits at infinity. For $|y|\le2$ the vertical sides give $\Re Z'\ge\min(p/25,T/\cosh^2\pi)>1/100$. Comparison with $\cos(\pi y/4)\cosh(\pi(s-1/2)/4)/(100\cosh(\pi/8))$ gives $\Re Z'\ge1/200$ up to height one.
* Set $v=1-s$ for $0\le s<1$. In the derivative of the unperturbed drop $\Im[(P(s+iy)-P(s))Z'(s+iy)]$, both contributions are nonnegative for $y>0$. In particular $\Re P(s+iy)-P(s)$ has the sign of $y\coth(Ty)-P(s)$. Up to height one the imaginary part of $P$ is at least
  $$
  \frac{v(\sinh(\pi y)-\pi y)+y(\pi v-\sin(\pi v))}{11y^2+5v^2}
  \ \ge\ vy\,\frac{5y^2+2v^2}{11y^2+5v^2}\ \ge\ \frac25 vy .
  $$
  Here $1-\cos t\ge 2t^2/\pi^2$ on $[0,\pi]$ suffices for the cubic sine remainder. This gives derivative $vy/500$ as a lower bound, then drop $v/1000$ beyond height one. For $-d\le s<0$, $Z,Z'>1/2$ on the real axis, so $|P(s)|\le2d$. Relative to $s=0$ the derivative changes by at most $(88+2\cdot38)dy$ up to height one by integrating $D'''$ on a rectangle and $Z''$ vertically. The drop itself changes by at most $(14+12)d$ at all heights. At zero the derivative is $y/(1+y^2)$ and the drop at one exceeds $1/4$. The same lower bounds persist.

For completeness I checked the subexponential input (30) as follows. Normalization gives $G(a)\le1+a^{-m}$, and on $[1,\infty)$ the integral of $a^m e^{-max}$ is at most 2 against $\nu$. For $a\ge1$ this uses $(ae^{1-a})^m G(1)$ and for $a<1$ the direct bound. Let $B_0(x)$ denote (23) and $H_m(u)=\int_{[u,1]}(ex)^{-m}\,d\nu$. With any fixed dilation $c\ge1$ and $p\le u\le1$ satisfying $u/c<p$, one has
$$
 \int_{[0,u]}e^{-m(\log c+B_0(x/c))}\,d\nu(x)
 \ \ll_{u,c}\sqrt m(1+H_m(u)).
$$
Indeed, the unperturbed saddle estimate (29) is uniform up to $u/c$ by the drop just proved. Integrating the scaled crossing (32) against the Gaussian window, the constant term on the right costs $O(c^m)$ and the primal transform shifted to the left costs $O(1)$. The discarded dual part costs $O(c^m(2+H_m(u)))$ by maximizing $a e^{-ax/c}$ up to $x=1$ and using (31) above one.

Take $h=(1-p)/N$ and descend from $u=1$ to $p+h$ by steps of $h$, taking $c=(u+h)/p$. On $[u-h,u]$ the distance $p-x/c$ is at most $2h$, and (25) gives $B_0(x/c)+\log c=1+\log x+O(h^{3/2})$ with an absolute constant for small $h$. This follows also from the sine estimate below. Each step multiplies $1+H_m$ by at most $1+C_h\sqrt m\exp(O(mh^{3/2}))$, starting from $H_m(1)\le2$. Sending $m$ to infinity for a fixed grid gives an upper exponential rate $O(\sqrt h)$ for $1+H_m(p)$. Then let $h$ decrease to zero. A final step at $u=p$ with fixed $c>1$ uses monotonicity of $B_0$ and gives rate at most $\log c$ for the integral of $e^{-mB_0}$ over $[0,p]$. Sending $c$ down to one proves the required input. No threshold needs to be uniform in the grid.

## Left edge, tilt and cost

For $0\le t\le d=2b$, $|y|\le2$, the lower bound $\tanh(\pi)/2-8d>.48$ applies to $a_t$. For $y\ge2$ write $Z(1+u)=(1+1/u)\tan(Tu)$, $u=t+iy$. With $\eta=1/520>e^{-2\pi}$ the exponential formula bounds the tangent by $(1+\eta)/(1-\eta)<1.004$ and its first two derivatives by $7e^{-\pi y},23e^{-\pi y}$. In the product rule estimates $y^j e^{-\pi y}$ decreases for $j=1,2,3$ on this range. Thus $|Z'|\le2/y^2$, $|Z''|\le4/y^3$, and horizontal integration gives $ya_t\ge\tanh(\pi)-d>.98$. Positivity throughout the enlarged strip follows from reflection and the original signs. At infinity the leading real part of $Z(s+iy)$ is $|y|/((s-1)^2+y^2)$ uniformly there.

The derivative $J''$ in the displacement variable equals $\Re D''-\Re Z''/a_t+(\Re Z'/a_t)^2$. It has modulus below 400. The constant and linear terms vanish by (17) and $P(1+iy)=1/a_0(y)$. Hence $|J_d|\le800b^2$. For $|y|\le\sqrt b$, integration from 1 gives $a_t>1$ and $|Z'|<2$. The partial derivatives of $J''$ are bounded by $88+300+3\cdot38\cdot2+16<700$, and $J''(0,0)=1$ since $J_t(0)=D(-t)$. This yields $J_d\le2(1+700(d+\sqrt b))b^2<2.00003b^2$.

Put $z=w+d$ and $L=1+d$. The real part of the cotangent kernel in $U$, including its prefactor, integrates to $1-\Re z/L$ in the height variable by the exponential substitution in Peng–Wu §12. Its mass concentrates at the evaluation height approaching the left side. Evenness gives $U(-d)=0$, real symmetry, and the derivative there uses the positive weight $\pi/(4L^2\sinh^2(\pi t/(2L)))$. This dominates its value at $L=1$ by monotonicity of $\sinh x/x$, so scaling the data to derivative $b$ works. Differentiating once gives the same majorant everywhere on the real segment. In the next derivative, for $|\Im w|\le1$ the ratio of squared hyperbolic sines is at most $e^\pi/(1-e^{-3\pi/L})^2<24$ and the cotangent is bounded by $1.001$. Consequently $|U''|\le100b$ there. The rational penalty has derivative costs at most $10^4b^{3/2}$ and $2\cdot10^4b$, giving $|h'|\le2b$ on the real segment, $|h''|\le20100b$ up to height one, and $h'\ge(1-.0011-100d)b>.9987b$ on $[-d,0]$.

Write $q_0=p(1-.99b)$. For $|y|\le\sqrt b$ the two real and vertical Taylor estimates give
$$
 q_0 a_d(y)\ge1+1.01b-(1.98+76p)b^2-19p y^2\ge1+1.009b-13y^2.
$$
The convex tangent of $I_+$ at $1+1.009b$ has slope at most $1.009b$ and value at least $(1.009b)^2/(2(1+1.009b))>.508b^2$. By (9), after including the rational penalty the cost is at most
$(2.00003-.508)b^2+(14-5000)by^2<1.493 b^2=:C$.
For larger heights the boundary penalty is at least $5000b^2$, and the Poisson datum is canceled by the hypothesized arc bound. Thus $C$ works everywhere except possibly at the discontinuities, a null set.

For both uses of the left integral, first take $\Re w=-d+\epsilon$ with $0<\epsilon<b/2$. For each fixed $m$, the absolute value is bounded by a constant depending on $m,b$ times $e^{-y^2}$, by $J_{d-\epsilon}\le800b^2$ and $\Re U\le10^{-6}$. The Cauchy denominator, if present, costs at most $2/b$. The modulus converges almost everywhere because the real part of the Poisson extension has the required limits. Dominated convergence on the absolute integrals bounds the contour contribution by $\exp(mC+o(m))$. The interior contour identities suffice. This step avoids any regularity assumption on a harmonic conjugate at a jump.

## Tilted lower bound and reconstruction

For $r=b^{.43}$, $-d<s\le1-r$, $x=X(s)$, the perturbation changes $x$ from $P(s)$ by at most $400b$. The derivative of the drop changes by at most $(20100+400\cdot38)by$ up to height one. Beyond one the drop decreases by at most $10^{-6}v+10^4 b^2+2400b$ since $0\le\Re(z/(\sqrt b+z))\le1$. Dividing the two respective bounds by $vy,v$ gives at most $.0001$ in each case by $b/v\le b^{.57}$. Hence the drop is at least $v\min(y^2,1)/2000$ and $Z'X'=F_x''\ge v/1000$. At the real endpoint $F'(-d)\le-d+44d^2+b<0$ and $F'(0)>0$. Thus $F$ has its minimum at the unique zero $s_0$ of $X$. Since $h(-d)=0$, putting $k=.9987$ gives
$$
 F(s_0)\ge s_0^2/2-15d^3+kb(s_0+d)
 \ge (2k-k^2/2-120b)b^2 >1.498 b^2 .
$$
This margin over $C$ controls the full interval.

For $a=Tv$, $0<v\le.01$, integrating $t\sin t$ from zero to $a$ and dividing by $T\sin a$ gives $p-P(1-v)$, between $.5v^2$ and $.55v^2$ by $.99t\le\sin t\le t$. At $v=r$ we have $Z'>1$ and $2b<.012r^2$, so $p-r^2\le x_*<p$. On $[x_*,p]$ equation (25) gives $E(x)\le 4r^3<.0001 b$, since $1-P^{-1}(x)\le 2r$ and $x>1/2$. The right tilt costs at most $-.001b$ in the exponent per $m$. Maximizing $a_0 e^{-x a_0}$ and invoking (30) on $(x_*,p]$ and $[p,1]$, then (31) above 1, gives the uniform tail bound $\exp(-.0009bm+o(m))$. The subtracted primal constant has the stronger bound from $\Re D(-iy)\le0$.

For fixed $b,A$ all low saddles form a compact interval $[s_0,1-r]\subset(-d,1)$. Horizontal contour segments vanish by the Gaussian window, the bounded real part of $h$, and the polynomial growth resulting from the strip estimates for each fixed $m$. On the right $a_0^mG(a_0)\le 1+a_0^m$ gives Fubini. On a saddle line the phase derivative vanishes, and rescaling $y=t/\sqrt m$ gives the leading positive factor $W(s_x)/\sqrt{2\pi m F_x''(s_x)}$ multiplying $e^{mF_x(s_x)}$. Indeed there are uniform Taylor bounds near this compact interval, the inner range is dominated after scaling by a constant times $\exp(-rt^2/2000)$, and the outer part has exponential drop. Conjugation gives a real integral. Thus the low integral controls $\int_{[0,x_*]} e^{mF_x(s_x)}\,d\nu$ from below up to a positive constant times $m^{-1/2}$. The left and right errors proved above give the upper bound $e^{mC+o(m)}$ for this weighted mass.

For $-b\le u\le3/4$, Cauchy's formula takes the upward right integral minus the upward left integral. In the low part move the right line to $s_x-1/m$ when $s_x<u$, and to $s_x+1/m$ otherwise. Both are interior uniformly for large $m$. The changed contour is measurable in $x$ and stays at least $1/m$ from the pole. The derivative of the phase is bounded uniformly in height on a fixed interior band about the saddle interval, by separation from the cotangent poles. Thus the displaced integral costs at most $O(m)e^{mF_x(s_x)}$ in modulus. The residue is positive precisely in the first case, with no half-residue for atoms at equality. Dividing by $W(u)e^{mF(u)}$ leaves a residue integral of $e^{-mxZ(u)}$, bounded by the same weighted mass times $e^{-mF(s_0)}$, because
$$
 -xZ(u)-F_x(s_x)=-F(s_x)+x(Z(s_x)-Z(u))\le-F(s_0).
$$
All errors after division obey the same exponential bound. Consequently $R(1/Z(u))\le e^{-.005b^2m+o(m)}$ uniformly. At $t_1=Z(1+b)$ the Taylor lower bound gives $q_0 t_1\ge1+.01b-(.99+19p)b^2>1+.009b$. At $t_2=1/Z(3/4)<1$ use monotonicity of $G$. Thus (9) above $t_1$ and $R(t)\le t_2^m+R(t_2)$ below $t_2$ contradict $\sup R=1$. No lower bound on the dual zero atom enters.

## Example and density conversion

For the [example profile](../a14/packing.md) at `e54038f`, $Y_0=6.77$ and the coefficient is $1.98$. The support and amplitude bounds hold. Both reflected arcs and $1/(\cosh z-1)\ge 2e^{-z}$ give the lower bound
$$
 B\ge 3.96\pi e^{-3\pi Y_0}\left[M(3\pi)-2M(4\pi)+M(5\pi)\right],
 \qquad M(k)=\int_0^1(Y_0+t)^2e^{-kt}dt.
$$
The independent rational check uses monotonicity of $M$ and its elementary primitive, and yields $B>1.266\cdot10^{-27}$. Thus $b=1.265\cdot10^{-27}$ is admissible. For normalized periodic pairs satisfying the arc hypothesis whenever $q\ge q_0$, normalization and Peng–Wu (4)–(6) imply $q_{\rm orig}\rho^{1/m}\le q_{\rm norm}<q_0$ eventually. Equivalently a finite-set Gaussian operator bound at $q_0$ gives the same density inequality with $\le$ by growing periodic boxes and then taking the real parameter to zero. Stirling and fixed-dimensional periodic approximation from §8 give $\limsup \Delta_n^{2/n}\le(e/4)q_0$. The bit gain is at least $.99b/(2\log 2)>9\cdot10^{-28}$. This conclusion is conditional here on the separate verification of the arc estimate.
