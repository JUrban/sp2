# Audit of the low slit theorem and harmonic bank

At `15c093733e186fb891fae37014c7c95f73b263ec` I found no gap in [low.md](../lead/exponent/low.md), [low.py](../lead/exponent/low.py), [optimal.md](../a41/optimal.md) or [optimal.py](../a41/optimal.py). The crossing conclusion is conditional on the packet inequality at the indicated heights. A finite packet theorem must supply this input. This review takes the [polynomial envelope](../a43/polynomial.md) and [elementary slit estimates](../a41/slit.md) as separately audited by [a52](../a52/README.md). Here are details of the checks and some intermediate inequalities implicit in the notes.

## Further results

* [The polynomial envelope](envelope.md) holds from $m=10^{12}$.
* [The crossing theorem](crossing.md) holds from $m=10^{12}$ and $mb^2\ge4.45$, with a smaller finite loss.
* [The product packet](product.md) holds at ratios $2.070$ and $2.084$ from $m=10^{12}$, giving unrestricted density gains using the harmonic bank.
* [The four-pair detour](detour.md) gives gains above $5.2751\cdot10^{-7}$ from $n=2\cdot10^{12}$ and $1.75115\cdot10^{-6}$ from $n=2\cdot10^{14}$. This includes the corrected left-extension estimate.
* [Replay output](replay.log) covers the original audit and extensions.

## Original arithmetic checks

Both source scripts passed, including all listed sample values. To rerun independent arithmetic from the repository root use

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 16 venv/bin/python -B sprint/a55/low.py
taskset -c 16 venv/bin/python -B sprint/a55/bank.py
```

These scripts use the [integer interval arithmetic of a52](../a52/enclose.py), with unit $10^{-40}$. Positive logarithms outside the evaluator's direct range use powers of two. [bank.py](bank.py) recomputes all eight rows from the markdown table, with a different mesh and series. [low.py](low.py) covers the original constants, including the unprinted tail and displacement checks. The analytic explanations below use the original notation.

## Harmonic tilt

Inside the prescribed strip, the only preimages of real $\sin(\pi w)/A$ outside $(-1,1)$ are the two slits. This persists across the small extension to $\Re w=-2b$. Writing $R$ for the principal root gives $|j|^2=|1-R|/|1+R|<1$ off the slits, and
$$
 \Re\frac{2j}{1+j^2}=\frac{2(1+|j|^2)\Re j}{|1+j^2|^2}.
$$
Thus the displaced edge maps to the left half, the original vertical edges to the diameter. On either bank $|j|=1$ and $\Re j=A/\cosh(\pi Y)$. The even, odd-reflected circle datum $k$ is continuous at the endpoints since $C$ is bounded. Its positive right half gives $\Re Q>0$ in the right half disk by the maximum principle, with the opposite sign on the left. The finite bank points, including the slit tips, correspond to arcs on which $k$ is real analytic. In particular $Y(\theta)$ is analytic at $\theta=0$ since $A>1$. Subtraction of a local analytic extension of the real datum and harmonic reflection give the needed continuation of $Q$. The possible growth of its imaginary part towards the diameter endpoints is harmless for every fixed $m$.

For $n\ge1$ the Taylor coefficient of $Q$ is twice the $n$th Fourier coefficient of $k$. The coefficients are real and vanish for even $n$, with zero constant. For odd $n$ the coefficient is $(4/\pi)\int_0^{\pi/2} k(\theta)\cos(n\theta)\,d\theta$. This gives $Q'(0)=c_*$. Subtracting $\cos\theta/\pi$ leaves the higher coefficients unchanged. The product of the two cosine $L^2$ norms is $\pi/4$, giving the $.009$ estimate. The derivative tail uses $\sum_{n\ge3,\ n\text{ odd}} n r^{n-1}=r^2(3-r^2)/(1-r^2)^2$. On the real line $|j|^2\le u/A^2$ and $R(1+R)/2\ge R^2=1-u/A^2$, hence $|U'|\le b$ follows from $1.1/A^2<1/2$. Near $1$ the multiplier has positive sign and is at least $1-.1(.11)^2$. The Cauchy disks for the two local derivative bounds stay below the slits. For the larger central rectangle, the first Fourier coefficient of the real part on radius $.05$ is $.05U'/2$. This gives $|F_x'|<16$ including the wider rational parameter range. The long verticals need only $|\Re U|\le.0012$ and $|U(s)|\le b$ for real $s$.

At $c=c_*$ the bank datum is $L(Y)=C(Y)/\cosh(\pi Y)$ and $U'(0)=\pi c_* /(2A^2)$. For any admissible competitor in [the fixed-slit comparison](../a14/optimal.md), subtract this solution in real part. On a truncated strip the function $\epsilon \cos(\pi(\Re w-1/2)/2)\cosh(\pi\Im w/2)$ majorizes the bounded difference on the top and bottom for sufficiently large height. It is positive harmonic on the strip. Taking the two limits and then the right derivative at zero proves the claimed optimum for these boundary constraints. This proof works for $Y_0\ge2$ by the bounds on $C$ there. Injectivity of the folding map is unnecessary.

## Quadrature

Differentiating $C$ gives the stated $B$ and $B'$. Each upper bound on $Y^jt$ for $j\le2$ is attained at $Y=2$. For the term coming from differentiating the denominator use $2t(\pi Y-1)\le2\pi Yt$. This yields $|C''|<.5$. In $g''$, the terms from differentiating $\cos^2\theta$ twice, once, and zero times cost at most $.018$, $4(.05)/3$ and $.5/9+.05/3$ respectively, using $0\le Y''\le\sec^2\theta/3$. Taylor's inequality passes to the last endpoint by continuity. The normalized composite midpoint error is bounded by $.16\pi^2/(48N^2)<.033/N^2$. The error $5.1\cdot10^{-12}$ in $C_-$ costs at most twice that in the final coefficient.

The independent calculation uses $N=5000$, Taylor through degree 36 for the cosine and $t=v/(1+\sqrt{1-v^2})$ with $v=\cos\theta/A$. For the logarithm of $t$ normalize into $[1,2.1]$ and use the atanh series through degree 51. The omitted terms are at most $3(.36)^{53}$. With $q=2Yt$ the logarithms in $C_-/(1+t^2)$ are evaluated after cancellation. Keeping the terms through $t^5$ in $\log(1+t^2)/(4t)$ and through $q^7$ in $Y\sum_{j\ge1} q^j/(j+1)$ costs at most $t^7/16+Yq^8/(1-q)$. The closest check of the lower coefficient was at $Y_0=2.2238$, giving
$$
 .314062432314\le c_*\le .314062434960,\qquad
 2.121510916550\le x_Y-1/(4x_Y)\le2.121510916551.
$$

## Displaced edge and real minimum

The two subintervals for bounding $\eta$ use monotonicity of $(5+\log\tau/2)/\tau$ for $\tau>184.9$. With $r=.985$,
$$
 F'(-rb)/b\ge 1-r-(44r^2+6r)b-5.2\rho>0.
$$
The opposite sign at $-1.5b$ follows already from $-1.5+44(1.5)^2b+1.01<0$. Taylor at zero costs at most $(88\cdot8/6+6\cdot2)b^3$ for $D+U$ on $[-2b,0]$, safely below $132b^3$. Completing the square costs a further $(5.2)^2b^3/2$, giving (2).

The larger displacement in [the original edge bound](../a14/slit.md#the-displaced-edge) leaves $a_t\ge\tanh(\pi)/2-8d>.48$ up to height 2, and $a_t\ge(\tanh(\pi)-5d)/|y|>.98/|y|$ above. The latter follows since the radius $.4$ circle has $|Z-i|\le 2/y$ for $y\ge2$, giving derivative bounds $2j!/(.4^j y)$. The normalized derivative constants $17,80,626$ and $|\partial_t^3 J_t|<15000$ follow. At $|y|\le.01$, first bound $|Z'|$ by $T+38\sqrt{d^2+.01^2}<2$, then $a_t$ by $T-2\sqrt{d^2+.01^2}>1.5$. This yields the $310$ derivative estimate and $414b^3$ Taylor cost. At $|y|\le1.7\rho$, $\Re U(iy)=0$ and $U''(0)=0$ give the claimed $70b^3$ cost. The Cauchy radius $.09$ for $Z'''$ lies in the enlarged strip. The first vertical derivative of $\Re Z''$ vanishes at zero height. Also $Z(1+d)=(1+1/d)\tan(Td)\ge T(1+d)$. Therefore the coefficient of $y^2$ in the lower bound on $q_0 a_d$ may be $2.63/\pi<.84$. For the tangent use
$$
 \frac{\xi^2}{2(1+\xi)}\ge \frac12\xi^2-\frac12\xi^3
 \ge \big(.5+\eta-(2+1.05^3/2)b\big)b^2,
 \qquad .84\cdot1.05<5.1/(2\cdot1.7^2).
$$
All three ranges thus leave the margins stated in the proof.

## Contour, cutoff and low energies

The identities $Z(1-w)=1/Z(w)$ and $D(w)-D(1-w)=\log Z(w)$ continue by reflection with the logarithm real on the real axis. The powers used for half-integral $m$ are holomorphic by positivity of $\Re Z$. For fixed $m$ the inverse real parts have at most polynomial growth on the enlarged strip, and the Gaussian window absorbs even an exponential in $|\Im w|$ from the bound on $D'$. The branch points have bounded integrands locally. Thus both the original and the pole contours permit the notch and height limits. The positive measure is finite on bounded intervals by the real transform at 1. On $x\ge1$ and $a\ge1$, $a^m e^{-max}\le e^{-mx}$, so $G(1)\le2$ suffices. For $0<a<1$, $a^m G(a)\le 1+a^m$ suffices. The excess on $[x_*,p]$ follows by integrating $2\sqrt{3(p-x)}$, since $x_*>1/2$. The four banks plus the high and subtracted terms cost at most $6m^2 e^{-.2 m b^{3/2}}$ after integration. Dividing by $e^{mC}$ loses at most $e^{mb^2}$. The resulting upper bound decreases in $m$ and $b$ over the stated range.

For $v<.1$ the distance to 1 from the local saddle line is at most $v+.001$, so the third derivative costs at most
$$
 2T^2/3+300(v^2+2.02b)+(88+300p)(v+.001)/.09+24b+7\rho<6+4000v .
$$
The divided cubic and smooth window error is below $.793345$. Writing $r=\sqrt{mv}$, the omitted vertical and Gaussian tails together cost at most
$$
 3.8r e^{-5\cdot10^{-10}r^2}+\frac{10}{.001r}e^{-10^{-7}r^2}.
$$
Both decrease from less than $10^{-5}$ at $r=\sqrt{6.99\cdot10^{10}}$. The divided connectors and outer tails cost at most $100\sqrt m\,b^{-2} e^{-.2m}$ by their lengths and $W(s)\ge b^2/4$. The Gaussian model with rational window has integral at least $(1-3(.0049)/.2)\sqrt{\pi/1.25}$. Even the weaker constants $.92$ and $.811$ used in the proof leave a coefficient above $.10305$ in (3). Thus $.52/.09<6$ suffices in (4).

## Reconstruction and conclusion

For $s\le0$ the elementary bound in (5) follows from
$$
 (c+r)^2e^{-.495\tau r^2}\le c^2\exp(1/(.495 c^2\tau)),\qquad c=2.015,
$$
by $c+r>0$. For $s\ge0$ use the monotonicity of $F$ and $4b^{-2} e^{-.495(.985)^2\tau}<1$. In (6) the pole stays on the left of the shifted line at equality $s=u$. A displacement gives $v>.24$, $|F_x''|\le18+38p+124b<62$ and $|F_x'''|\le88+300p+500b+7\rho<400$ through height 1. The local second derivative bound improves to $2.5(1+2b)+400(.001+\delta)<3$. Thus the small-height cost is below $3.010$. Through height 1 the further tails keep drop $.0004 v y^2$, and above height 1 they keep $.0004v$ since $16\delta<.0001(.24)$. The divided cost from these two ranges in (6) is at most $4r e^{-4\cdot10^{-10}r^2}<10^{-4}$. The previous outer-tail estimate remains sufficient after using the pole bound $2\sqrt m$ and the normalization in (6).

Finally $Z$ is increasing on the real segment. For $s<u$ this gives $-x Z(u)\le F_x(s)-F(s)$, so the residues have precisely the indicated sign and upper bound. The combined coefficient is at most $4.1(6(3.2+1.01)+1/\sqrt{184.9})<105$. The inequality $\eta>2b$ gives $q_0 Z(1+b)>1$, and $1/Z(3/4)=1/(3(\sqrt2-1))<.81$. The resulting pointwise contradiction applies at the normalized maximum. Normalizing over nonnegative unit weights and using absolute values for signed weights gives the asserted operator estimate. The periodic approximation and fixed-dimensional Gaussian limit then give the density consequence since $\Gamma(m+1)\ge2e^{-2/m}(m/e)^m$.
