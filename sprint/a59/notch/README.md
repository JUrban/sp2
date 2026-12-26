# Independent audit of the short left displacement

I checked [notch.md](../../a55/wide/notch.md) at 3bb526f, using the [two-sided packet](../../a55/wide/reduced.md) and [dual envelope](../../a55/wide/envelope.md) as input theorems. All four source scripts replayed successfully. The only mismatch I found in the direct checks was the third window bound in `kernel.py`. The test used $M=1.01$ when $.05<v\le.5$, valid since $s\ge.5$, whereas the proof used $M=9$. After coordination with a55, commit 75c61b6 now uses 9. I also checked with 9. No parameters or gains change.

Both [shape.py](shape.py) and [kernel.py](kernel.py) here use the [integer interval operations](../../a52/enclose.py) with unit $10^{-40}$. The results in [shape.log](shape.log) bound the final reconstruction coefficient $(.72+2.8\sqrt{mb})B$ including the outer rays and right-edge costs. The last column is a lower bound on $10^{12}(-\log_2(\Delta_n)/n-\beta)$ valid from that dimension onward.

| Packet | Minimum $n$ | $L$ | $\gamma$ | Reconstruction upper bound | Gain |
|---|---:|---:|---:|---:|---:|
| Two extra caps | $7.8\cdot10^9$ | 1.53 | .014 | .927203 | 24934 |
| Two extra caps | $8\cdot10^9$ | 1.52 | .030 | .899740 | 53430 |
| Two extra caps | $10^{10}$ | 1.45 | .110 | .555486 | 195912 |
| Classical | $9\cdot10^9$ | 1.53 | .014 | .862150 | 22898 |
| Classical | $10^{10}$ | 1.48 | .080 | .848977 | 130848 |

## Domain, correction and descent

The new left cut rays in the $w$ plane are $\Re w=-\epsilon\rho$, $|\Im w|\ge L\rho$. They lie outside the notched contour because the connectors have absolute height $(L-.01)\rho$. For individual low-energy integrals the saddle lines used even outside the contour satisfy $\Re(w/\rho+\epsilon)\ge\epsilon-1.01\rho>0$. Thus the entire central homotopy is valid and no cut of $S$ is crossed. The denominator of the window has real part at least $r$. On the added portion of the full contour, $|w|<3.4\rho<.01$ keeps $U,Z,D$ regular and $\Re Z>0$ follows from $8|w|<p$. Reflection gives $\Re Z(1-w)>0$ there as well. The original slit endpoints, four detours, straight banks and horizontal truncations still work, since the correction on the original strip has nonpositive real part and the window is bounded by $9e^{1-y^2}$ there. See the [earlier audit](../README.md) for the four-pair geometry and derivative bounds.

For $z=x+iy$, $x\ge0$, direct squaring gives $\Re S\ge x$. Indeed $|L^2+z^2|\ge |z|^2-L^2$. Also $1/u-u=2z/L$ and $\Re u>0$ at $x>0$ imply $|u|\le1$, including boundary limits. In the upper half of the right half-plane $\Im u\le0$, so $\partial_y\Re V=(k/2)\Im(u^2)\le0$. Expanding $u=(S-z)/L$ gives (1) with $C=\chi L^3/6$. The derivatives follow from $u'=-u/S$ and $S'=z/S$. In particular $h',h'',h'''$ receive terms $bV',\rho V'',V'''$, respectively.

On $s\ge1/2$ one has $z\ge1/(2\rho)$, so $|V'|\le L^2b/2$ and $\rho V''\le2L^2b^2$. On the left half, $U'$ is nonnegative, and the other derivative terms lie in $[-(\lambda+1/2)b,0]$. This gives the stated $1.02b$ bound. The signs of $F'$ at $-1.01b,-.4b$ follow by Taylor with $|D'''|\le88$ and $|U''|\le6b$. In the vertical drop the change in $\Re V$ is favorable, and the energy adjustment from $h'$ is favorable on the right half. The adverse cost through height one is bounded by $(250+2\cdot1.02\cdot19\cdot2)bvy^2$ using $Z'(s)\ge1/2$ and $v\ge1/2$ on the left half. Above height one the loss $<.0013$ is absorbed by $.011v$ for $v\ge.13$ and $.0048$ otherwise. This gives (2) and $Z'X'\ge.6v$ by taking the small-height limit. The strict increase holds through the closed endpoint even though the lower bound vanishes there. For (3), $V(\epsilon)\ge-k\epsilon/2$, and the minimum of $.49s^2+bs$ is $-b^2/1.96$. The real saddle and connector estimates with these bounds pass the integer checks.

## Notch comparison

On the outer rays the loss is at least $D_*$ because $\Re V(it)$ from the right is decreasing for positive $t$ and $|V'|\le k/2$ in the right half-plane. The tail weight satisfies
$$
 |r+S(\epsilon+it)/L|^2\ge r^2+|1+(\epsilon+it)^2/L^2|\ge t^2/L^2-(1-r^2).
$$
Integrating the reciprocal for $t\ge L$ yields the logarithm in (4). The central detour has two identical halves, as do the rays. The resulting measure is $\rho/\pi$ times each dimensionless integral, explaining the factors in (4) and (6).

On $w=-\rho\zeta$ set $t=\Im\zeta$, $j=\Re\zeta$, $A=\Re Z(1+\rho\zeta)$. Substituting $I(q_0A)$ for $I_+(q_0A)$ and using $\log(1-\gamma b)\le-\gamma b$ yields the upper bound with $\gamma b(pA-1)$. If $q_0A<1$, the error is bounded by $d^2/(2(1-d))$ for $d=1-q_0A$. The vertical Taylor estimate gives $d\le b f_*-j\rho(1-\gamma b)$. This is negative for $j>.005$, and otherwise the error divided by $\rho^3$ is below $.004054$.

Writing $v=\rho\zeta$, the Taylor coefficients of $D(1+v)-\log T$ in degrees 1 through 5 are
$$
 1,\quad \pi^2/12,\quad \pi^2/18,\quad 7\pi^4/1440,\quad 7\pi^4/1800 .
$$
For $pZ(1+v)-1$ they are $1,\chi,\chi,\pi^4/120,\pi^4/120$. This gives the three surviving coefficients $-\chi/3,-\pi^4/288,-\pi^4/225$. The Cauchy estimate gives the remainder coefficient $<36$ even using $|v|<.01$. The other two errors use $|U'''|\le24b$ and $|Z''|\le2.85$. Their sum including the Cauchy remainder divided by $\rho^3$ is below $.002582$.

In units of $\rho^3$, the linear term in $j$ is $-(1-\lambda-\gamma)j\le-kj$. The unshifted cubic is $-\Re(\chi\zeta^3/3)$. Combining them with $V(\epsilon-\zeta)=V(\zeta-\epsilon)+P_*(\zeta-\epsilon)$ leaves the stated difference of $P_*$ values. For the independent numerical calculation let $x=j-\epsilon$ and
$$
 A_1=L^2+x^2-t^2>0,\quad N=\sqrt{A_1^2+4x^2t^2},\quad s=\sqrt{(N+A_1)/2},\quad d=(s-x)/L .
$$
Then $S(x+it)=s+ixt/s$ and $u=d(1-it/s)$. In particular
$$
 \Re V(x+it)=C\left(\frac{3d+d^3(1-3t^2/s^2)}4-1\right),
 \qquad |r+S/L|^2=r^2+2rs/L+N/L^2 .
$$
These purely real formulas work across $j=\epsilon$ on the connectors. I used 1,536 equal closed cells on each segment and the full interval evaluation, adding $.0045$ whenever $j>.005$ is uncertified. Every cell gives $Q<-.2$. For positive $x$ the rational upper bound $(\sum_{k=0}^{14}(x/16)^k/k!)^{-16}$ suffices for $e^{-x}$. The exact slope formula was enclosed directly for each row. Since $.198m\rho^3>1/2$ already at each first endpoint, multiplying the upper bounds by $\sqrt m$ preserves decrease. The same holds for (7) by its rate times $m$ exceeding $5/2$. This proves that a single check per row suffices.

## High energies and the saddle kernel

The new cutoff still satisfies $p-x_*<1.76b$. The derivative estimate used here follows by integrating $|Z''|<3.5$ on the real segment through $1$. Thus the upper bound on the envelope excess is $1.58\cdot2\sqrt2(1.76b)^{3/2}/3<3.49\rho^3$. On the right and all retained and detoured banks $\Re V\le0$ and $\Re z\ge.46/\rho$. The window factor is at most $(1+r)^2L^2b/.46^2<.001$. This preserves the original bounds after integrating the four banks, four arcs and right-edge pieces. The check of (7) uses the smaller global slope and the larger global $\rho$ in the rate, and gives a log margin above 2.33.

For the third derivative of $F_x$ through absolute height $.001$, put $Y=.001/\rho$. Then $|S(z)|^2\ge L^2+(\Re z)^2-Y^2\ge|z|^2$ since $2Y^2<L^2$. The exact formula for $V'''$ gives $|V'''|\le3/(L^2-Y^2)$ and, if $v\le.05$, the additional small factor from $|u|\le L/(2\Re z)$ gives $|V'''|<.001$. On the $.051$ disk about one, using Cauchy radius $.74$ in the $.8$ disk gives
$$
 |(D-xZ)^{(4)}|\le 7\pi^4/60+16pT^5/5+.051(264/.74^4+1440p/.74^5)<300.
$$
The values at one and $p-x\le v^2+2.04b$ give precisely the stated $J$. The small-height drop supplies $a\ge g$ in each case.

For the window use $S(\Re z)\le L+\Re z$ and $\Re S(z)\ge\Re z$. This gives ratio at most $9$ everywhere. If $s\ge.5$, the stronger $S(\Re z)-\Re z\le L^2/(2\Re z)$ gives $1.01$. At small heights, $\Re S(z)\ge\sqrt{L^2+(\Re z)^2-Y^2}$ gives ratio at most $1.19$ and $\Re S(z)>.88 L$. Combining these with the logarithmic derivative proves the bounds $1.5/\rho,7$ on the normalized vertical derivative in the two ranges. On the real line, $\rho(r+1+\epsilon/L)+1/L<1+r$ gives $W(s)\ge b$.

The small-height pointwise Taylor estimate follows by separating the ratio of windows and then interpolating between the Gaussian and actual exponents. Both exponentials have modulus at most $e^{-gt^2}$ there. Integrating the two remainders against $dt$ costs $U_s\ell/g+J/(6g^2\sqrt{mv^3})$. With an additional divisor $|t|$ the cost is
$$
 \sqrt{\pi/g}\big(U_s\ell+J/(12g\sqrt{mv^3})\big).
$$
For the remaining heights, $|t|\ge.001/\ell>1$ and the tail comparison still works. The first two terms of $T_s$ follow by integrating the Gaussian bounds on either side of zero. The height range from 1 to 1.9 has length $1.8$ on both sides together, giving the factor $18/\ell$ with the ratio bound 9. On original tails and connectors use the $.2$ exponential drop, $W(s)\ge b$ and $9e^{1-y^2}$ as in the source. These upper bounds decrease with $mv$ or $m$ in the relevant ranges.

The [independent kernel log](kernel.log) gives the following strict upper bounds, including the tail costs. I used $M=9$ for all $v>.05$. In the smallest-$v$ row, $300v^2/\sqrt{mv^3}$ is bounded by $300/\sqrt m$ and the other square-root term decreases in $v$.

| Range | Kernel error | Pole error |
|---|---:|---:|
| $s\le.001$ | .061575 | .008867 |
| $.001<s<.5$ | .098849 | .013446 |
| $.5\le s<.95$ | .749616 | .058041 |
| $.95\le s\le1-1.4\rho$ | .172644 | .020586 |

Thus (8) holds with the two factors $.365,.12$. Equation (9) follows by integrating over low energies on the original right edge and applying Cauchy's theorem. Low energies have bounded measure because $G(1)$ is finite. The Gaussian window supplies absolute integrability there before any contour moves.

## Signed pole and reconstruction

On the real saddle segment through $.001$, $F''>.9$. The real window satisfies $\log(1/W(s))\le (s/\rho+\epsilon)^2/L^2$ by $\sqrt{1+t}\le1+t/2$ and $\log(1+t)\le t$. At the minimum $0\le s_0/\rho+\epsilon\le\epsilon$. Bounding the square of the sum by twice the sum of squares leaves a negative coefficient of $(s-s_0)^2$ and gives $E(s)\le1.001$. For $s\ge.0005$, use $F(s)\ge F(.0005)$, the curvature through $.0005$ and $W(s)\ge b$.

For $u_0\in[-b,3/4]$ the paid boundaries have distance at least $1.4\rho$ from the pole. Indeed the translated vertical has distance at least $3\rho-b$, other left pieces at least $t_0\rho$, and the right edge at least $.25$. Each low energy can then be moved separately as for (8). With upwards vertical orientation the original integral equals the moved one including its connectors plus a positive residue exactly when $s<u_0$. Under $y=\ell t$ the pole cancels the scale factor $\ell$ and contributes $1/(d_0+it)$, $d_0=(s-u_0)/\ell$. The Gaussian model has real part of sign $\operatorname{sgn}d_0$ and magnitude bounded by the mass of $|d_0|/(2\pi(d_0^2+t^2))$, namely $1/2$. The error estimate above applies uniformly by $|d_0+it|\ge|t|$. Its integrability at zero uses the vanishing Taylor error. The connectors and original tails also satisfy $\ell/|w-u_0|\le1$.

After dividing by $W(u_0)e^{mF(u_0)}$, the residue is bounded by $e^{-mxZ(s)}$ by monotonicity of $Z$. In units of $\sqrt m e^{-mF_0}$ times the integrand of (9), this costs at most $\sqrt v E(s)/B_s$. The moved integral costs at most $\sqrt v E(u_0)/B_s$ times the pole error plus the possible $1/2$ only when there is no residue. Thus for $s\le.001$ the combined bound is at most
$$
 \frac{\sqrt{1+1.01b}\cdot1.001\cdot1.012}{.365}<2.8.
$$
For $s>.001$ and $u_0\ge.0005$, the two $E$ factors are at most $.001$. Otherwise $s-u_0>.0005$, so the absolute kernel comparison in (8) with pole modulus at most $2000$ suffices. Both bounds are below 2.8. Since the original pole integral on the right is bounded on the compact energy range, one may integrate this pointwise inequality for its real part without interchanging an absolute integral through the pole. Strict increase of $X$ leaves only countably many exceptional $u_0$ corresponding to atoms. Continuity of the original expression then covers them.

Using $1.001/1.4<.72$ on the paid boundary terms gives the coefficients at the top of this audit. They imply the requisite contradiction since $(1-\gamma b)(1+b)>1$ and $.81^m+.99<1$. Joint normalization, Fourier positivity, periodic approximation and Stirling then give the finite operator and density conclusions, including odd dimensions. The gain check uses only $\gamma b/(2\log 2)$.

## Replay

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for f in shape kernel
do
    taskset -c 10 venv/bin/python -B sprint/a59/notch/$f.py
done
~~~
