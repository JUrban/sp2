# A finite exponent bound with a localized contour window

Use the [effective slit theorem](../../a15/slit.md) and its notation. A rational factor in the window localizes the contributions on the left while preserving the scale of the saddle. This lowers the dimension threshold. All dimensions below are integers. No limiting remainder is used.

**Theorem.** For $n=2m\ge 2\cdot10^{24}$ put
$$
 Y_0=4.0222,\quad b=\frac{.318\pi}{2\cosh^2(\pi Y_0)},\quad
 \rho=\sqrt b,\quad \tau=mb^2,\quad
 \eta=71\rho+\frac{17+\frac12\log\tau}{\tau},\quad
 q_0=\frac2\pi(1-(1-\eta)b).
$$
For any finite $r$-separated family of points in $\mathbb R^n$, all real weights and $t>0$,
$$
 \sum_{i\ne j}u_i u_j e^{-\pi t\|X_i-X_j\|^2}\le
 \left(\frac{m q_0}{\pi r^2 t}\right)^m\sum_i u_i^2 .
$$
Consequently the unrestricted packing density satisfies
$$
 -\frac{\log_2\Delta_n}{n}\ \ge\ \frac12\log_2(2\pi/e)+\frac{(1-\eta)b}{2\log 2}.
$$
The added term exceeds $1.45\cdot10^{-11}$ throughout, and $1.5239\cdot10^{-11}$ from $n=10^{27}$ onward.

## Inputs and parameters

Here $2.11357\cdot10^{-11}<b<2.11358\cdot10^{-11}$, $4.59\cdot10^{-6}<\rho<4.6\cdot10^{-6}$, $\tau>446$ and $71\rho<\eta<.046$. The increment increases with dimension since $\eta$ decreases.

Normalize jointly over the Gaussian scale and weights as in [the finite proof](../../a15/slit.md#normalization-and-packets), and suppose the new gap $q\ge q_0$. We have the uniform packet estimate (3) there since $m\ge10^{24}$ and $q>.6366$. Put $d=2b$, $\lambda=8\rho$ and use the analytic tilt $h$, $F=D+h$, $F_x=F-xZ$ and $X=F'/Z'$ of [the endpoint estimate](../../a12/slit.md). Use the same cutoff $x_*=X(1-\rho)$ as in the finite proof. Replace the window and write
$$
 W(w)=e^{w^2}\left(\frac b{w+3b}\right)^2,\quad
 H(w)=W(w)e^{m(D(1-w)+h(w))}f(Z(1-w)).
$$
The pole of the new window is outside the cut strip. In it the rational factor has modulus at most one. All contour shifts, notch limits and crossing identities still hold for the same reasons. In particular
$$
 H(w)=W(w)\big[e^{mF(w)}G(Z(w))-e^{m(D(1-w)+h(w))}\big].
$$

We summarize the estimates used from the [slit](../../a14/slit.md), [endpoint](../../a12/slit.md) and [finite](../../a15/slit.md) proofs. They use no condition on $m b^{5/2}$ at this stage.

* $X$ increases strictly on $[-2b,1-\rho]$, $s_0=X^{-1}(0)\in(-1.5b,0)$ and $F(s_0)\ge(-.5-69\rho)b^2$.
* For $0\le x\le x_*$, $s=X^{-1}(x)$, $v=1-s\ge\rho$, $F_x(s)>-1.01$, and for $|y|\le3.5$,
$$
 F_x(s)-\Re F_x(s+iy)\ge \frac v{2000}\min(y^2,1).
$$
For $|y|\le.001$ the drop is at least $.1v y^2$, $|F_x'''(s+iy)|\le400$ and $.1\le a:=F_x''(s)/(2v)\le220$. These are the local derivative estimates in the finite proof, before estimating any integrals. On the central rectangle $|F_x'|\le16$. For $|y|\ge3.5$ throughout the strip, $\Re F_x<-1.14$.
* On the four banks, $|H/W|\le m^2e^{-4m b^{3/2}}$. On the right edge, the part of $H/W$ from $x>x_*$ and the subtracted term together cost at most $(m^2+3)e^{-m b^{3/2}}$ in absolute values by the [polynomial envelope](../../a15/README.md). These estimates are independent of $\eta$ given the packet hypothesis.

## Sharpening the left edge

We claim $|H/W|\le e^{mC}$ on the left with
$$
 C=(-.5-\eta+\rho)b^2,\qquad
 F(s_0)-C\ge(\eta-70\rho)b^2 .
$$
Use $J_d(y)\le(2+20000 b)b^2$ from the slit argument. For $|y|\ge.3\rho$ the penalty from the rational term of $h$ is at least $5.4 b^2$ while $\Re U\le0$, in the notation of the endpoint estimate. For $|y|\le.3\rho$, $U$ is odd near 0 and $|U'''|\le4000b$ there by the endpoint proof. Hence throughout $-2b\le s\le0$ at these heights
$$
 |U'(s+iy)-b|\le 2000 b|s+iy|^2\le200 b^2,\qquad
 \Re U(-2b+iy)\le-2b^2+400b^3,
$$
by $\Re U(iy)=0$.
Write $a_d=\Re Z(1+d+iy)$, $\xi=(1+\eta-60 b)b$. The Taylor estimates of the endpoint proof give $q_0 a_d\ge1+\xi-13 y^2$. The tangent inequality at $1+\xi$ gives
$$
 I_+(q_0 a_d)\ge(.5+\eta-62b)b^2-14b y^2
$$
since $b\le\xi\le1.046 b$, $I_+(1+\xi)\ge\xi^2/(2(1+\xi))$ and $13\cdot1.046<14$. The penalty from the rational term is at least $60by^2$. These bounds prove the claim since $20462 b<\rho$.

The following consequence controls the cost of the new window:
$$
 \frac{e^{-m F(s)}}{W(s)}\le 100\,e^{-mF(s_0)}
 \qquad(-2b\le s\le1-\rho).
 \tag{1}
$$
For $s\le0$ this follows immediately. For $0\le s\le1/2$, the endpoint estimate gives $Z'X'\ge(1-s)/1000$. Since $1/2\le Z'\le2$, $X(0)>0$, we have $F'(s)=Z'(s)X(s)\ge s/8000$. Thus $F(s)-F(s_0)\ge s^2/16000$. Setting $r=s/b$, it suffices to bound
$$
 (3+r)^2e^{-\tau r^2/16000}\le 18+32000/(e\tau)<100.
$$
For larger $s$ use $F(s)\ge F(1/2)$ and $W(s)\ge b^2/4$.

## Kernel and error estimates

For $0\le x\le x_*$ set $s=X^{-1}(x)$, $v=1-s$ and $\ell=(mv)^{-1/2}$. With the new window we have
$$
 K(x):=\int_{\Re w=1} W(w)e^{mF_x(w)}\frac{dw}{2\pi i}
 \ge .01\ell W(s)e^{m F_x(s)} .
 \tag{2}
$$
Move the central part $|y|\le3.5$ to $\Re w=s$ with horizontal connectors. The two outer tails and connectors together cost at most $4e^{m(F_x(s)-.13)}$. The bound on the window near the saddle will be relative to $W(s)$.

For $|y|\le.0002$ we have $|F_x'''(s+iy)|\le 4$ when $v\le.0001$. In fact $p-x\le .823 v^2+2.02 b$, $(D-xZ)'''(1)=-2T^2/3+(p-x)Z'''(1)$ and $|(D-xZ)^{(4)}|\le4000$ by the same Cauchy estimate as in [the turning-point proof](../../a15/saddle.md). The distance from 1 is below $.00023$. Also $|h'''|\le .036+36000\rho$ by the [finite proof](../../a15/slit.md#a-finite-saddle-estimate). For $v>.0001$ use $400$.

Substitute $y=\ell u$ and divide by $\ell W(s)e^{m F_x(s)}/(2\pi)$. The extra factor from the window is $R(u)=(1+i\ell u/(s+3b))^{-2}$, of modulus at most one. The resulting integral is within $.012$ of
$$
 \int_{\mathbb R}e^{-a u^2}R(u)\,du.
$$
Indeed on $|y|\le.0002$ the Gaussian comparison with third derivative bound $J$ as above costs at most
$$
 21\ell+30\ell^2+\frac{100J}{6\sqrt{m v^3}}<.008
$$
by integrating $(2.1\ell |u|+\ell^2u^2+Jm\ell^3|u|^3/6)e^{-.1u^2}$. Here $m v^3\ge 9.6\cdot10^7$ in the first case and $m v^3\ge10^{12}$ in the second. The remaining exact vertical costs at most $7\ell^{-1}e^{-2\cdot10^{-11}mv}$ after division. This, the omitted Gaussian tail and the divided connectors and outer tails total less than $.001$ by $v\ge\rho$, $W(s)\ge b^2/4$ and $m\ge10^{24}$.

Now $\Re(1+iz)^{-2}\ge1-3z^2$ for real $z$. Also $\ell^2/(s+3b)^2<.002$ since for $s\le.5$ it is at most $2/(2.25\tau)$, and for $s>.5$ at most $4/(m\rho)$. Thus the Gaussian integral is at least $.97\sqrt{\pi/220}>.11$, by its second moment and conjugation. This proves (2).

## The pole and the localized gain

On the left boundary
$$
 \int_{-\infty}^\infty |W(-2b+iy)|\frac{dy}{2\pi}
 \le e^{4b^2}\int_{-\infty}^\infty\frac{b^2}{b^2+y^2}\frac{dy}{2\pi}\le .51b.
$$
The bank, high-energy and subtracted terms together cost at most $.01b e^{mC}$, using the fixed estimates, since $m b^{3/2}>9\cdot 10^7$ and the window integrates to at most one on each boundary segment. Integrate $H$ around the slit contour. By (2) we have
$$
 \int_{[0,x_*]} \ell W(s)e^{m F_x(s)}\,d\nu(x)\le 100 b e^{mC}.
 \tag{3}
$$

Now introduce a pole at real $u\in[-b,3/4]$. In the boundary integrals of $H(w)/(w-u)$ the factor $1/(w-u)$ costs at most $1/b$, so the contributions just controlled directly total at most $e^{mC}$. For the remaining low energies in the right integral, move the central part to the saddle line through $s$, with a displacement only if $|s-u|<\delta=.01/\sqrt m$. In that case shift to $s'=s-\delta$ if $s<u$ and $s'=s+\delta$ otherwise. This lies inside the strip since $\delta<.001 b$. For $|s-u|\ge\delta$ put $s'=s$. We pick up a residue exactly for $s<u$.

Each shifted integral with connectors and outer tails costs at most
$$
 300\sqrt m\,\ell W(s)e^{m F_x(s)} .
 \tag{4}
$$
Indeed, the denominator costs at most $1/\delta$. On $|y|\le.001$,
$$
 \Re F_x(s'+iy)\le F_x(s)-.09v y^2+30\delta^2.
$$
This is immediate without displacement. When displaced, $v>.24$, $|\Re F_x'(s+iy)|\le 200y^2$ by $F_x'(s)=0$, real symmetry and the third derivative bound. Also $|F_x''|\le60$ along the short horizontal by the explicit derivative bounds. Hence the extra cost is at most $200\delta y^2+30\delta^2$. The new window on the line has modulus at most $2W(s)e^{-y^2}$ since $s+3b>1.5b$. Integration with $dy/(2\pi)$ costs at most
$$
 \frac{2e^{.003}}{2\pi\delta}\sqrt{\pi/.09}\,\ell W(s)e^{mF_x(s)}
 <200\sqrt m\,\ell W(s)e^{mF_x(s)} .
$$
For $.001\le |y|\le3.5$ use the original drop $5\cdot10^{-10}v$ with loss at most $16\delta$ when displaced, which still leaves $10^{-10}v$. Together with the outer tails and connectors as before, this proves (4).

By (3) and (4) the integrated shifted remainder is at most $30000\sqrt\tau\,e^{mC}$. The residues after division by $W(u)e^{m F(u)}$ contribute
$$
 \int_{s<u}e^{-m x Z(u)}d\nu(x)\le 20000\sqrt\tau\,e^{m(C-F(s_0))}.
$$
Indeed $-x Z(u)\le F_x(s)-F(s)$, so apply (1), (3) and $\ell^{-1}\le2\sqrt m$.

Cauchy's formula and (1) at $u$ therefore give
$$
 \frac{H(u)}{W(u)e^{m F(u)}}=
 R_{\rm primal}(1/Z(u))
 \le 4\cdot10^6\sqrt\tau\,e^{m(C-F(s_0))}
 \le 4\cdot10^6 e^{-17}<.17,
$$
where $R_{\rm primal}(t)=t^m f(t)$. The large-$t$ range $t\ge Z(1+b)$ is covered by the real gap bound since $q_0 Z(1+b)\ge1+\eta b-14b^2>1$. For $t\le1/Z(3/4)<.81$ use monotonicity of $G$ as in the finite proof to get $R_{\rm primal}(t)\le.81^m+.17$. This contradicts the normalized supremum one. Undo the scaling and pass to density as in [the finite proof](../../a15/slit.md#consequences), proving both claims.

## Variable slit and alternative envelope

The proof extends unchanged to $3.7\le Y_0\le4.0222$, **provided** the normalized packet estimate (3) of [the finite proof](../../a15/slit.md) holds on this longer midline range. The lower limit on $\tau$ and lower bound on $b$ persist, and $b<2\cdot10^{-10}$. In the proof above $\rho<1.415\cdot10^{-5}$ then gives $\eta<.046$ and $20462 b<\rho$. The local derivative bound $J=4$ and the remaining uniform estimates still hold by substitution. For the packet input one need only require $q\ge q_0$.

For $m\ge10^{27}$ one can also replace the polynomial dual envelope by the [centered gamma estimate](gamma.md), using
$$
 \lambda=16\rho,\qquad
 \eta=79\rho+\frac{17+\frac12\log\tau}{\tau}
$$
in place of $8\rho$ and the original $\eta$. At $Y_0=4.0222$ the increment still exceeds $1.5239\cdot10^{-11}$. Here are the changes. The value of $\lambda$ remains in the range of the [endpoint descent proof](../../a12/slit.md), and all real and complex derivative bounds used above persist. The bound at the minimum now reads
$$
 F(s_0)\ge(-.5-77\rho)b^2 ,
$$
since the last completion of the square in the endpoint proof becomes
$$
 s_0^2/2+b s_0-76\rho b(s_0+2b)-200 b^3
 \ge(-.5-76\rho-3088b)b^2.
$$
Thus the same reconstruction margin holds. The bounds on the cutoff $x_*$ use only $|h'|\le1.01 b$ there and $h'<0$, both unchanged. The high-energy terms together on the right now cost at most
$$
 (m^2 e^{512m^{1/3}}+3)e^{-9m b^{3/2}}\le(m^2+3)e^{-m b^{3/2}},
$$
because $512m^{-2/3}\le8b^{3/2}$. The bank bounds only improve. This proves the alternative.
