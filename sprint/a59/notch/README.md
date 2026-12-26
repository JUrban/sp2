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
