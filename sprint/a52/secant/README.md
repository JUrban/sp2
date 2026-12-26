# Audit of the secant contour

I checked [the proof](../../lead/secant/README.md) and [the certificate](../../lead/secant/cert.py) at ea24b69. This supplements [the previous audit](../final/README.md) with the changed parameters and estimates. I take [the secant packet theorem](../../a37/ratio/secant/README.md) as input and checked its applicability. I found no remaining issue with the changes. The independent lower bound at $n=2\cdot10^{16}$ exceeds $.604402870510648887$. All seven eleven-place floors agree with the table.

## Polygon and bank budget

[polygon.py](polygon.py) extracts the two literal tables and works in integer polynomials. The 52 pole pairs give slope factor $1.109361476040$ exactly. All satisfy $T<X(B)$, $B+T<1$ and the earlier pole and norm tests. The total variation in $X$ is $.506$. The length estimate remains $.3(.55+.506)<.32$.

With the [previous homogeneous coordinates](../final/README.md#exact-polynomial-checks), set $p=PV^2H^4$ and $q_*=(Q+X^2V^2)H^4$. Clearing the new height inequality by $600000V^2H^{16}$ gives
$$
 99999p(6H^8+3pH^4+2p^2)q_*-577200xvH^{14}>0.
$$
This has degree 16 before removing the exact factor $s^2$ on the first segment. For the unreduced fraction $J=N/L$ made of 104 terms as before, the two additional sign tests are
$$
 N>0,\quad (99999q_*^2-1323000xv^2H^5)L-100000q_*^2 N>0.
$$
Their degrees are 416 and 424. A single midpoint split of the final segment from $V=.53$ to $.55$ suffices for all 147 polynomial tests. Each polynomial has nonnegative integer coefficients with strictly positive first and last coefficients. This proves positivity over the whole closed segment, using the limiting values at the tip. See [polygon.log](polygon.log).

Since $|\zeta|^4=1-PV^2$, $0\le PV^2<1$ and the first three terms of $-\log(1-PV^2)$ give a lower bound. Combining this with the previous angular estimate $\pi|u|\le XV/(.99999Q')$ gives $Y-Y_0\ge.2405|u|$. At the tip and endpoint $u=0$ suffices.

[scalars.py](scalars.py) uses the [integer enclosures](../product/README.md) in units of $10^{-40}$. The tip ratio exceeds $2.031002080261$, the bank constant exceeds $.312422665866$ and $409<A<410$. Applying the [derivative factorization](../final/README.md#folded-geometry-and-bank-budget) on 128 equal cells of $[Y_0,2.4]$ gives a lower bound above $1.025853377$. For $t=e^{-\pi y}$ and $q=y^2+.25$, the negative term uses the largest $qt$ on the cell and the positive factor uses the smallest $yt$. Both functions decrease. The upper bound $1/q-6.21t$ on the logarithmic modulus derivative decreases and is below $.2004$ at $Y_0$. The single-height loss bound is below $.442081$, the curvature below $.008632$, and the credit above $.410398$. The resulting cost coefficient with the paper's slack is below $13.220512<13.23$. The other derivative bounds pass using $1/409^2<.000006$.

As $1.0258\cdot.2405>1.23\cdot.2004$ and $(1-\sigma)_+\le|\log\sigma|$, the required secant condition follows. The annulus follows from $.208\cdot.04<\log(1.01)$. With $D_0=2.031$ and $R=\sqrt{1+D_0^2}$, $R-D_0<.233$ and $D_0/R>.897$. The lower bound on $4(h-h_0)/(1-\sigma)$ for $\sigma<1$ exceeds $.0051392$, and the other multiplier comparison uses $1.2\cdot.233<(D_0-1-.005)/2$. The normalized gap exceeds $.636615$, with $301<m^2$.

## Crossing and reconstruction

[correction.py](correction.py) checks the changed coefficients uniformly on $3.1\cdot10^{-6}<b<3.3\cdot10^{-6}$ with $m\ge10^{16}$. Here $\tau\ge96100$ and $\eta<.004407$. The rational first derivative costs $1.155\rho b$, so the total with the linear penalty is $2.165\rho b<2.17\rho b$. The [earlier left-edge proof](../final/README.md#two-scale-correction) retains $1+\eta<1.005$ and the lower minimum estimate now has coefficient $-1/2-2.17\rho-22b$ in units of $b^2$.

The new cutoff gives $(p-x_*)/b<.742491<.744$. Using $.744$ the dual excess is below $.955962b^{3/2}$. The right and detour penalties therefore preserve the $.04b^{3/2}$ margin. For the actual $b$, [scalars.py](scalars.py) checks
$$
 10m^2\exp[-m(.04-1.44\sqrt b)b^{3/2}]<.001b
$$
at $m=10^{12}$, where the left side already decreases. The small-$v$ curvature bound holds by $.7(\pi/2)^2+87\rho/.4<2.5$.

For the local kernel, $v\ge.4\rho>.000699$. On $0<v\le1+2b$,
$$
 2vJ'-3J\le-5.1+300v^2-2500v<0,
$$
so $J/v^{3/2}$ decreases. At $.000699$, $J<4.751$ gives total cost below $.004762751$. Replacing $J$ there by 5 gives an upper bound below $.005012911<.006$. The updated source at ea24b69 checks this displayed $.006$ inequality explicitly. The remaining tail estimates use larger $mv$, with the same $v>.24$ for shifted poles.

Finally $3.23893026635101\cdot10^{-6}<b<3.23893026635102\cdot10^{-6}$. The term $(3.35+\frac12\log\tau)/\tau$ decreases in the whole range, and switching from $3.65$ to $2.17$ gives a positive jump. See [scalars.log](scalars.log) and [correction.log](correction.log).

## Replay

From the repository root with python-flint installed, run

~~~sh
set -eu -o pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for check in lead/secant/cert a52/secant/polygon a52/secant/scalars a52/secant/correction
do
  taskset -c 2 venv/bin/python -B sprint/$check.py | diff -u sprint/$check.log -
done
~~~

These are independent arithmetic checks and a mathematical review. No formal proof is claimed.
