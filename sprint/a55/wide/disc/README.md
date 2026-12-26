# A polynomial window and a gain from dimension $4\cdot10^9$

For unrestricted congruent ball packings in every integer dimension $n\ge4\cdot10^9$,
$$
 -\log_2(\Delta_n)/n\ge\tfrac12\log_2(2\pi/e)+8.867\cdot10^{-9}.
$$
The [mass-split result](../window/README.md) gives this bound from $4.5\cdot10^9$ onward. This note treats $m_0=2\cdot10^9\le m=n/2\le m_1=2.25\cdot10^9$.

We use [the local displacement proof](../notch.md) and its [adapted kernel estimates](../window/README.md#kernel-constants). The new step is to bound a signed integral on the original imaginary axis, using two real values of the normalized primal function. A polynomial in a disk coordinate makes the omitted tails inexpensive. The Cauchy reconstruction at real points continues to use the locally displaced contour.

## Notation and outline

Use the [ratio 2.034 packet and four-pair detour](../laplace/README.md), [polynomial dual envelope](../envelope.md) and all their notation for the crossing pair and detours. Both the packet and envelope hold at $m_0$. In particular $T=\pi/2$, $p=1/T$, $\chi=T^2/3$, and
$$
 Y_0=2.13855,\qquad c=.3124486,\qquad
 b=1.072076\frac{\pi c}{2\cosh^2(\pi Y_0)},\qquad \rho=\sqrt b .
$$
Use the normalization and argument by contradiction in the local displacement proof with
$$
 L=1.625,\quad \lambda=.0175,\quad \gamma=.00231,\quad
 \epsilon=.002,\quad r=1/2,\quad q_0=p(1-\gamma b).
$$
Keep $k=\chi L^2/2$, $C=kL/3$, $S(z)=\sqrt{L^2+z^2}$, $V(z)=C((3u+u^3)/4-1)$ with $u=L/(S+z)$ and the same principal square root. Here $1<k<1.09$. We retain the term $(k-1+\lambda+\gamma)j$ in the displaced edge calculation, allowing either sign.

Define the disk coordinate $d(z)$ and polynomial $P_*$ by
$$
 d(z)=\frac{z}{L+S(z)},\qquad P_*(d)=1+1.849d-3.378d^2+4.062d^3-4.637d^4+1.604d^5 .
$$
Throughout the cut plane $|d|\le1$ because $|L+S|^2\ge L^2+|L^2+z^2|\ge|z|^2$. With $z=w/\rho+\epsilon$ take
$$
 h(w)=U(w)-\lambda bw+\rho^3 V(z),\quad
 W(w)=e^{w^2}\left(\frac{1+r}{r+S(z)/L}\right)^2 P_*(d(z)).
$$
The notation $F=D+h$, $F_x=F-xZ$, $X=F'/Z'$, $s_0=X^{-1}(0)$ and $H$ from the local proof is unchanged. Put $M=m\rho^3$, $M_i=m_i\rho^3$, $f_0=k\epsilon/2+\rho/(4\cdot.49)<.002$. As before $F_0=F(s_0)\ge-f_0\rho^3$. All boundary contributions below use the positive divisor $\rho e^{-M f_0}$.

For the analogue of (9) in the local proof, integrate with the entire imaginary axis as left boundary. Denote by $B_{\rm mass}$ an upper bound on the resulting signed left integral plus the other controlled boundaries after division. For use with the pole, replace the segment $|\Im w|\le.995L\rho$ by its translate to $\Re w=-1.45\rho$ with horizontal connectors. Denote the absolute bound for the controlled pieces of this latter contour by $B_{\rm pole}$. All cuts and poles remain outside as before. Every point on the pieces paid absolutely with the pole is more than $1.44\rho$ from $u_0\in[-b,3/4]$. Use positive upper bounds for both costs. Since $\rho e^{-M f_0}\le\rho e^{mF_0}$, these bounds remain valid for the larger divisor used in the original comparison. We prove
$$
 R(1/Z(u_0))\le (1.001/1.44)B_{\rm pole}+2.58\sqrt{mb}\,B_{\rm mass}<.99 . \tag{1}
$$

## Kernel and pole comparison

Here and below the explicit scalar substitutions are checked in [check_kernel.py](check_kernel.py). We include the changes needed for the larger $k$ and the window.

The signs of the vertical change of $V$ are the same as in the local proof. On real saddle lines $s\ge-1.01b$ the argument of $V$ has positive real part. On the real segment use $-.545\le V'\le0$, $0\le V''\le k/L$, and on $s\ge.5$ use $|V'|\le kL^2 b/2$, $\rho|V''|\le2k L^2 b^2<b$. In particular $|h'|\le1.02b$, $F'(-1.01b)<0<F'(-.4b)$. These give the same descent, $X$ monotonicity and $F_0$ lower bound by (2), (3) of the local proof, retaining $k\epsilon/2$ at zero. The same curvature bounds persist with $\rho k/L$ on the left. The cutoff $x_*=X(1-1.4\rho)$ satisfies $p-x_*<1.76 b$. On the central window $|y|\le.001$ one still has $|\Im z|\le L/2$, $|V'''|\le2\chi$ and for $s\ge.95$ the sharper bound $3k(L\rho)^2\rho^2/(4\cdot.95^4)<.001$. All earlier third derivative bounds follow, including $6$ when $s\le.001$ at low energies.

One has $|P_*|\le17$, $|P_*'|\le48$ on the closed unit disk, $P_*>.49$ on $[0,1]$ and $P_*\ge1$ on $[0,.18]$. For the last two bounds use 2048 equal intervals and direct comparison of the linear term with the higher terms, respectively. Thus $W(s)\ge.05b$. For $s\le.001$ in the real saddle range, $0\le s/\rho+\epsilon<.58$ and $0\le d<.18$. The bound $E(s)=e^{m(F_0-F(s))}/W(s)\le1.001$ persists, as does $E(s)\le.001$ for $s\ge.0005$. Indeed the extra polynomial factor does not increase $E$ at small $s$, and at larger $s$ use $W(s)\ge.05b$ and $F(.0005)-F_0\ge.45\cdot.0005^2$.

For $s\ge-1.01b$ and all $y$, $|W(s+iy)|/W(s)\le9\cdot17/.49<313$. For $s\ge.5$ this improves to $3$. In fact if $x=\Re z\ge X>0$, then
$$
 |1-d(z)|\le L(1+L/(2X))/X
$$
by $|S-z|\le L^2/(2X)$, and the ratio of the square-root factors before squaring is at most $1+L^2/(2X^2)$. The polynomial ratio is at most $1+96L(1+L/(2X))/(.49X)$ by the derivative estimate. Use $X=.5/\rho$.

For $|y|\le.001$ we have
$$
 \frac{|W'(s+iy)|}{W(s)}\le U_s,\qquad
 U_s=\begin{cases}
 1.1/\rho &s\le.001,\\
 8/\rho &.001<s<.5,\\
 20&s\ge.5 .
 \end{cases}
$$
To verify them set $x=\Re z$, $d=d(z)$, $d'=L/(S(S+L))$. An upper bound for the left side multiplied by $\rho$ is
$$
 \left(\left|P_*'(d)d'-\frac{2P_*(d)z}{S(S+rL)}\right|+
 2.01\rho|P_*(d)|\right)
 \frac{(S(x)+rL)^2}{|S(z)+rL|^2 P_*(d(x))}.
$$
For $x\in[0,.58]$ and $[.58,8]$ the script evaluates this by full rectangles up to $\Im z=.58$ with grids $96\times96$ and $256\times32$, respectively. For $x\ge X$ with $X=8$ or $.5/\rho$, use $|d'|\le L/X^2$, $|z/S|\le1$ and the resulting polynomial ratio at most $1+48 L\cdot.58/(.49X^2)$.

Use [the preceding Gaussian comparisons](../window/README.md#kernel-constants) with these new $U_s$, ratio bounds $313,3$ on the tails, and $v=1-s\ge1.4\rho>.00245$. In the absolute error $T_s$ from heights 1 to 1.9 use $626R_0 e^{-.0005R_0^2}$ where $R_0=\sqrt{mv}$. For connectors and outer tails use $10^6\sqrt m\,b^{-1}e^{-.2m}$ by the bound on $P_*$. Each costs below $10^{-6}$. The integrated Taylor errors including tails are below $.031,.515,1.052,.647$ on the branches $s\le.001$, $.001<s<.5$, $.5\le s<.95$, and $.95\le s\le1-1.4\rho$, respectively. The signed pole errors are below $.007$ in the first case and $.2$ elsewhere. This gives the kernel floors $.392$ for the first case and $.07$ otherwise, since $\sqrt{\pi/1.25}-1.1>2\pi\cdot.07$. The three joint pole and residue estimates remain below $2.58$ by substitution. This proves the first inequality in (1), including the limiting argument at any atomic energy.

## Absolute boundaries

On the right and the detours $\Re w\ge.46$, so the window factor multiplying $e^{w^2}$ has modulus at most $17(1+r)^2L^2 b/.46^2<.01$. The right-edge contributions above $x_*$ and the subtracted term, and the eight arcs and banks, have combined cost at most $10^{-6}\sqrt{m_0/m}$ as in [the mass-split proof](../window/README.md). The same rate checks hold here by $m_0 b(.46\lambda-f_0\rho)>\log(16\cdot61\cdot10^6/\rho)$ and $m_0 b(\lambda-(3.49+f_0)\rho)>\log(10m_0^2\cdot10^6/\rho)$.

For the pole contour use the absolute integrals in [the variable proof](../laplace/contour.md#boundary-checks) with $a=1.45$, $t_0=.995L$. In the normalized log cost on the displaced vertical and horizontal connectors restore the exact term $(k-1+\lambda+\gamma)j$ omitted there by sign. Multiply the absolute window bound by $|P_*(d(\epsilon-\zeta))|$ for $\zeta=j+it$. The script [check_edges.py](check_edges.py) checks strict negativity of the combined normalized exponent after adding $f_0$, allowing evaluation at $m_0$.

For $w=i\rho y$, $y\ge t_0$, the normalized log cost excluding the window is at most $-M(C(1-(1-t_0^2/L^2)^{3/2})-k\epsilon/2-f_0)$ by (4) of the local proof. Use this on $[t_0,Y]$ for $Y=4.5$. On $y\ge Y$ use $-M(C-k\epsilon/2-f_0)$. For the latter integral on both contours substitute $s=L/y$. Writing $q=\epsilon s/L+i$ and $S_*=i\sqrt{-q^2-s^2}$, the window measure on the two rays together is bounded by
$$
 \frac{L(1+r)^2}{\pi}\frac{|P_*(q/(s+S_*))|}{|rs+S_*|^2}\,ds
 \qquad(0\le s\le L/Y).
$$
This follows since $S_*=sS(\epsilon+iy)/L$ with the square-root sign fixed by continuity at $s=0$. All these absolute checks use 2048 equal cells per integration interval. The part from $Y$ onward including the other controlled boundaries is below $.150251$ after multiplying by $2.58\sqrt{mb}$. This follows at $m_0$ since $M_0(C-k\epsilon/2-f_0)>1/2$. The full pole cost $(1.001/1.44)B_{\rm pole}$ is below $.040043$.

For the mass estimate on the original axis let $\alpha=(Tq-1)/b$ index primal energies $q$, so $\alpha\ge-\gamma$. At $0\le y\le Y$ pay the terms $\alpha\ge36$ absolutely. Indeed $p\Re Z(1-i\rho y)=\tanh(T\rho y)/(T\rho y)\ge1-\chi b y^2$, and the real gap bound for this submeasure gives the extra penalty $m g^2/(2(1+g))$ for
$$
 g=(1+36b)(1-\chi b y^2)-1>0 .
$$
Use $\Re V(\epsilon+iy)\le C((1-y^2/L^2)_+^{3/2}-1)+k\epsilon/2$ and $|W(i\rho y)|$ bounded by dropping $e^{-b y^2}$. The combined exponent is negative on each of 2048 closed cells. After multiplying by $2.58\sqrt{m_1 b}$ this high-energy cost is below $.001195$. All the absolute terms of (1) together are below $.192$.

## Signed central integral

Write $f(t)=\int e^{-mtq}d\mu(q)$ and $d\sigma(q)=T^m e^{-mTq}d\mu(q)$. The positive measure $\sigma$ has mass $R(T)\le1$. On $w=i\rho y$ put
$$
 A(y)=\frac{D(1-w)-p Z(1-w)+1+\log p+h(w)}{\rho^3}+f_0,
 \qquad B(y)=\frac{1-p Z(1-w)}\rho .
$$
For each remaining energy define $J=M\alpha$, so $-.0281<J<437$. Substitution and conjugation give its contribution to the signed central integral in $B_{\rm mass}$ per unit $d\sigma$, multiplied by $2.58\sqrt{m_1 b}$, as
$$
 I(M,J)=N\Re\int_0^Y W(i\rho y)\exp(MA(y)+JB(y))\,dy,
 \qquad N=2.58\sqrt{m_1 b}/\pi.
$$
This common multiplier using $m_1$ suffices for an upper bound since the final estimate for the signed central integral is positive.

For $J<235$ we use $t=0$ below. For $J\ge235$ use $t=22$, and in either case define
$$
 d_t=\frac{\log(1-tb)+tb}{\rho^3},\qquad
 d\sigma_t(q)=e^{M d_t+J\rho t}\,d\sigma(q).
$$
For each fixed $t$ this measure on all energies has mass $R(T(1-tb))\le1$. To obtain the corresponding integral per unit $d\sigma_t$ replace $A,B$ by $A_t=A-d_t$, $B_t=B-\rho t$. The multiplier $e^{-M d_t-J\rho t}$ is at most one on the indicated ranges by the check at $M=M_1$, $J=235$ for $t=22$. We prove an upper bound $.756$ for $t=0$ and $.021$ for $t=22$. Thus one can use $.777$ in total, even if some individual terms have negative sign.

### Quadrature remainder

Use 48-point Gauss–Legendre quadrature on each of 86 consecutive subintervals of $[0,Y]$. Divide $[0,L-32\epsilon]$ into 27 equal parts and $[L+32\epsilon,Y]$ into 47 equal parts. In between, use endpoints $L$ and $L\pm 2^j\epsilon$ for $0\le j\le5$. Each cell has half-length $a\le.03$. Every real point in it has the corresponding $z=\epsilon+iy$ at distance at least $2a$ from $iL$. Indeed at the two innermost intervals this uses the positive real part $\epsilon$, and at every other interval it follows from the imaginary part.

Consider a complex disk of radius $a$ about any such real $y$. One can continue the square root from its center to a neighborhood of the closed disk since both zeros stay outside, even if an initially chosen cut crosses it. On this disk $|z|<4.54$ and $|S(z)|\ge\sqrt{a(L-a)}$. Thus the change of $S$ from its central value is at most $4.54\sqrt{a/(L-a)}<.63$. Also
$$
 |u(z)|\le e^{\sqrt{a/(L-a)}}<1.15
$$
by $u'/u=-1/S$ and $|u|\le1$ at the center. Consequently $|d|<4.6$, $|r+S/L|>.11$, and $|W|<2\cdot10^6$ by the polynomial coefficients and $|w|<.008$.

For $F_\circ=D-pZ$ use $|F_\circ^{(4)}|<70$ within $.008$ of 1, by the same Cauchy bounds as in the local displacement proof, with radius $.77$ for the fifth derivative estimate. Thus
$$
 |F_\circ'(1-w)|\le(\chi+70\cdot.008/6)|w|^2
$$
by the cubic expansion at 1. This gives
$$
 |A'|\le (\chi+70\cdot.008/6)(Y+.03)^2+3+\lambda+k\cdot1.15^2/2<25,\qquad
 |B'|\le p(T+2.85\cdot.008)<1.02
$$
by $|U'|\le3b$ and $|Z''|\le2.85$. At the central real argument of the disk $\Re A\le f_0$ since $\Re D(1-w)=\log\Re Z(1-w)$, $\log x+1-x\le0$, and $\Re h(w)\le0$. Also $0\le\Re B\le\chi\rho Y^2$. Therefore on the whole disk
$$
 \Re(M A_t+J B_t)\le M_1 f_0 +437\chi\rho Y^2+.03(25M_1+437\cdot1.02)<36 .
$$

Write $d_*=48$ for the quadrature degree parameter, and let
$$
 \eta=\frac{2^{2d_*}(d_*!)^4}{(2d_*+1)((2d_*)!)^2}.
$$
The absolute error in integrating the real part before the factor $N$ is at most $2a\eta\cdot 2\cdot10^6 e^{36}$ on each cell. Indeed use Hermite interpolation with double nodes at the Legendre roots. Quadrature integrates the interpolating polynomial exactly. In the remainder the derivative divided by $(2d_*)!$ is at most $a^{-2d_*}2\cdot10^6 e^{36}$ by Cauchy's estimate. The integral of the squared monic polynomial of the nodes equals $2a^{2d_*+1}\eta$ by the leading coefficient and squared norm of the Legendre polynomial. Thus the full loss is at most $NY\eta\cdot2\cdot10^6 e^{36}<.0001$, as checked by [check_edges.py](check_edges.py).

### Directed quadrature and parameter interpolation

The [grid script](check.py) uses 128-bit Arb and Acb arithmetic with 4128 directed nodes and weights. For $D$ it uses
$$
 D(1+v)-\log T=v+\sum_{j=1}^8 c_j
 \left(\frac{v^{2j}}{2j}+\frac{v^{2j+1}}{2j+1}\right)+E(v)
$$
where $c_j$ are the coefficients in $v^{2j}$ of $\pi v/\sin(\pi v)$. This follows by integrating $D'(1+v)=\pi(1+v)/\sin(\pi v)-1/v$. A box of radius $11\cdot.008^{18}/(18\cdot.8^{17}(1-.008/.8))$ in each coordinate suffices for $E$ by $|D'|\le11$ on the disk of radius $.8$. All other functions are computed directly.

With $W_i$ including the quadrature weights and the factor $N$, the quadrature is the real part of $\sum_i W_i e^{M A_{t,i}+J B_{t,i}}$. On a rectangle $[M_0,M_1]\times[J_0,J_1]$ use the absolute second derivative bound
$$
 D_A=\sum_i |W_i|\, |A_{t,i}|^2\sup_{M,J}\exp(M\Re A_{t,i}+J\Re B_{t,i})
$$
in the first variable, and similarly $D_B$ with $|B_{t,i}|^2$ in place of $|A_{t,i}|^2$ for the second. For uniform spacings $\Delta M,\Delta J$, sequential linear interpolation bounds the whole rectangle by the grid maximum plus $(D_A\Delta M^2+D_B\Delta J^2)/8$. This uses the one-variable interpolation error in each variable and positivity of the linear interpolation weights. The code computes all grid values by matrix multiplication, factoring the exponential into the separate $M$ and $J$ parts.

The table reports upper bounds including interpolation, before the quadrature error.

| $J_0$ | $J_1$ | $t$ | $M$ intervals | $J$ intervals | Upper bound |
|---:|---:|---:|---:|---:|---:|
| $-.0281$ | $-.013$ | 0 | 50 | 2 | .75199 |
| $-.013$ | 64 | 0 | 17 | 620 | .71058 |
| 64 | 115 | 0 | 10 | 220 | .47834 |
| 115 | 175 | 0 | 18 | 285 | .59145 |
| 175 | 235 | 0 | 34 | 450 | .54064 |
| 235 | 265 | 22 | 16 | 136 | .01861 |
| 265 | 330 | 22 | 13 | 225 | .01741 |
| 330 | 437 | 22 | 9 | 215 | .01537 |

These bounds with the quadrature remainder prove the two estimates and complete (1), since $.777+.192<.99$.

## Conclusion and replay

The same contradiction and finite weighted inequality as in the [local proof](../notch.md#conclusion) now apply with $q_0=p(1-\gamma b)$. In the density estimate retain the Stirling term, which decreases throughout this interval of $m$. The gain is bounded below by
$$
 \frac{\gamma b+\log(2\pi m_1)/(2m_1)}{2\log 2}>8.867\cdot10^{-9}
$$
by [check_edges.py](check_edges.py). The polynomial was chosen by numerical exploration. The proof uses only the displayed rational coefficients and directed checks.

From the repository root with python-flint installed run

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for f in check_kernel check_edges check
do
  taskset -c 13 venv/bin/python -B sprint/a55/wide/disc/$f.py || exit 1
done
~~~

See [the kernel log](check_kernel.log), [the absolute edge and remainder log](check_edges.log), and [the grid log](check.log).
