# Effective exponential multipliers for the exact base

**Theorem.** Let $n\ge N$, $k$ integral with $g=k/n\in[.060,.078]$. Use the exact base of [a06](../a06/powers.md),
$$
 R=H_k+\sqrt{(1+g)/g}\ H_{k-1},\qquad F=R^2/(t-s),
$$
where $s$ is the largest root of $R$. Write $s_0$ for the largest root of $K_{k-1}$, and $\tau$ for that of $H_k$, so $s_0<s<\tau$. There is an explicit multiplier $Q$ of degree less than $.0045 n$ such that $P=QF$ has nonnegative harmonic coefficients, $[P]_0>0$, $P\le0$ on $[-1,\tau]$, and
$$
 A(n,s_0)\le A(n,\tau)\le P(1)/[P]_0<e^{-cn} K_{k-1}(1)
$$
for each row below. Logs are natural.

| $N$ | $c$ |
|---:|---:|
| $10^9$ | .000032 |
| $2\cdot10^9$ | .000051 |
| $5\cdot10^9$ | .000070 |
| $10^{10}$ | .000081 |
| $2\cdot10^{10}$ | .000090 |
| $10^{11}$ | .000104 |
| $10^{12}$ | .000115 |
| $10^{13}$ | .000120 |
| $10^{15}$ | .000123 |
| $10^{18}$ | .000124 |

For every sequence with $k/n\to\gamma$ in this interval, the limiting lower bound on the log gain divided by $n$ is at least the function $c(\gamma)$ of [sine.md](sine.md). The uniform finite assertions here assume $k/n$ in the closed interval. The limiting assertion extends by the same strict estimates to sequences approaching either endpoint from outside, as detailed below.

The shorter [Jacobi comparison](slide.md) already improves the endpoint from dimension $10^6$ using a different base. The point here is to keep $F$ exactly. We use a quantitative estimate of the largest zero, an $n^{2/3}$ tilt in the low-index integral and a parity comparison that avoids a sign assumption on the mixed product $H_k H_{k-1}$ below the largest zero. The [checks](fixedbase.py) use Arb, with [output](fixedbase.log). For the analytic part run also [the enlarged sine checker](sine.py).

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 taskset -c 9 venv/bin/python -B sprint/a27/fixedbase.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 taskset -c 9 venv/bin/python -B sprint/a27/sine.py
~~~

## 1. An explicit largest-zero gap

Write
$$
 h=n^{-1/3}<.00101,\qquad w=1/n,\qquad
 S(x)=4x(1+x)/(1+2x)^2,\quad S=S(g),\qquad A=\tau^2 .
$$
We will use
$$
 2.4h^2\le S-A\le6h^2,\qquad \tau>.45,\quad S<.253. \tag{1}
$$
The upper bound on the gap follows by testing the symmetric multiplication matrix on the last $L=\lfloor n^{1/3}\rfloor$ of the first $k$ indices with a sine vector as in [sine.md §1](sine.md#1-sine-coefficients-in-a-short-degree-interval). Indeed, for the off-diagonals $b_i$ there, $4b_{k-L-1}^2\ge S(g-L/n)\ge S-3h^2$, hence $A\ge(S-3h^2)(1-\pi^2h^2)$.

For the other direction use a positive trial vector $f((k-i)h)$ on $0\le i<k$, with
$$
 f(t)=t\exp(-a t^2/(1+bt)),\qquad a=2.15,\quad b=.42 .
$$
Here $f(0)=0$ accounts for the missing rightmost edge. For $t=(k-i)h$ the quotient of the matrix image by this vector at $i$ is at most
$$
 b_i(f(t-h)+f(t+h))/f(t),
$$
by monotonicity of $b_i$ and positivity, also at $i=0$. The largest eigenvalue is bounded by the maximum of these quotients by taking the scalar product with its positive eigenvector.

The differential equation $-f''=C f$ has
$$
 C(t)=\frac{2a(2+bt)}{(1+bt)^2}+\frac{2a}{(1+bt)^3}
       -\left(\frac{at(2+bt)}{(1+bt)^2}\right)^2 .
$$
For $t\ge0$, $|C|\le27$ and $|C'|\le70$. Indeed the squared term uses the factor $(a/b)(1-(1+bt)^{-2})$, at most $5.2$ with derivative at most $2a$. The derivative of the sum of the first two terms costs at most $12ab$. Thus for $|r|\le h$ and $t\ge h$,
$$
 C(t+r)f(t+r)/f(t)\ge (1+r/t)(C(t)-.24)
$$
since the logarithm of $f(t)/t$ has derivative bounded by $5.2$ in absolute value and $(70h+27)e^{5.2h}-27<.24$. Integrating against the triangular kernel $h-|r|$ gives
$$
 \frac{f(t-h)+f(t+h)}{2 f(t)}\le 1-\tfrac12 h^2(C(t)-.24).
$$
Also, with $p=S'(g)\min(t,4)-6h$, one has $4b_i^2\le S-h^2p$. Indeed $(i+1)/n=g-h^2 t+h^3$, so the [off-diagonal upper estimate](finite.md#1-parameters) and concavity give this bound by $S'<3$ near $g$ and $((1-2w)(1-4w))^{-1}\le1+8w$.

The checker verifies on $0\le t\le4$ by intervals that $p+S(C(t)-.24)>2.401$, using $h=.00101$ in the adverse direction. Above this interval the same inequality follows already from $C\ge-27$. Since $|p|\le12$ and $|C-.24|\le28$, expansion gives
$$
 (S-h^2p)(1-\tfrac12 h^2(C-.24))^2
 \le S-h^2(p+S(C-.24))+.001h^2 .
$$
This bounds every squared row quotient, proving (1).

## 2. Parameters and signs

Set
$$
 \mu=((k-1)/n)^2/9,\quad M=8\lfloor \mu n/8\rfloor,\quad
 r=\lfloor .056 n^{2/3}\rfloor,\quad
 J=\lceil S M/(2-S)+1.03r\rceil,\quad d=1.10,
$$
$$
 y(x)=x^J\big[(2-x)^M+d^M(1+x^{3M})\big],\qquad x=t^2.
$$
Our multiplier and polynomial are
$$
 Q=(t-s)(t+\tau)(x-A)y(x),\qquad
 P=QF=(t+\tau)(x-A)y(x)R^2 .
$$
The degree of $Q$ is $4+2J+6M<.0045n$. The factor $(t+\tau)^2(t-\tau)$ gives the required sign. In particular $Q\ge0$ on $[-1,s]$. Since $2J/n+w<.005$, for $l/n>.055$ all coefficient signs follow from [sine.md §3](sine.md#3-analytic-comparison-with-unequal-input-degrees). Here are details of the specialization.

For each of $H_k^2,H_{k-1}^2,H_k H_{k-1}$, prove (3) of [window.md](window.md#row-weights-and-the-correction) before applying $B^J$ and multiplication by $t+\tau$. Use the matching parity, including the odd one for the mixed product. Each of the product ratios is exactly the same rational formula as in [sine.md](sine.md) by (21) of [explicit.md](../a06/explicit.md), regardless of parity. For inputs $i,j$ the parameters $g'=(i+j)/(2n)$, $v=(i-j)/(2n)$ obey
$$
 .05999\le g'\le.07803,\quad |v|\le w/2,\quad
 0\le S(g')-A\le6h^2<.00012,\qquad M/n\le (g')^2/9 .
$$
The nonnegative difference uses $S(g')\ge S-3w$ and (1). The checker in [sine.py](sine.py) covers this enlarged interval in **scalar** and **local**. The domain in $(2g'-z)/((g')^2/9)$ goes through 176, and the bound on $3\cdot.997^{M/8}$ uses $M/8\ge498$. No other change is needed.

## 3. Moment estimates

Apply the following to either $i=k$ or $i=k-1$, putting $m_j=\int x^j H_i^2\,d\nu/h_i$. For $0\le j\le r$ the [weighted bridge estimate](finite.md#2-a-finite-moment-ratio-from-bridges) gives
$$
 m_{j+1}/m_j\ge S(1-20w)(1-1/(2j+2)). \tag{2}
$$
The proof there applies unchanged since $r/n<.000057$ still keeps every edge above $.059n$. Also $S(i/n)\ge S-3w$, and $3/.2+3+400\cdot.000057<20$. Hence
$$
 m_r\ge S^r/(4\sqrt r)
$$
by $1-1/(2j+2)\ge\sqrt{j/(j+1)}$ for $j\ge1$, the initial factor $1/2$ at $j=0$ and $(1-20w)^r\ge1-20rw$. Write
$$
 x_*=S+64r/n,\quad \Delta=S-A,\quad r\Delta>.1343,
$$
the latter by (1) and $r\ge .05599 n^{2/3}$. Then
$$
 \int_{x>x_*} x^r H_i^2\,d\nu/h_i < .001\, m_r/r. \tag{3}
$$
Indeed, the left side is at most $m_{2r}/x_*^r$. As in [finite.md §3](finite.md#3-low-indices) truncate the matrix at $i+4r$, giving squared norm at most $S+16r/n+8w\le S+16.001 r/n$. Thus the left side divided by $m_r$ is bounded by
$$
 4\sqrt r\left(\frac{(1+16.001r/(.2n))^2}{1+64r/(.253n)}\right)^r
 \le 4\sqrt r\exp(-80r^2/n).
$$
Multiplying by $r$, the bound $4(.056)^{3/2}n\exp(-80(.05599)^2 n^{1/3})$ is below $.001$ at $10^9$ and decreases thereafter.

We will also need cancellation between the two adjacent harmonics after weighting. Write
$$
 u=\sqrt{(1+g)/g},\quad D=H_k^2+u^2 H_{k-1}^2,\quad C=2u H_k H_{k-1},
 \qquad L_j=\int x^j D\,d\nu .
$$
Here $C$ denotes the cross term, distinct from the scalar function in §1. We claim
$$
 \int x^r(|t|D-t C)\,d\nu
 \le\sqrt S\left(\frac1{4r}+40w+500(r/n)^2\right)L_r . \tag{4}
$$
In the orthonormal basis put $Y_i=H_i/\sqrt{h_i}$ and $I_i=\int x^r tY_iY_{i-1}\,d\nu$. Define $v=u\sqrt{h_{k-1}/h_k}$, so
$$
 v^2=\frac{n+k}{n+k-3}\left(1-\frac2{n+2k-2}\right),
 \quad 1-4w\le v,v^2\le1+4w,\quad
 \int x^r t C\,d\nu=2v h_k I_k .
$$
The three-term recurrence gives
$$
 L_{r+1}\le h_k(1+4w)(2b_{k-1} I_k+b_k I_{k+1}+b_{k-2} I_{k-1}) .
$$
To compare these terms, $b_{k-1}I_k$ is the sum of weights of all $2r+1$ step walks from $k-1$ to $k$ followed by a fixed step back down. The other two terms translate each walk up or down one level. The boundary never intervenes.

On $.059n\le i\le.079n$ the increasing function $\log b_i$ is concave, with derivative below $9/n$. Indeed its second derivative is
$$
 -\tfrac12\big((i+1)^{-2}+(n+i-2)^{-2}\big)
   +2(n+2i-2)^{-2}+2(n+2i)^{-2}<0,
$$
and for the first derivative one may drop the negative terms. All translated edges are in this range. Thus each translated walk has relative weight bounded by $e^{\pm d}$ for the corresponding sign, with $d$ the sum of the unshifted log derivatives, $0\le d\le 19r/n$. Their mean is at most $\cosh(19r/n)\le1+200(r/n)^2$, by the increasing Taylor coefficients and $r/n<.000057$. Therefore
$$
 L_{r+1}\le \sqrt S \left(\int x^r t C\,d\nu\right)
 (1+30w+500(r/n)^2)
$$
by $2b_{k-1}\le\sqrt S(1+8w)$ and the bound on $v$. Finally $|t|\le (x+S)/(2\sqrt S)$. Subtracting the lower bound on the cross integral yields
$$
 \int x^r(|t|D-t C)\,d\nu
 \le \frac{S L_r-(1-2(30w+500(r/n)^2))L_{r+1}}{2\sqrt S}.
$$
Applying (2) to $L_{r+1}/L_r$ proves (4). In particular
$$
 (x_*-A)\int x^r(|t|D-t C)\,d\nu < .002\,\tau L_r/r \tag{5}
$$
since $x_*-A\le64r/n+6h^2$, $\sqrt S/\tau<1.2$ and $r^3/n^2\le.056^3$.

## 4. Both parities at low indices

Let $f$ be any of $x^J(2-x)^M,x^J,x^{J+3M}$. Each $f(x)/x^r$ increases through $x_*$ because
$$
 M(x_* /(2-x_*)-S/(2-S))\le .67 M\cdot64r/n<.03r .
$$
For $l\le.055n$, $H_l(\tau)>0$, $H_l(t)\ge H_l(\tau)$ for $\tau\le t\le1$ and $|H_l(t)|\le H_l(\tau)$ for $|t|\le\tau$, by [finite.md §3](finite.md#3-low-indices) and $\tau>.45$. This includes odd degrees by parity and the same energy bound.

On pairing $t$ with $-t$ in the integral of $(t+\tau)R^2H_l(t)$, the average for $t\ge0$ is
$$
 H_l(t)
 \begin{cases}
  \tau D+t C,&l\text{ even},\\
  t D+\tau C,&l\text{ odd}.
 \end{cases}
$$
For $t\le\tau$ its absolute value is bounded by $2\tau D H_l(\tau)$ since $|C|\le D$. For $t\ge\tau$ both harmonics are nonnegative, so the average is nonnegative. It is then at least $H_l(\tau)(2\tau D-t(D-C))$. Indeed the first case in the display is smaller than or equal to the second because $(t-\tau)(D-C)\ge0$, and $\tau D+t C\ge2\tau D-t(D-C)$.

Consequently, writing $P_f=(t+\tau)(x-A)f(x)R^2$,
$$
 \int P_f H_l\,d\nu
 \ge H_l(\tau)\frac{f(A)}{A^r}
 \int x^r\big[2\tau((x-A)-\mathbf1_{\{x>x_*\}})D
 -(x_*-A)(|t|D-tC)\big]\,d\nu .
$$
Indeed below $A$ the bound in absolute value applies. From $A$ through $x_*$ use monotonicity of $f(x)/x^r$ on the nonnegative paired integrand before using its lower bound. Above $x_*$ drop the nonnegative paired integrand. The extra loss involving $|t|D-t C$ is nonnegative everywhere. By (2), (3) and (5) the last integral divided by $\tau L_r/r$ is at least
$$
 2\big[r\Delta-S(20rw+1/2)-.001\big]-.002>.01 .
$$
Since $L_r\ge h_k S^r/(4\sqrt r)$ this gives all low signs and
$$
 [P]_0\ge \frac{.01\,\tau h_k}{4r^{3/2}} A^J(2-A)^M . \tag{6}
$$

## 5. Final comparison

Since $R(1)\le6h_k$, $P(1)\le216d^M h_k^2$ and $h_k/K_{k-1}(1)<20$, (6) gives
$$
 \frac{P(1)}{[P]_0 K_{k-1}(1)}
 \le 10^8 n^{3/2}\exp\left(
 -M\left[\frac S{2-S}\log A+\log((2-A)/d)\right]-1.03r\log A
 \right).
$$
For the table the checker verifies
$$
 \left(\frac{(g-1/N)^2}9-\frac8N\right)
 \left[\frac S{2-S}\log(S-.00012)+\log((2-S)/d)\right]
 +1.03\cdot.056 N^{-1/3}\log(S-.00012)
 -\frac{\log(10^8 N^{3/2})}N>c.
$$
All costs decrease for $n\ge N$. The limiting assertion follows before replacing $A$ by its lower bound, since $A-S\to0$. For a sequence approaching an endpoint from outside, the constant inequalities used for the root and moments are strict on a finite interval cover, hence persist in a neighborhood. The analytic checker already covers a larger degree interval. In the low comparison $S<.253$ and $\tau>.45$ also persist. This proves the claimed limiting extension.

## 6. Optional nonnegative multiplier on the whole real axis

For the original threshold $s$ instead of $\tau$ one can take
$$
 Q_+(t)=(t^2-s^2)^2 y(t^2),\qquad P_+=Q_+F=(t+s)(t^2-s^2)y(t^2)R^2.
$$
This has the same degree bound. It is $Q_+$ that is nonnegative everywhere, while $P_+$ has the sign required through $s$. Both the table of gains and the limiting result continue to hold for $P_+$ at this threshold, hence also for the comparison at $s_0$.

First, $\tau-s\le 2w$. Indeed $H_{k-1}/H_k$ has only positive residues by interlacing. At $\tau$ the residue is $(1-\tau^2)/C_k$ where
$$
 C_k=(k+n-3)(\lambda+k)/(\lambda+k-1)>n,\qquad \lambda=(n-2)/2,
$$
by the [lowering identity](law.md#3-lower-mass-on-small-intervals). At $s$ only this top pole gives a negative contribution. As the ratio there is $-1/u$, the preceding argument alone gives $\tau-s\le u(1-\tau^2)/C_k<5w$.

There is a stronger bound on the positive part of the partial fraction sum. Let $x_i$ be the other roots of $H_k$. The contribution from them at $s$ is at least that at $\tau$, namely
$$
 \sum_{x_i<\tau}\frac{1-x_i^2}{C_k(\tau-x_i)}
 =\frac{(n-1)\tau/2+(k-2)\tau}{C_k}.
$$
Indeed the Gegenbauer equation at $\tau$ gives $\sum_{x_i<\tau}1/(\tau-x_i)=(n-1)\tau/(2(1-\tau^2))$, and the roots sum to zero. Consequently
$$
 \tau-s\le\frac{1-\tau^2}{C_k/u+((n-1)/2+k-2)\tau}<2w,
$$
since $u<4.21$, $\tau>.45$ and $1-\tau^2<.8$.

Use this last bound, with $A=s^2$ in §§2–5. Then $2.4h^2\le S-A\le7h^2$, so all upper degree and perturbation estimates still apply. The checker allows $7h^2$ in (5) as well. In §4 the paired bracket on $s\le t\le\tau$ can now be negative. Both parities still give at least $2sD-t(D-C)$ before multiplication by $H_l(t)$. Moreover the bracket is at least $-(t-s)D\ge-2wD$. On this interval
$$
 1\le \frac{H_l(t) f(x)/x^r}{H_l(s)f(A)/A^r}\le e^8 .
$$
For the upper bound integrate the logarithmic derivative, bounded above by $.055n/.015+2(J+3M)/.45<4n$ since $s>.45$ and the largest root of $H_l$ is below $.435$ for $l>0$. Thus the extra possible loss in the lower bound inside the last integral in §4 is at most $8e^8 w^2 L_r$, using $x-A\le4w$. Dividing by $s L_r/r$, this is less than $.00001$. The corresponding lower bound before this loss is greater than $.01001$. This preserves (6) with $s$ in place of $\tau$, and the proof is complete.
