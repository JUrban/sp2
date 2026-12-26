# An explicit asymptotic saving and a Gaussian operator bound

This proof builds on [Peng–Wu, *Sphere packing and the Hermite constant*](https://zenodo.org/records/25408059) (PW) and [Tanaka, 2612.05232v1](https://hexagonmath.org/pdf/2612.05232v1). We use PW Propositions 1 and 2 as inputs. We adapt Tanaka's finite packet cancellation and the PW tilted contour argument. The extra step is a reconstruction with the **tilted** phase. It turns a saving of order $\epsilon^2$ in a contour integral into a gap improvement of order $\epsilon$. All constants here are deliberately conservative. There is no explicit threshold dimension in this argument.

Put $n=2m$, allowing half-integral $m$, $T=\pi/2$, $p=1/T$, $\epsilon=10^{-70}$ and $\delta=\epsilon/10$.

**Theorem.** For all sufficiently large $n$, any finite family of points $X_i\in\mathbb R^n$ separated by at least $r>0$, any real weights $u_i$ and every $t>0$ satisfy
$$
 \sum_{i\ne j}u_i u_j e^{-\pi t\|X_i-X_j\|^2}
 \ \le\ \left(\frac{m(p-\delta)}{\pi r^2 t}\right)^m\sum_i u_i^2 .
$$
In particular for the supremal occupied fraction $\Delta_n$ of arbitrary congruent ball packings,
$$
 \liminf_{n\to\infty}\frac{-\log_2\Delta_n}{n}
 \ge \tfrac12\log_2(2\pi/e)+10^{-71}.
$$

## 1. Normalization

Pass to absolute values of the weights and assume $\sum u_i^2=1$ with at least two nonzero weights. Write $q=\pi r^2/m$ and $f(z)$ for the off-diagonal sum in the theorem at complex $z$ with $\Re z>0$. This is a transform $\int e^{-mzx}\,d\mu(x)$ with positive measure supported in $[q,\infty)$. Gaussian inversion as in [the arc estimate](arc.md) gives another positive measure $\nu$ on $[0,\infty)$ with
$$
 G(z)=\int e^{-mzx}\,d\nu(x)=z^{-m}(1+f(1/z)).
$$
The positive supremum $M_0=\sup_{t>0}t^m f(t)$ is finite by separation. Dilating the points by $M_0^{1/(2m)}$ multiplies $q$ by $M_0^{1/m}$ and divides the supremum by $M_0$. Continue with the new notation, so that $\sup_{t>0}R(t)=1$ where $R(t)=t^m f(t)$. It suffices to rule out $q\ge p-\delta$ in this normalization.

Assume otherwise along a sequence $m\to\infty$. Throughout, for $a=\Re z>0$,
$$
 a^m|f(z)|\le R(a)\le e^{-mI_+(qa)},\qquad G(a)\le1+a^{-m},
$$
where $I_+(v)=v-1-\log v$ for $v>1$ and zero otherwise. For $a>1/q$ extract the exponential from $a-1/q$ using the support and use $R(1/q)\le1$.

We use the additional bound, for all large $m$ in our sequence,
$$
 a^m|f(z)|\le e^{-10^{-36}m}
 \quad\text{if}\quad |z-Z(1+iY)|\le10^{-30},\quad10.5\le|Y|\le13,
 \qquad Z(w)=\frac w{1-w}\cot(Tw).
 \tag{1}
$$
This follows by combining [the two-copy packet and interpolation proof](arc.md) with [the dyadic weights proof](../../a04/weighted.md), through the dyadic summation section. Indeed the estimate $M\le e^{10^{-37}m}$ uses only the gap, by PW Proposition 1 applied to *any* unit weights on the dilated points. Use $(200m+30)M$ instead of $2MN$ throughout interpolation, using the energy estimate at the bottom and left edges, then subtract the unit diagonal. The polynomial factor is absorbed by the slack between $10^{-35}$ and $10^{-36}$.

## 2. Analytic setup

The functions from PW §3 are
$$
 D(0)=0,\quad D'(w)=w Z'(w)/Z(w),\qquad P(w)=w/Z(w)=(1-w)\tan(Tw).
$$
They are holomorphic, after filling removable singularities, on $-1<\Re w<2$. The function $Z$ is nonvanishing there. We use $Z(1-w)=1/Z(w)$ and $D(w)-D(1-w)=\log Z(w)$ with logarithm real on the real interval. Also $Z(0)=Z'(0)=p$, $Z(1)=Z'(1)=T$, $D'(0)=0$ and $D''(0)=1$. On the boundary,
$$
 Z(1+iy)=(1+iy)A(y),\quad A(y)=\tanh(Ty)/y,\quad
 \Re D(1+iy)=\log A(y),\quad\Re D(iy)=-\tfrac12\log(1+y^2),
$$
with continuous values at zero. These follow by differentiation or substitution.

We use [explicit strip estimates](../../a12/descent.md), which give on $-.1\le\Re w\le1.1$
$$
 |Z|\le3,\quad |Z'|\le8,\quad |Z''|\le38,\quad |Z'''|\le300,
 \quad |D'|\le7,\quad |D''|\le18,\quad |D'''|\le88.
$$
On $-\epsilon\le s\le1+\epsilon$ and $|y|\le10$, $\Re Z(s+iy)>.005$ by $\Re Z'>0$ on $0\le s\le1$, $\Re Z(iy)=y\coth(Ty)/(1+y^2)\ge p/(1+y^2)$ and the derivative bound. For $|y|\ge10$, throughout that band,
$$
 \Re Z(s+iy)\ge.9/|y|,\quad |Z'(s+iy)|\le2/y^2,\quad |Z''(s+iy)|\le3/|y|^3 .
$$
Indeed on the disk of radius $.4$ about this point the difference of $Z(w)$ from $i\operatorname{sgn}(y)(1+1/(w-1))$ is at most $20 e^{-\pi |y|}$ by the exponential expression for the cotangent. Apply Cauchy's estimates there. These bounds, the boundary moduli and the factor $W(w)=e^{w^2}$ justify the horizontal closures below. For fixed $m$ the absolute values apart from $W$ grow at most polynomially in $|y|$ in the relevant strips, using §1, the bounds on $D'$ and the bounded tilt.

Take the function $\psi$ of [the rational tilt lemma](tilt.md) and put
$$
 D_\epsilon=D+\epsilon\psi,\quad F_x=D_\epsilon-xZ,\quad
 H(w)=W(w)e^{m(D(1-w)+\epsilon\psi(w))}f(Z(1-w)).
$$
The crossing identity implies
$$
 H(w)=W(w)e^{mD_\epsilon(w)}G(Z(w))
      - W(w)e^{m(D(1-w)+\epsilon\psi(w))}.
 \tag{2}
$$

## 3. The left edge

For $0\le h\le\epsilon$ put $a_h=\Re Z(1+h-iy)$ and $J_h=\Re D(1+h-iy)-\log a_h$. Here $J_0=\partial_h J_0=0$ since $P(1-iy)=1/A(y)$ and $D'=P Z'$. We have
$$
 J_\epsilon\le10^7\epsilon^2,\qquad
 J_\epsilon\le.5001\epsilon^2\quad (|y|\le10^{-14}).
$$
Indeed $|\partial_h^2 J_h|\le 18+|Z''|/a_h+|Z'|^2/a_h^2<10^7$ by §2. At $y=0$ we have $J_h=D(-h)$, giving second derivative 1 at the origin. On the small rectangle $a_h\ge1$ and both first partial derivatives of $\partial_h^2 J_h$ have magnitude at most $88+300+3\cdot38\cdot8+2\cdot8^3<3000$. This gives the second bound by integration.

We claim
$$
 |H(-\epsilon+iy)|\le |W(-\epsilon+iy)|e^{-.51m\epsilon^2}.
 \tag{3}
$$
After removing $W$, the log modulus divided by $m$ is at most
$$
 J_\epsilon+\epsilon\Re\psi(-\epsilon+iy)-I_+(q a_\epsilon).
$$
On the arc $10.5\le|y|\le13$, replace $I_+$ by $10^{-36}$ using (1) and $|Z'|\le8$. This dominates $10^7\epsilon^2+10^{20}\epsilon$. Off the arc with $|y|\ge10^{-14}$ the tilt contributes at most $-.15\cdot10^{-28}\epsilon+10^{28}\epsilon^2$ by its derivative bound, which suffices.

Finally for $|y|\le10^{-14}$ the tilt contributes at most $-.15\epsilon y^2-.999\epsilon^2$, since $\psi'(0)=1$ and $|\psi''|\le10^{10}$ nearby. If $y^2\ge.1\epsilon$ this suffices. Otherwise
$$
 p a_\epsilon\ge1+\epsilon-(T^2/3)y^2-100\epsilon^{3/2}\ge 1+.91\epsilon
$$
by $Z''(1)=2T^3/3$ and Taylor's formula with the third derivative bound. Hence $qa_\epsilon\ge1+.7\epsilon$, and $I_+(qa_\epsilon)\ge.2\epsilon^2$ by integrating $v/(1+v)$ over $[0,.7\epsilon]$. This proves (3).

## 4. The right edge and the positive range

Write $s_x\in[0,1]$ for the solution of $P(s_x)=x$ when $0\le x\le p$, and $B(x)=x Z(s_x)-D(s_x)$. We use the dual envelope PW Proposition 2,
$$
 \int_{[0,p]}e^{-mB(x)}d\nu(x)+\int_{[p,1]}(ex)^{-m}d\nu(x)\le e^{o(m)}.
$$
For $0\le v\le1$,
$$
 v^2/3\le p-P(1-v)\le v^2.
 \tag{4}
$$
In fact with $t=Tv$ the gap is $p\int_0^t z\sin z\,dz/\sin t$, so use $2z/\pi\le\sin z\le z$. The same expression or differentiation gives strict increase of $P$ on $[0,1]$. Thus for $x_*=p-\epsilon^{3/4}$ and $x_*\le x\le p$,
$$
 B(x)-1-\log x=\int_x^p\frac{1-s_t}{t}\,dt\le 10\epsilon^{9/8}
$$
by $B'(x)=Z(s_x)=s_x/x$ in the interior and $B(p)=1+\log p$.

On $w=1+iy$ the subtracted term in (2) has modulus at most $|W|e^{-m\epsilon/T}$. In the first term the absolute integrand without $W$ is $e^{-m\epsilon/T} A(y)^m e^{-mA(y)x}$. For $x>0$, $b^me^{-mbx}\le(ex)^{-m}$ for any $b>0$. Also
$$
 b^m\int_{[1,\infty)}e^{-mbx}d\nu(x)\le 2
$$
by $G(b)\le1+b^{-m}$ for $b\le1$ and comparison with $G(1)$ for $b>1$. It follows that the contribution with $x>x_*$ is bounded absolutely by $|W| e^{-m\epsilon/2}$ for large $m$. All integrations on this line are absolutely convergent by the same estimates and finiteness of $\nu$ on compact sets.

Consider now
$$
 K(x)=\frac1{2\pi i}\int_{\Re w=1} W(w)e^{m F_x(w)}dw\qquad (0\le x\le x_*),
$$
with all vertical lines oriented upward. Integration of (2) and shifting the left side to $\Re w=-\epsilon$ uses (3) and gives
$$
 \left|\int_{[0,x_*]} K(x)\,d\nu(x)\right|
 \le O(1)e^{-.51m\epsilon^2}.
 \tag{5}
$$

For each $0\le x\le x_*$ we claim a unique $s=s(x)$ on $[-2\epsilon,1-\frac12\epsilon^{3/8}]$ with
$$
 x=P_\epsilon(s):=\frac{D_\epsilon'(s)}{Z'(s)},\quad
 F_x''(s)\ge(1-s)/1000,\quad
 F_x(s)-\Re F_x(s+iy)\ge\frac{1-s}{2000}\min(y^2,1).
 \tag{6}
$$
This is the [quantitative descent lemma](../../a12/descent.md), including strict increase of $P_\epsilon$ there. For coverage, at $-2\epsilon$ the numerator $-2\epsilon+\epsilon+O(10^{11}\epsilon^2)$ is negative by the derivative bounds (the error is at most $10^{11}\epsilon^2$). At the other endpoint $P(s)\ge p-\epsilon^{3/4}/4$ by (4), while $|P_\epsilon(s)-P(s)|\le 200\cdot10^{10}\epsilon$ by the local tilt bound and $Z'(s)\ge1/200$. Hence the range covers $[0,x_*]$.

On moving the integral for $K$ to $\Re w=s(x)$, (6) gives
$$
 K(x)=\frac{W(s)e^{mF_x(s)}}{\sqrt{2\pi m F_x''(s)}}(1+o(1))
$$
uniformly on $[0,x_*]$. Indeed the integral is real by conjugation. After extracting $e^{mF_x(s)}$ the part $|y|\ge1$ is exponentially small. In $|y|\le1$ use $v=\sqrt m\,y$, obtaining a uniform integrable Gaussian bound from (6). The third derivatives are uniformly bounded on the relevant rectangle for this fixed $\epsilon$, so Taylor expansion on each bounded $v$-interval gives the stated leading term uniformly, with a strictly positive coefficient. The Gaussian bound disposes of the tails.

Combining positivity with (5), absorbing the polynomial factor and using the upper bound on the second derivative, we have
$$
 \int_{[0,x_*]} e^{mF_x(s(x))}d\nu(x)\le e^{-.509m\epsilon^2}
 \tag{7}
$$
eventually. We also record
$$
 D_\epsilon(s)\ge-.501\epsilon^2
 \quad (-2\epsilon\le s\le 1-\tfrac12\epsilon^{3/8}).
 \tag{8}
$$
In fact the minimum is attained at $s(0)$ since $P_\epsilon$ is increasing and $Z'>0$. This point belongs to $[-2\epsilon,0]$ since $D_\epsilon'(0)=\epsilon$. On that small interval $D_\epsilon(s)$ differs from $s^2/2+\epsilon s$ by at most $10^{11}\epsilon^3$ by Taylor's theorem.

## 5. Reconstruction on one interval

We use the tilted form of PW §6, developed in [the reconstruction note](../../a04/tilted.md), with a single estimate covering the whole required interval. Take any $u\in[-\epsilon/2,3/4]$. Integrate $H(w)/(w-u)$ on the strip from $-\epsilon$ to $1$, with the right boundary upward and the left downward. By (3) and §4, the left integral, the subtracted constant on the right, and the part of the right integral with $x>x_*$ are each $O_\epsilon(e^{-.51m\epsilon^2})$ in modulus. The horizontal closures vanish as before.

For each $0\le x\le x_*$ on the right, move the integral of $W(w)e^{m F_x(w)}/(w-u)$ to the line $s(x)-1/m$ if $s(x)<u$, and to $s(x)+1/m$ otherwise. Both lines are in the analytic enlargement for large $m$. In this individual shift only $W$, $F_x$ and the pole occur. We cross the pole precisely when $s(x)<u$. The distance to the pole on the new line is at least $1/m$. The bounded horizontal derivative of $F_x$, (6), and Gaussian decay of $W$ give an absolute bound $O(m)e^{mF_x(s(x))}$ on each shifted integral. These integrals depend measurably on $x$. Integrate the resulting identity using (7). By Cauchy's formula,
$$
 H(u)=W(u)\int_{\{0\le x\le x_*:\ s(x)<u\}}e^{mF_x(u)}d\nu(x)
       +O_\epsilon(m)e^{-.509m\epsilon^2}.
$$
By crossing the left side equals $W(u)e^{mD_\epsilon(u)}R(1/Z(u))$. Divide by the common factor. For the residue integral, $Z(u)\ge Z(s(x))$ on its range, so
$$
 -xZ(u)\le F_x(s(x))-D_\epsilon(s(x))\le F_x(s(x))+.501\epsilon^2.
$$
This avoids estimating how close a saddle may come to the pole. Equations (7) and (8) now give, uniformly in $u$,
$$
 R(1/Z(u))\le e^{-.007m\epsilon^2}
$$
eventually.

The interval of $t=1/Z(u)$ runs from $t_2=1/Z(3/4)=1/(3(\sqrt2-1))<1$ to $t_1=1/Z(-\epsilon/2)$. For $t\le t_2$,
$$
 R(t)\le G(1/t_2)=t_2^m+R(t_2)
$$
by monotonicity of $G$. For $t\ge t_1$, $qt\ge1+.3\epsilon$, since $q\ge p-\epsilon/10$ and $Z(-\epsilon/2)\le p(1-\epsilon/2)+5\epsilon^2$ by Taylor's theorem. The bound by $I_+$ from §1 handles this last range. This contradicts the normalized supremum one, proving the operator theorem.

## 6. Density

Apply the theorem with unit entries to growing period boxes of a periodic packing, divide by the number of centers and pass to the limit as in [the arc estimate](arc.md). The per-center off-diagonal sum $f(t)$ satisfies $t^mf(t)\le(m(p-\delta)/(\pi r^2))^m$. As $t\downarrow0$, $t^m f(t)$ tends to the number density $\rho$, by periodization of the Gaussian (or Riemann sums). Multiplying by the volume of a radius-$r/2$ ball gives
$$
 \Delta_n\le \frac{(m(p-\delta)/4)^m}{\Gamma(1+m)} .
$$
The passage from periodic packings to this supremum is at fixed dimension. Count centers in large cubes of side $S$ and repeat each cube with period $S+r$. The resulting number-density bound in every cube differs by the factor $(1+r/S)^n$ from the periodic bound. Cover a ball of radius $L+r/2$ by the cubes meeting it in a grid of mesh $S$. First let $L$ tend to infinity and then $S$ tend to infinity. This also covers the occupied volume inside the radius-$L$ ball since every intersecting packing ball has center within radius $L+r/2$.

Finally Stirling's formula and $-\log(1-\delta/p)\ge\delta/p$ give the claimed exponent since $2p\log 2<1$.
