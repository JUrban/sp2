# A smaller gamma loss and a sharper finite conversion

The following changes to [the gamma proof](../lead/exponent/gamma.md) and [the localized contour proof](../lead/exponent/finite.md) of `6eaec9f` allow both to run together from $m=10^{24}$. They remove the need for the polynomial envelope in the finite conversion. The numerical claims are checked by [a directed script](check.py).

## Gamma estimate from the same dimension

For real $m\ge10^{24}$ the left side of gamma (1) is at most
$$
 m^2 e^{32m^{1/3}}.
$$
Keep that proof with $k=64$, $h=2m^{-1/3}$ and $L=k/h$. The following details replace the affected estimates.

In the dilation average $mh^3=8$. The joint cost of the two replacements in gamma (4) is less than $.07$, since
$$
 \int_{\mathbb R}\frac{v^2\,dv}{(1+v^2)^{32}}
 =\frac1{62}\int_{\mathbb R}\frac{dv}{(1+v^2)^{31}}
 \le\frac\pi{62\sqrt{31}}
$$
by $(1+v^2)^{31}\ge1+31v^2$. The lower bound $.18$ from Fourier inversion persists. Indeed $m(1-u)^2\le k/(mh^2)=kh/8$ on the half-interval, and the log ratio of gamma densities is now at least $-1/(2(1-1/8))>-.58$, with $.39e^{-.58}>.2$. The smaller cutoff still costs less than $.01$, leaving $.1$ as required.

In the saddle proof use $v_0=6\cdot10^{-5}$ in place of $10^{-5}$ both for the split and for the large-$v$ local segment. For $v\le v_0$ keep the local segment $|y|\le d=v+h$. Throughout it $|s+iy-1|<.000085$, so
$$
 |F'''|\le 2T^2/3+300v_0(v_0+2kh)+4000\cdot.000085<2,
$$
using $1/(mhd)\le h$. This preserves the upper bound $1.1$ on $a$. Also the local drop is at least $.3v y^2$, since $\Re Z'(s+iy)\ge T-38(v+|y|)>1.5$ in the derivative estimate. Thus both integrands here are bounded by $e^{-u^2/4}$, using $\log(1+t)\ge t/2$ for the window. With $r=m^{1/3}v$,
$$
 M m^{-2/3}=r+64/(2+r)^2\ge 3\cdot16^{1/3}-2>5 .
$$
The cubic error in the original comparison, now with $c=1/4$, is at most $16/(3\cdot5^{3/2})+16/(3\sqrt{64})<1.2$. The Gaussian tail starts at $\sqrt M d\ge8$ and costs at most $e^{-16}/2<.001$. The exact tail, writing $q=mv d^2$, costs at most
$$
 \pi 2^{-31}\sqrt{64+q}\,e^{-q/1000}<.001,
$$
by keeping one inverse power in the window and maximizing at $q=436$.

For $v>v_0$ use the original bounds $a\le220$, $J_3=388$, $c\ge.1$. Since $mv^3\ge2.16\cdot10^{11}$ and $\theta\le64/(mv^3)$, the cubic error is less than $.014$. Both tails still cost less than $.001$ each. Indeed $M v_0^2\ge mv_0^3$ for the Gaussian, and the exact tail is at most $2\pi\sqrt{2m}\,e^{-10^{-13}m v_0}$. Hence the normalized integral in the two cases exceeds
$$
 \min\left(\sqrt{\pi/1.1}-1.2,\ \sqrt{\pi/220}-.014\right)-.002>.1.
$$
All remaining reductions apply verbatim, including $M\le2m$ and the endpoint $v=0$.

## Finite operator and density bounds

Use the hypotheses and conclusions of the localized contour proof with the following parameters, conditional on its normalized packet bound on $Y\ge Y_0$. Let
$$
 3.7\le Y_0\le4.0222,\qquad
 .318\le c\le1/\pi-1.025Y_0^2 e^{-\pi Y_0},\qquad
 b=\frac{\pi c}{2\cosh^2(\pi Y_0)},\quad
 \rho=\sqrt b,\quad \tau=mb^2 .
$$
For all $m=n/2\ge10^{24}$ take
$$
 \eta=7.25\rho+\frac{4+\frac12\log\tau}{\tau},\qquad
 q_0=p(1-(1-\eta)b).
$$
Then for a finite set of points $X_i$ in $\mathbb R^n$ at separation $r>0$, any real weights $u_i$ and every $t>0$,
$$
 \sum_{i\ne j}u_i u_j e^{-\pi t\|X_i-X_j\|^2}\le
 \left(\frac{mq_0}{\pi r^2 t}\right)^m\sum_i u_i^2.
$$
For $-\log_2(\Delta_n)/n$ the added term above $\frac12\log_2(2\pi/e)$ is at least $(1-\eta)b/(2\log 2)$. In particular the following are strict lower bounds on that added term in units of $10^{-11}$.

| Packet input | $Y_0$ | $c$ | $n\ge2\cdot10^{24}$ | $n\ge10^{27}$ |
|---|---:|---:|---:|---:|
| [Original finite packet](../a15/slit.md#normalization-and-packets) | 4.0222 | .318 | 1.5005 | 1.52450 |
| [Finite five-point packet](../lead/exponent/five.md) | 3.9541 | .31824 | 2.3238 | 2.3404 |

Here $2.11357\cdot10^{-11}<b<2\cdot10^{-10}$, $4.59\cdot10^{-6}<\rho<1.415\cdot10^{-5}$, $\tau>446$, $60b<\eta<.046$, and $q_0>.6366$. The packet estimates therefore use exactly their original gap and dimension hypotheses. The allowance on $c$ follows from [the bank estimate](../a14/optimal.md#comparing-the-elementary-coefficient).

### Tilt, cutoff and right boundary

Keep the rational window of finite.md. With $z=w+2b$, use the modified tilt and cutoff
$$
 \alpha=\frac{32}{m^{2/3}b},\qquad
 \lambda=3\rho+\alpha,\qquad
 h(w)=U(w)-\lambda b z-5.1b^2\frac{z}{1.7\rho+z},\qquad
 x_*=X(1-.6\rho).
$$
We now use $h$ for the tilt, independently of the gamma parameter. The bounds on the first three derivatives of the rational term are $3\rho b$, $2\cdot5.1 b/1.7^2$, $6\cdot5.1\rho/1.7^3$. All are smaller than in the localized proof. We have $0<\lambda<.0002$ and $|h'(s)|\le1.01b$. The [endpoint proof](../a12/slit.md) of short-height descent and long-height descent works for this $\lambda$ even if $\lambda<8\rho$. Its linear term is constant on verticals in real part, its derivative has the favorable sign for $s\ge1/2$, and elsewhere the same absolute derivative bound suffices. The rational term still has nonincreasing real part with increasing $|y|$. The same observations apply to the local $.1v y^2$ drop of the finite proof. In particular $X$ is increasing, with $s_0=X^{-1}(0)>-1.5b$, and the quoted fixed estimates apply except for the explicit margins treated below.

At the cutoff, $h'<0$, and
$$
 0<p-x_*\le \left(.55\cdot .6^2+\frac{1.01}{T-38\cdot .6\rho}\right)b<.85 b .
$$
The [excess integral](../a12/poisson.md#high-energy-cutoff) on $[x_*,p]$ is therefore at most $4\sqrt3\,(.85b)^{3/2}/3<2b^{3/2}$. The real part of the linear term on the right is at most $-3b^{3/2}-32m^{-2/3}$, canceling the entire exponent of the revised gamma envelope and leaving a margin $b^{3/2}$. On the four banks we retain a margin $1.5b^{3/2}$ from that term alone. The total relative error used for finite (3) is still at most $6m^2e^{-m(b^{3/2}-b^2)}<.01b$.

### Left boundary and real minimum

Use $C=(-.5-\eta+32000b)b^2$. On the left at $|y|\ge1.7\rho$ the rational penalty is at least $2.55b^2$, sufficient since $J_{2b}\le(2+20000b)b^2$ and $\Re U\le0$. At smaller heights $|U'(s+iy)-b|\le2000b(4b^2+1.7^2b)<5800b^2$ on $-2b\le s\le0$, hence $\Re U(-2b+iy)\le-2b^2+11600b^3$. On the corresponding segment about $1+2b$,
$$
 |Z''|\le 2T^3/3+300(2b+1.7\rho)<2.6 .
$$
Consequently the $13y^2$ loss in $q_0 a_d$ becomes $.83y^2$, keeping the horizontal loss $60b^2$. The tangent argument in finite.md gives the same lower bound for $I_+$ with $.87 b y^2$ in place of $14 b y^2$. The rational term contributes a penalty at least $5.1 b y^2/(2\cdot1.7^2)>.87b y^2$ for $y\ne0$. Combining gives $|H/W|\le e^{mC}$ since $20000+11600+62<32000$.

Let $\kappa=6\rho+\alpha<.000237$. For $-2b\le s\le0$, using $|D'''|\le88$ and $|U''|\le40b$,
$$
 F(s)\ge s^2/2+b s-\kappa b(s+2b)-200b^3
 \ge(-.5-\kappa-\kappa^2/2-200b)b^2.
$$
It follows that
$$
 F(s_0)-C\ge(\eta-6.5\rho-\alpha)b^2
$$
because $32200b+\kappa^2/2<.5\rho$. Moreover $F'(-.99b)\ge(.01-\kappa-124b)b>0$, so $s_0<-.99b$. On this negative interval $F''\ge1-(176+1240)b>.99$. Thus the constant in finite (1) can be taken to be **4.1**. Indeed with $r=(s-s_0)/b$ and $s\le0$ the ratio to $e^{-mF(s_0)}$ is at most
$$
 (2.01+r)^2e^{-.495\tau r^2}\le 2.01^2 e^{1/(1.98\tau)}<4.1
$$
by $\log(1+r/2.01)\le r/2.01$. For $s\ge0$, monotonicity of $F$ and the same curvature on $[s_0,0]$ bound the ratio by $4b^{-2} e^{-.495\cdot.99^2\tau}<1$.

### Saddle and reconstruction

For $s\ge0$, put $t=T(1-s)$. Then $P'(s)=t+(t\cot t-1)\cot t\le t$. At a saddle $x=X(s)$,
$$
 F_x''(s)=P'(s)Z'(s)+h''(s)-h'(s)Z''(s)/Z'(s)
 \le T^2 v+1317b\le 2.5 v
$$
since $v\ge.6\rho$. For $s<0$, $0\le x\le X(0)\le2.02b$, so $F_x''(s)\le1+(176+1240+38\cdot2.02)b<2.5v$. This gives $a\le1.25$ in the saddle comparison. The same third derivative estimates $4$ and $400$ apply. The small-$v$ case has $mv^3\ge .6^3\cdot9.6\cdot10^7$, so the total comparison error is less than $.016$ including the tails. For the tails use $mv\ge .6m\rho$ instead of $m\rho$ everywhere. The rational factor still obeys $\ell^2/(s+3b)^2<.002$ using $v\ge.6\rho$ when $s>.5$. Since
$$
 (.97\sqrt{\pi/1.25}-.016)/(2\pi)>.24,
$$
finite (2) holds with **.24**. Thus finite (3) holds with **2.2** in place of $100$, since $.52/.24<2.2$.

In the pole integral set $\delta=.5/\sqrt m<.024b$. The displacement stays inside the strip. The window bound improves to $1.1W(s)e^{-y^2}$ since $e^{2\delta+\delta^2}(1-.024/1.5)^{-2}<1.1$. For $|y|\le .001$ on a displaced short horizontal,
$$
 |F_x''|\le2.5(1+2b)+400(.001+\delta)<3 .
$$
Here the same complex third derivative bound holds throughout the intervening rectangle. The phase loss is at most $200\delta y^2+1.5\delta^2$ and the first term fits in $.01v y^2$ since $v>.24$ when displaced. Also $16\delta<4\cdot10^{-10}\cdot.24$ for the remaining heights. Thus finite (4) holds with **3.1** in place of $300$, since
$$
 \frac{1.1e^{.375}}{2\pi\cdot.5}\sqrt{\pi/.09}<3.02
$$
and the other pieces cost less than $.01$ in these units.

Using $\ell^{-1}\le1.01\sqrt m$, the final coefficient of $\sqrt\tau e^{m(C-F(s_0))}$ is bounded above by
$$
 4.1\left(2.2(3.1+1.01)+1/\sqrt{446}\right)<38 .
$$
To absorb the gamma cost, maximize a cubic in $z=m^{1/3}b$. This gives
$$
 (\alpha-.75\rho)\tau=32z-.75z^3/\rho
 \le\tfrac{64}3\sqrt{32\rho/2.25}<.31 .
$$
Hence $R(1/Z(u))\le38e^{-4+.31}<.95$ on the whole pole interval. The real gap bound beyond that interval uses $\eta>14b$, and $.81^m+.95<1$ on the small-$t$ range. This gives the contradiction and finishes both finite assertions. The two rows of the table follow by monotonicity in $m$.
