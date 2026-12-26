# A uniform gamma estimate from $m=10^{12}$

For the normalized crossing pair of [the gamma argument](../lead/exponent/gamma.md), every real $m\ge10^{12}$ satisfies
$$
 \int_{[0,p]}e^{-mB(x)}\,d\nu(x)+\int_{[p,1]}(ex)^{-m}\,d\nu(x)
 \le m^2 e^{16m^{1/3}} .
$$
We use that argument with
$$
 \sigma=m^{-1/3},\qquad k=32,\qquad h=2\sigma,\qquad L=k/h=16/\sigma .
$$
The window and reduction through (3) there hold with these parameters, since $h\le.0002$ and $1000\sqrt m(4+40m)+40m<m^2$. Below we prove (2) and (3) with the same constants. [Directed checks](gamma.py) use Arb.

## Dilation

The two replacements in (4) cost at most $.112$ since
$$
 \frac{5mh^3}{2\pi}\int_{\mathbb R}\frac{v^2\,dv}{(1+v^2)^{16}}
 =\frac{40}{60\pi}\int_{\mathbb R}\frac{dv}{(1+v^2)^{15}}
 \le\frac{40}{60\pi}\frac{3\pi}{8\sqrt5}<.112.
$$
Here we integrated by parts and used $(1+v^2)^5\ge1+5v^2$, then the tangent substitution. For the gamma density $g$ of shape $k$, $g(k)\ge.39/\sqrt k$ by Stirling. For $0\le r\le\sqrt k$, concavity bounds $\log(g(k-r)/g(k))$ below by the smaller endpoint value. At $\sqrt k$ it is at least
$$
 1/\sqrt k-\frac{1-1/k}{2(1-1/\sqrt k)}>-.42
$$
by $\log(1-t)\ge-t-t^2/(2(1-t))$. Hence $g(k-r)>.25/\sqrt k$. On $-\sqrt k\le mh(u-1)\le0$ we have $u\ge.99$ and $m(1-u)^2\le8\sigma$. Thus $f_m(u)\ge.99$ by the same log estimate. The modified integral after Fourier inversion contributes at least $.25\cdot.99$. Subtracting $.112$ and the smaller cutoff cost $|mJ(x/2)|\le m e^{1-.02(m-1)}<.001$ leaves more than $.1$, proving (3).

## A uniform local drop

For $s\in[0,1]$, $v=1-s$ and $0<y\le.01$, we have
$$
 \Im P(s+iy)\ge v y,\qquad \Re Z'(s+iy)\ge p-150 y^2>.62.
$$
Indeed, for $t=\pi v$ and $u=\pi y$ the formula in [unperturbed descent](../a12/descent.md#unperturbed-drop) gives
$$
 \Im P(s+iy)=\pi vy\frac{\sinh(u)/u-\sin(t)/t}{\cosh(u)-\cos(t)}
$$
with continuous endpoint conventions. Since $(t(2+\cos t)-3\sin t)'''=t\sin t\ge0$ on $[0,\pi]$ with the first three Taylor coefficients zero, $1-\sin(t)/t\ge(1-\cos t)/3$. Also $\sinh(u)/u-1\ge u^2/6$ and $\cosh u-1\le.51u^2$ by the series. Thus the quotient is at least $1/3.06$. For the other bound use $Z'(s)\ge p$ and Taylor in $y$ with $|Z'''|\le300$.

Take the same saddle as in the gamma argument for $F=D-xZ$, so $0\le x\le P(s)$,
$$
 mF'(s)=\frac{kv}{hd},\qquad d=v+h.
$$
For $y\ge0$ the drop $F(s)-\Re F(s+iy)$ is nondecreasing. In fact its derivative is
$$
 \Im P(s+iy)\Re Z'(s+iy)+(\Re P(s+iy)-x)\Im Z'(s+iy),
$$
with both terms nonnegative by the cited descent proof. It follows that for all real $y$,
$$
 F(s)-\Re F(s+iy)\ge .31 v\min(y^2,.01^2).
$$

## One saddle comparison for the whole interval

Use $M=mv+k/d^2$, $\theta=k/(d^2M)$ and $a=(mF''(s)/M+\theta)/2$ as in the gamma proof. With $r=v/\sigma$,
$$
 M\sigma^2=r+32/(r+2)^2\ge4,\qquad M\le m(1+8\sigma)\le2m.
$$
For $t=Tv$, $P'(s)=t+(t\cot t-1)\cot t\le t$ by continuity at $t=0$ and $t\cot t\le1$. Also
$$
 0\le P(s)-x\le\frac{2kv}{mhd}\le16\sigma v,
 \qquad p-x\le v^2+16\sigma v .
$$
Consequently $F''(s)=P'(s)Z'(s)+(P(s)-x)Z''(s)\le(T^2+38\cdot16\sigma)v$. By the drop and these estimates $.31\le a\le1.27$.

Use the local segment $|y|\le y_0=\min(d,.01)$. Both normalized integrands in the gamma proof are bounded by $e^{-c u^2}$ with $u=\sqrt M y$, $c=.31$, using $\log(1+t)\ge t\log 2$ for $0\le t\le1$. Throughout the segment,
$$
 |F'''(s+iy)|\le J:=1.65+301v+2500(\sqrt2 v+h).
$$
Indeed $F'''(1)=-2T^2/3+(p-x)Z'''(1)$ and the radius $.4$ Cauchy estimate gives
$|F^{(4)}|\le6\cdot7/.4^3+24p\cdot3/.4^4<2500$ throughout the strip. The distance to 1 is at most $\sqrt2 v+h$. Thus
$$
 \frac{mJ}{M^{3/2}}\le\frac{1.65+2500h}{8}
  +(301+2500\sqrt2)\frac{\sigma}{2}<.461
$$
using $mv\le M$ for terms proportional to $v$. The cubic error after Gaussian integration is therefore at most
$$
 \frac{.461/6+1/(3\sqrt k)}{c^2}<1.42.
$$

Each tail costs below $.001$. For the Gaussian, $M y_0^2\ge k$, since either $y_0=d$ or $v\ge.01-h>.009$. Thus the cost is at most $e^{-ck}/(c\sqrt k)$. For the exact integral when $y_0=d$, retain one inverse power in the window and write $q=mv d^2$. The cost is at most
$$
 \pi 2^{-15}\sqrt{k+q}\,e^{-cq}\le\pi 2^{-15}\sqrt k .
$$
For $y_0=.01<d$, one inverse power and the uniform drop give at most
$$
 \pi(1+h)\sqrt{2m}\,e^{-.009 c m\cdot.01^2}.
$$
Hence the normalized integral is at least $\sqrt{\pi/1.27}-1.422>.15$. Restoring the factor $W(s)e^{mF(s)}/(2\pi\sqrt M)$ proves (2), completing the proof.
