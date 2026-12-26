# Dual envelope for $m\ge 5\cdot10^{10}$

For every normalized positive crossing pair of [a15](../../a15/README.md), at every real $m\ge 5\cdot10^{10}$,
$$
 \int_{[0,p]}e^{-mB(x)}d\nu(x)+\int_{[p,1]}(ex)^{-m}d\nu(x)\le m^2.
$$
I use [the a43 saddle and dilation proof](../../a43/polynomial.md) and [the sharper chord from a55](../../a55/envelope.md#sine-integral). [envelope.py](envelope.py) and [sine.py](sine.py) check all changes by integer intervals.

## Localizing the saddle estimate

Use the notation of [a15/saddle](../../a15/saddle.md). Then $\sigma=m^{-1/3}<.000272$. The estimates $19\sigma<.01$ and $2\sigma^2<10^{-5}$ preserve the drop $.3\lambda\min(y^2,.01^2)$ and $.3\le a\le1.24$ as before.

If $\lambda\le.001$ then $\Re Z'(s+iy)\ge T-38\lambda-150y^2$ by the second and third derivatives. With $\Im P\ge\lambda y$ from [the local drop](../../a43/gamma.md#a-uniform-local-drop) the perturbed drop is at least $.7\lambda y^2$ up to absolute height $.01$. Also throughout $[s,1]$ one has $|F^{(4)}|\le100$. Indeed
$$
 D^{(4)}(1)=7\pi^4/60,\quad Z^{(4)}(1)=16T^5/5,\qquad
 |F^{(5)}|\le24\cdot7/.4^4+120\cdot3p/.4^5<29000
$$
by expanding the sine and tangent at the endpoint and using Cauchy's bounds. Thus $|F'''(t)+2\chi|\le100\lambda+300\lambda^2$ there, and $|F''(1)|\le38\lambda^2$. It follows that $a>.75$, $0\le c<.30$, $-.87<b\le0$ by $p-P(s)\le.55\lambda^2$ and $Z'(s)\le T$. For $\lambda>.001$, $b=0$ and $|c|\le(1.65+2800\lambda)/(6\sqrt{m\lambda^3})<.106$. Thus in either case the cosine factor $1-b^2/(4a)-15c^2/(16a^3)$ exceeds $.54$.

Set $g=.7$ in the first case and $.3$ in the second. In the Gaussian comparison the quartic and window errors after integration are bounded by
$$
 2h/g+\sqrt{\pi/g}\big(h^2/(2g)+315mh^4/(4g^2)\big)<.10
$$
since $h,mh^4\le\sigma$ and for the second case $h\le(.001m)^{-1/2}$, $mh^4\le10^6/m$. Here the vertical fourth derivative still uses the global bound $2500$. Both tails cost less than $.001$ each by $r=.01/\sigma$ as in a43. Hence
$K_m(x)\ge.1 m^{-1/2} e^{-mB(x)}$ on $[0,p]$ by $(.54\sqrt{\pi/1.24}-.102)/(2\pi)>.1$.

## Arbitrary cubic sine intervals

I claim a lower bound $-1.16$ in [a15/mellin (2)](../../a15/mellin.md#a-sine-integral). For zero linear coefficient or $A\le\pi$ use $-\pi/3$. Otherwise write $a=A/\pi>1$ and $z=a(3u-u^3)/2$. On $[0,1]$ use the same differential splitting. By half-wave pairing and the two chords in a55, the loss from $dz/z$ is bounded by
$$
 C=3/(2\pi)-1/(3\pi^2).
$$
For $a\ge8$ the remaining part on $[0,1]$ costs at most $\log(3/2)$ and $[1,c]$ at most $\log c$ for $c=1.15$. After $c$, the weight in $-\pi z$ is decreasing so the further cost is at most twice its initial height $4/(24\pi c(c^2-1))$. All costs together are below $1.14$.

For $1\le a\le8$ an upper bound on the loss apart from $C$ is
$$
 \int_0^{\sqrt3} w(u)\max(0,-\sin(\pi z))\,du + .123/a,
 \qquad w(u)=\begin{cases}2u/(3-u^2)&u\le1,\\1/u&u\ge1.\end{cases}
$$
This takes the negative part everywhere for the remaining measure. The last term bounds the tail by $2/(3\sqrt3\pi a)$ as in a15. Thus it applies on every subinterval. Write $d$ for the distance of $z$ to $3/2+2\mathbb Z$. The negative part is at most $\max(0,1-4d^2)$ because $\cos(\pi d)=1-2\sin^2(\pi d/2)$ and the sine chord gives $\sin(\pi d/2)\ge\sqrt2\,d$ on $0\le d\le1/2$.

[sine.py](sine.py) bounds this integral by upper sums with widths $1/100$ in $a$ and $1/200$ in $u$. Put $M=100,N=200$. The integer phase endpoints before multiplying by the $a$ index are $3jN^2-j^3$ for $u=j/N$, using zero at the final truncated endpoint. The polynomial is monotone on each mesh cell since 1 is a mesh vertex. Multiplying the ordered nonnegative endpoints by $i,i+1$ for $a\in[i/M,(i+1)/M]$ gives a phase range with denominator $D=2MN^3$. For that range $[l,h]/D$, let $r=(3D-2l)\bmod 4D$. The least $2Dd$ is $\min(4D-r,\max(0,r-2(h-l)))$. The code weights the resulting upper bound by the width times the larger endpoint of $w$, rounded up to units $10^{-12}$. The largest sum including the tail is at most $.714243435466$. Adding $C$ gives a loss below $1.16$. The same lower bound applies with a unimodal nonnegative weight bounded by 1 by integrating its interval superlevel sets.

## Dilation

Take $L=24$, $Y=2m^{-1/4}<.005$ in [a43](../../a43/polynomial.md#the-dilation-average). All the estimates on the gamma density and its two integrations by parts hold as there. In particular $(1-2/\sqrt m)^{-2}<1.01$ and the coefficient bound $2T^5/15+7\pi^4/1800+192(T+1)Y^2/(1-4Y^2)<2$ remains valid. In the order of [a55's table](../../a55/envelope.md#dilation), the six upper costs at this endpoint are
$$
 .0001,\quad .052571,\quad .168334,\quad .026833,\quad .097552,\quad .035537 .
$$
Each cost decreases with $m$ or is constant. Thus $mJ(x)\ge(e/\pi)(\pi/2-.382-1.16(1+2/m))>.024$ for $p\le x\le1$. Also $m|J(x/2)|<.001$ as before. [The envelope assembly](../README.md#assembly) therefore gives $H\le4m\log(2)/.023<121m$ and the claimed upper bound by $10\sqrt m(4+121m)+121m<m^2$.
