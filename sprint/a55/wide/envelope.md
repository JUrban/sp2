# Dual envelope from $m=2\cdot10^9$

Under the crossing hypotheses and notation of [a15](../../a15/README.md), for real $m\ge 2\cdot10^9$,
$$
 \int_{[0,p]}e^{-mB(x)}\,d\nu(x)
 +\int_{[p,1]}(ex)^{-m}\,d\nu(x)\le m^2.
$$
Here are all changes to the earlier [a52](../../a52/lower/envelope.md) and [a43](../../a43/polynomial.md) proofs. [envelope.py](envelope.py) checks the scalar inequalities and the sine grid.

## Saddle

Now $\sigma=m^{-1/3}<.000794$. Use the saddle notation of a52. The drop is at least $.29\lambda\min(y^2,.01^2)$ since $.31-19\sigma>.29$ and $2\sigma^2<10^{-5}$. Hence
$$
 .29\le a=F''(s)/(2\lambda)\le(T^2+38\sigma)/2<1.25 .
$$
For $\lambda\le.02$ use $|Z''|<3.5$ on the disk of radius $.05$ centered at 1 from [a52's displaced calculation](../../a52/lower/README.md#enlarging-the-displaced-edge). Thus $\Re Z'(s+iy)\ge T-3.5\lambda-150y^2$ through height $.01$, giving the improved drop $.65\lambda y^2$ and $a\ge.65$. On the real segment $[s,1]$ in this case
$$
 |F^{(4)}|\le 7\pi^4/60+16pT^5/5+
 \lambda(24\cdot11/.77^4+120\cdot12p/.77^5)<150
$$
by the same radius $.8$ estimates. The bound is below $100$ if $\lambda\le.002$.

For $\lambda\le.002$ use $|F''(1)|\le38\lambda^2$ and $|F'''(t)+2\chi|\le100\lambda+300\lambda^2$ on the segment. This gives $a>.68,\ 0\le c<.31,\ -.87<b\le0$ by the same coefficient calculation. Otherwise $b=0$, with
$$
 |c|\le\begin{cases}
 (1.65+150\lambda+300\lambda^2)/(6\sqrt{m\lambda^3})<.083
 &.002<\lambda\le.02,\\
 (1.65+2800\lambda)/(6\sqrt{m\lambda^3})<.077&.02<\lambda.
 \end{cases}
$$
Both quotients decrease on the indicated ranges. Hence $1-b^2/(4a)-15c^2/(16a^3)>.43$ everywhere.

For $\lambda\le.02$ put $g=.65$ and use $h,mh^4\le\sigma$. Otherwise use $g=.29$, $h\le(.02m)^{-1/2}$ and $mh^4\le1/(.02^2m)$. The integrated quartic and window errors obey
$$
 2h/g+\sqrt{\pi/g}(h^2/(2g)+315mh^4/(4g^2))<.34.
$$
Here the remainder uses the complex derivative bound $2500$ as before. Both tails still cost below $.001$ by $r=.01/\sigma$. Since $.43\sqrt{\pi/1.25}-.342>2\pi\cdot.05$, the saddle lower bound holds with coefficient $.05$.

## Sine integral

Improve [a15's arbitrary interval bound](../../a15/mellin.md#a-sine-integral) to $-1.11$. Use the $-\pi/3$ bound for zero linear coefficient or $A\le\pi$. Put $a=A/\pi$, $z=a(3u-u^3)/2$. For $a\ge12$ split as in a52 at $c=1.12$. The total loss is below $1.11$ by
$$
 C+\log(3/2)+\log c+4/(36\pi c(c^2-1)),\qquad
 C=3/(2\pi)-1/(3\pi^2).
$$
For $1\le a\le2$ use the full negative part on $[0,\sqrt3]$ against $du/u$. On $2\le a\le12$ use the preceding cost $C$ for $dz/z$ below $u=1$, then bound the remaining integral on $[0,\sqrt3]$ by its negative part with weight $2u/(3-u^2)$ below one and $1/u$ above. In either case add $.123/a$ for the tail. The full negative part improves the first branch because the phase need not reach the end of the first negative half-wave.

Use the same phase grid as in a52 with $N=200,M=100$. For a phase interval $[l,h]/(2D)$, $D=2MN^3$, bound the negative part of $\sin(\pi z)$ by $(1-r^2/D^2)_+$ where $r$ is the distance from $[l,h]$ to $(4\mathbb Z-1)D$. This follows from the sine chord. The two nearest candidates are the last such center at or below $l$ and its successor. At $j/N$ the width times the maximum weight for the preceding cell is $2j/(3N^2-j^2)$ for the increasing weight and $1/(j-1)$ for the decreasing one. In the first branch the initial cell has identically zero negative part. Rounding each term upwards to units $10^{-15}$ gives total bounds $1.101763$ and $1.036088$, respectively. As the proof applies on any subinterval, superlevel integration covers nonnegative unimodal weights of height at most one.

## Dilation

Take $L=16$, $Y=2m^{-1/4}<.01$ in a43. The density replacement and small-height bounds persist. At the two extrema of $F'$ from [the dilation argument](../../a15/mellin.md#remaining-heights) one has $.999/\sqrt m\le |h-1|\le2/\sqrt m$. Hence $mI(h)\ge.999^2/(2(1+2/\sqrt m))>.49$ by integration of $I'$. The variation of $F'$ is at most $4e^{-.49}\sqrt m/(1-2/\sqrt m)^2<2.52\sqrt m$.

On $[.1,2]$, $1/(H(1-d))\le80$. Use $H\ge1-.3^2$ through $.3$ and $H\ge1/4$ thereafter with $1-d\ge\pi^2 y^2/(6+\pi^2 y^2)$. This gives the cost $240/\sqrt m$ on this range. On $[Y,.1]$ the phase obeys
$$
 \theta''=H'd+(H-1)d'\le-(.99\cdot1.6\cdot.98-.04)y<-1.5 y
$$
using the original bounds there. With splitting threshold $\sqrt{1.5mY}$ the unweighted integral on any subinterval thus costs at most $6/\sqrt{1.5mY}<5/\sqrt{mY}$ by the same three parts. The coefficient $2$ for the small-height fifth-order error still holds at this $Y$.

In the original order, the six costs are bounded above by
$$
 .0001,\quad .083647,\quad .1575,\quad .005367,\quad .121562,\quad .079488.
$$
All decrease with $m$ or stay constant. Thus
$$
 mJ(x)\ge(e/\pi)(\pi/2-.448-1.11(1+2/m))>.01
$$
on $p\le x\le1$. The upper bound $m|J(x/2)|<.001$ persists. The [envelope assembly](../../a52/README.md#assembly) therefore uses $H\le4m\log(2)/.009<309m$ and the estimate $20\sqrt m(4+309m)+309m<m^2$.

Run from the root with

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 13 venv/bin/python -B sprint/a55/wide/envelope.py
~~~
