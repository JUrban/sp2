# Variable local displacement from dimension $5.4\cdot10^9$

For unrestricted congruent ball packings in $\mathbb R^n$, here are lower bounds on $-\log_2(\Delta_n)/n-\tfrac12\log_2(2\pi/e)$ in units of $10^{-6}$. Each holds from the indicated dimension onward. In the first table use the [ratio 2.034 packet](README.md) through the row at $8\cdot10^{10}$, then the [ratio 2.033 packet](../../../a52/new/README.md) from $10^{11}$. The second table uses only classical code bounds in the packet.

| Minimum $n/10^8$ | $L$ | $\lambda$ | $\gamma$ | Gain |
|---:|---:|---:|---:|---:|
| 54 | 1.5390 | .018 | .0078 | 0.017292 |
| 56 | 1.5263 | .017 | .0248 | 0.054980 |
| 60 | 1.4934 | .016 | .0667 | 0.147869 |
| 80 | 1.3615 | .012 | .2256 | 0.500140 |
| 100 | 1.2665 | .011 | .3292 | 0.729815 |
| 150 | 1.1131 | .0095 | .4808 | 1.065902 |
| 200 | 1.0142 | .0085 | .5684 | 1.260106 |
| 300 | 0.8913 | .008 | .6652 | 1.474705 |
| 400 | 0.8139 | .0075 | .7199 | 1.595972 |
| 500 | 0.7582 | .00725 | .7562 | 1.676447 |
| 800 | 0.6542 | .007 | .8169 | 1.811015 |
| 1000 | 0.6086 | .0067 | .8408 | 1.875395 |
| 2000 | 0.4932 | .0067 | .8931 | 1.992049 |
| 4000 | 0.4045 | .0067 | .9259 | 2.065209 |
| 10000 | 0.3209 | .0067 | .9508 | 2.120748 |
| 20000 | 0.2828 | .0067 | .9603 | 2.141938 |
| 40000 | 0.2689 | .0067 | .9634 | 2.148853 |
| 100000 | 0.2600 | .0067 | .9654 | 2.153314 |
| 200000 | 0.2575 | .0067 | .9659 | 2.154429 |

| Classical minimum $n/10^8$ | $L$ | $\lambda$ | $\gamma$ | Gain |
|---:|---:|---:|---:|---:|
| 90 | 1.5225 | .015 | .0316 | 0.051685 |
| 100 | 1.4718 | .014 | .0950 | 0.155382 |
| 150 | 1.2918 | .010 | .3036 | 0.496568 |
| 200 | 1.1777 | .009 | .4205 | 0.687770 |
| 400 | .9432 | .0075 | .6265 | 1.024704 |
| 1000 | .7049 | .006 | .7895 | 1.291307 |
| 2000 | .5680 | .0058 | .8614 | 1.408907 |
| 4000 | .4603 | .0056 | .9071 | 1.483654 |
| 10000 | .3551 | .0055 | .9425 | 1.541554 |
| 20000 | .3006 | .0055 | .9572 | 1.565597 |

## Parameters

Apply the [local contour proof](../notch.md) with the changes detailed here. The finite weighted Gaussian inequality in that proof holds for $q_0=p(1-\gamma b)$. Use
$$
 b=1.072076\frac{\pi c}{2\cosh^2(\pi Y_0)}
$$
from the following table, according to the packet in use.

| Packet | $Y_0$ | $c$ |
|---|---:|---:|
| 2.034 | 2.13855 | .3124486 |
| 2.033 | 2.13758 | .3124486 |
| Classical | 2.18727 | .3130743 |

The uniform range of the new estimates is
$$
 m\ge2.7\cdot10^9,\quad 2.26742\cdot10^{-6}\le b\le3.2\cdot10^{-6},\quad
 .24<L<1.54,\quad L\sqrt{mb}\ge125,\quad
 0<\lambda\le.019,\quad 0<\gamma<1-\lambda-k .
$$
Use the row checks below for the remaining boundary inequalities. The local bounds for $U$ hold unchanged for the first two packets by their respective [detour](README.md#four-pair-detour) [calculations](../../../a52/new/README.md#detour-at-the-new-slope). Take $\rho=\sqrt b$, $r=1/2$, $\epsilon=.002$ as before. Set the connector height $t_0\rho=.995L\rho$ and horizontal length $a\rho=2L\rho$ so $|w|<3.5\rho$ on this notch. In particular $\epsilon>1.01\rho$ still holds. These changes do not affect analyticity.

The descent (2) and the upper curvature, cutoff and tail estimates persist. In bounding $\rho V''$ on the real axis use $\rho k/L=\rho\chi L/2$. This gives the same $.55$ small-$s$ upper bound on $F_x''/(2v)$ and the same $1.25$ general bound. In (3) retain the dependence on $k$ explicitly,
$$
 F_0\ge -f_0\rho^3,\qquad
 f_0=k\epsilon/2+\rho/(4\cdot.49)<.002 .
$$
The [uniform script](kernel_check.py) checks these substitutions.

## Kernel and reconstruction

In the Taylor comparison the height $.001$ is now $y_*=\min(.001,L\rho/2)$. Keep the real-saddle division at $s=.001$. At the new heights $|S(z)|^2\ge3L^2/4$, $|z/S(z)|\le1$, so $|V'''|\le4k/L^2=2\chi$. Thus the same two branches of $J$ suffice. Use $Y=y_*/\rho\le L/2$ in the window bound, replacing $.88$ by $.866$ and $1.19$ by $1.21$. This gives $U_s=1.8/(L\rho)$ if $s<.5$ and $7$ otherwise, since $1.21(2.01L\rho+2/(r+.866))<1.8$. On the whole real segment $W(s)\ge.05b$. Thus the earlier connector bound holds with $20000$ in place of $1000$. Also $E(s)\le1.001$ with $E(s)\le.001$ on $s\ge.0005$ by the same proof since $2/(bL^2)<.45m$ and $e^{2\epsilon^2/L^2}<1.001$.

In the first term of $T_s$ use $R_0y_*$ in place of $.001R_0$. It is at least $\sqrt v\min(.001\sqrt m,62.5)>1$. In the local Taylor and pole errors use $1.8/(L\rho\sqrt m)\le1.8/125$. The four bounds on the integrated absolute error are $.059,.097,.901,.283$ in the order of the [checked output](kernel_check.log). Use $.96$ as a common upper bound. The original pole errors $.012,.2$ persist. Thus in (8) keep $.365$ for $s\le.001$, and use $.09$ otherwise since $\sqrt{\pi/1.25}-.96>2\pi\cdot.09$. The same three cases give the combined coefficient $2.8$. For the paid boundaries use the pole bound $1/(.995L\rho)$ and $1.001/.995<1.01$.

## Boundary checks

Use (4) and (6) with $f_0$ in place of $.002$, and $a$ in place of 3 including $e^{a^2b}$ in place of $e^{9b}$. In (5) replace the last two error allowances by the following direct bounds, obtained from the same Taylor estimates. With $f=\gamma+2.85pt^2/2$ and $d=|\zeta|$ use
$$
 36\rho^3d^6+4bd^3+\gamma p\cdot2.85\rho d^2/2+
 \frac{\rho}{2(1-bf)}\left(f-\frac{j(1-\gamma b)}{\rho}\right)_+^2 .
$$
Indeed $1-q_0 A\le b f-j\rho(1-\gamma b)$, and the last term is precisely the resulting possible loss when $q_0 A<1$. The first three errors follow directly by dividing the absolute Taylor bounds by $\rho^3$.

Use (7) with the same final $10^{-6}\sqrt{m_0/m}$, now taking rate
$$
 b(\min(.46\lambda,\lambda-3.49\rho)-f_0\rho).
$$
For each row [contour.py](contour.py) checks the log budget at $m_0$ for both choices in the minimum. The script uses 512 equal cells per segment as before. It checks $m_0\rho^3(Q+f_0)<-1/2$ on every cell and $m_0\rho^3(D_*-f_0)>1/2$ on the rays, sufficient for monotonicity after multiplication by $\sqrt m$. In the notation of the local contour proof this gives
$$
 R(1/Z(u_0))\le (1.01/L+2.8\sqrt{mb})B<.99
$$
by checking the first dimension of each row. This proves the claimed finite Gaussian inequality. In the tables we retain the linear density gain $\gamma b/(2\log 2)$, rounded down, as checked by the script. The last column of [contour.log](contour.log) gives the upper bounds before the final comparison to $.99$.

From the repository root with python-flint run

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for f in kernel_check contour
do
  taskset -c 13 venv/bin/python -B sprint/a55/wide/laplace/$f.py || exit 1
done
~~~
