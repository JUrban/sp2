# Polynomial envelope from $m=10^{12}$

For every real $m\ge 10^{12}$ the [polynomial dual envelope](../a43/polynomial.md) holds with the same bound $m^2$. The new estimates in the saddle and dilation lemmas are below. We use [the independent review](../a52/README.md#polynomial-envelope) for the unchanged parts. See [envelope.py](envelope.py) for the integer interval checks.

## Saddle

In the [uniform saddle proof](../a15/saddle.md) put $\sigma=m^{-1/3}<.00010001$, $\lambda=\max(1-s_x,\sigma)$ and $s=1-\lambda$. As in [a43](../a43/polynomial.md#the-saddle), $19\sigma<.01$ and $2\sigma^2<10^{-5}$ give a drop $.3\lambda\min(y^2,.01^2)$ including all heights. Thus $.3\le a=F''(s)/(2\lambda)\le1.24$. The Gaussian model with cubic phase has the same error estimate,
$$
 \sigma\int_{\mathbb R}(2|u|+u^2+105u^4)e^{-.3u^2}du<.29,
$$
and each tail costs below $.001$ by $r=.01/\sigma>99$ and the estimates there.

Let $\chi=T^2/3$, $T=\pi/2$. For $\lambda\le.0002$ we have
$$
 |F'''(1)+2\chi|\le300\lambda^2,
 \quad |F''(1)|\le38\lambda^2,\qquad
 |F'''(t)-F'''(1)|\le2500(1-t)\quad(s\le t\le1).
$$
Integrating the last inequality before taking the maximum gives
$$
 a\ge\tfrac12(1.64-300\lambda^2-38\lambda-1250\lambda)>.69 .
$$
For the cubic coefficient $c=-F'''(s)/(6\sqrt{m\lambda^3})$ this gives $0\le c<.36$. The linear coefficient $b=\sqrt{m/\lambda}F'(s)$ vanishes unless $m\lambda^3=1$. In that case $p-P(1-\lambda)\le.55\lambda^2$ by the [sine integral](../a14/slit.md#low-real-saddles-and-the-high-tail), so $-.87\le-.55T\le b\le0$. When $\lambda>.0002$ we have $b=0$ and $|c|\le(1.65+2800\lambda)/(6\sqrt{m\lambda^3})<.131$. Hence in either case $bc\le0$ and
$$
 1-\frac{b^2}{4a}-\frac{15c^2}{16a^3}>.35.
$$
The cosine estimate and the error bound now give $K_m(x)\ge.04m^{-1/2}e^{-mB(x)}$ since $(.35\sqrt{\pi/1.24}-.292)/(2\pi)>.04$.

## Sine integral

Improve [the sine bound](../a15/mellin.md#a-sine-integral) on arbitrary subintervals to $-1.31$. For $A\le\pi$ the old bound $-\pi/3$ suffices, including zero linear term. When $A>\pi$ write $\phi(u)=A(3u-u^3)/2$. On $[0,1]$ use
$$
 \frac{du}u=\frac{d\phi}\phi-d\log(1-u^2/3).
$$
By half-wave pairing the first term costs at most $\int_\pi^{2\pi}|\sin v|\,dv/v$. Majorize $1/v$ separately on each side of $3\pi/2$ by its chord on that half. This gives
$$
 \frac{1}{\pi}-\frac{2}{3\pi^2}+\frac{1}{2\pi}+\frac{1}{3\pi^2}
 =\frac{3}{2\pi}-\frac{1}{3\pi^2}.
$$
The second term incurs loss only where $\phi\ge\pi$, requiring $u\ge2\pi/(3A)$. Its cost is at most $\log((3-r^2)/2)$ whenever $0\le r\le2\pi/(3A)$.

For $\pi<A\le2\pi$ use the split at $c$ shown below, with $a=A/\pi\in[l,h]$. Since $h(3c-c^3)/2\le1$, the phase on $[c,\sqrt3]$ lies in $[0,\pi]$. The total cost on $[1,\infty)$ is at most
$$
 \log c+2/(3\sqrt3\pi l).
$$
For $A\ge2\pi$ split at $c=1.3$. Integration against the decreasing weight in $-\phi$ costs at most twice its initial value after this point. Thus $[1,\infty)$ costs at most
$$
 \log c+4/(3\pi l c(c^2-1)).
$$
In both estimates the $\log c$ bound integrates the trivial cost $1$ on $[1,c]$. When $1.8\le a\le2.2$, improve this by subtracting $.34\log(1.05)$. Indeed $2\pi-.66<\phi(u)<3\pi$ for $1\le u\le1.05$, so $\sin\phi(u)\ge-.66$ there. Integrating a pointwise upper bound on the negative part permits this change on arbitrary subintervals.

With $r=2/(3h)$, taking zero for $h=\infty$, the three costs together satisfy the table.

| $l$ | $h$ | $c$ | Total upper bound |
|---:|---:|---:|---:|
| 1 | 1.6 | 1.47 | 1.298 |
| 1.6 | 1.8 | 1.51 | 1.292 |
| 1.8 | 2 | 1.54 | 1.295 |
| 2 | 2.2 | 1.3 | 1.301 |
| 2.2 | 2.5 | 1.3 | 1.303 |
| 2.5 | $\infty$ | 1.3 | 1.301 |

This proves the claimed sine estimate, also for unimodal nonnegative weights of height at most one by superlevel integration.

## Dilation

Use the [dilation proof](../a43/polynomial.md#the-dilation-average) with $L=38$, $Y=2m^{-1/4}\le.002$. The estimate $25/\sqrt m$ for the gamma density replacement still holds by the log-series proof there. The table bounds the losses in $\pi mJ(x)/e$ apart from the sine integral. The algebra of each entry is given in that proof. All upper bounds decrease with $m$.

| Source | Cost bound | Upper bound |
|---|---:|---:|
| Gaussian tail | $\sqrt{\pi/2}e^{-L^2/2}/L$ | $.0001$ |
| Local replacements | $(29L+2.4L^3/3)/\sqrt m+L^2/m$ | $.0451$ |
| Remainder after two integrations by parts | $4.04/L$ | $.107$ |
| Heights from $.1$ on | $6000/\sqrt m+2e^{-mI(1/2)}$ | $.0061$ |
| $[Y,.1]$ | $6(1+2/m)/\sqrt{mY^3}$ | $.0671$ |
| Cubic replacement | $(1+2/m)(Y^2/2+2Y+2mY^5/5)$ | $.0169$ |

In particular $(1-2/\sqrt m)^{-2}<1.01$ in the variation estimate, and
$$
 2T^5/15+7\pi^4/1800+192(T+1)Y^2/(1-4Y^2)<2
$$
in the phase remainder estimate. Subtracting these six losses and $1.31(1+2/m)$ from $\pi/2$ leaves more than $.018$. Hence $mJ(x)>.015$ on $[p,1]$. At the lower cutoff $m|J(x/2)|\le em e^{-(m-1)I(T/2)}<.001$ since $I(T/2)>.02$. This gives the original dilation bound. Both original constants therefore apply, and [the final assembly](../a52/README.md#assembly) uses only $1000\sqrt m(4+500m)+500m<m^2$ at the lower dimension.
