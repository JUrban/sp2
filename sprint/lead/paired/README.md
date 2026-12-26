# A larger exponent gain using poles away from the original slit

**Theorem.** For congruent Euclidean balls in every integer dimension $n\ge 2\cdot10^{15}$ the packing density satisfies
$$
 \boxed{\Delta_n<2^{-0.6044028\,n}.}
$$
This is an unrestricted upper bound. We use the [radial Laplace packet](../../a37/improve/README.md), [two-sided shear](../spectral/packet.md), and [finite crossing theorem](../../a55/crossing.md), modifying the [two-bank tilt](../spectral/README.md). In the following table the second column is added to the reference exponent $\beta=\tfrac12\log_2(2\pi/e)=0.60440054429167\ldots$.

| Minimum dimension | Lower bound on $-\log_2\Delta_n/n-\beta$ |
|---:|---:|
| $2\cdot10^{12}$ | $1.231449\cdot10^{-6}$ |
| $4\cdot10^{12}$ | $1.706170\cdot10^{-6}$ |
| $2\cdot10^{13}$ | $2.130943\cdot10^{-6}$ |
| $2\cdot10^{14}$ | $2.244584\cdot10^{-6}$ |
| $2\cdot10^{15}$ | $2.258318\cdot10^{-6}$ |
| $2\cdot10^{16}$ | $2.259928\cdot10^{-6}$ |
| $2\cdot10^{20}$ | $2.260136\cdot10^{-6}$ |

The response of the crossing theorem depends on the slope at zero of a holomorphic tilt $U$. In the folded variable $a$, the old pole locations were imaginary. Moving the poles horizontally into the region enclosed by each detour gives more freedom to fit the allowed boundary values. We use quartets of poles symmetric about both axes to preserve the real-part signs on the original vertical edges. The optimization is dispensable. The exact rational data and verification are in [cert.py](cert.py) with [output](cert.log). Run with python-flint and assertions enabled.

## Parameters and tilt

Use the notation of the [two-bank proof](../spectral/README.md) with
$$
 Y_0=2.13758,\qquad A=\cosh(\pi Y_0),\qquad c=.3124486,\qquad D_0=2.033.
$$
Thus $412<A<413$. The same midline tests give $C_-(Y_0)>c$ and the packet ratio at the tip greater than $2.03300795$. Take $v=\sin(\pi w)/A$, $R=\sqrt{1-v^2}$, $j=v/(1+R)$, $a=R/v$, $\zeta=1/v$. Let $(B,T,d)$ range over the eighteen positive rational triples in the array **terms**, scaled by $10^{-7}$. Define
$$
 U(w)=\frac{c}{A}\left(j+\sum_{B,T,d}d
 \left(\frac a{a^2-(T+iB)^2}+\frac a{a^2-(T-iB)^2}\right)\right).
$$
Then $U$ is odd near zero and
$$
 b=U'(0)=\frac{\pi c}{2A^2}\left(1+4\sum d\right)
 =1.0938036\frac{\pi c}{2A^2}.
$$

## Slits and costs

Use the same deletion in $a=X\pm iV$ along each slit, replacing the vertices of the detours by the following $(V,X)$ pairs divided by $10000$.
$$
 (0,0),\ (900,656),\ (1700,1220),\ (2200,1555),\ (2600,1811),\
 (3500,2334),\ (4300,1250),\ (4900,575),\ (5500,0).
$$
Thus $X=X(V)$ is linear between consecutive vertices. All terms have $0<B<.55$ and $0<T<X(B)$, putting the poles with positive real part strictly inside the deleted regions. The [folding and topology argument](../../a59/README.md#topology) applies since $X/V<.73$, $|a|<.6$ and the same bounds on $\zeta$ hold there. More explicitly write
$$
 Q=1+X^2-V^2,\quad r=X/V,\quad P=2(1-r^2)-V^2(1+r^2)^2.
$$
On every segment of the new paths the checker verifies
$$
 Q>.69,\quad P>0,\quad .99999P(1+PV^2/2)Q>1.24r,\quad
 XV<.04\pi Q\cdot.99999 .
$$
Use constant $r$ on the first segment. These are precisely the sufficient tests in the earlier proof for $w=1/2-u+iY$ on the upper boundaries to have $|u|<.04$ and $2.4>Y\ge Y_0+.31|u|$. The deleted interiors themselves have $P>0$ by decreasing $X$ at fixed $V>0$. Hence they stay at heights of absolute value at least $Y_0$.

Put $W=1-\bar w$, $z=Z(W)$, $\sigma=|z|$. In [the packet ratio and cost proof](../spectral/README.md#packet-ratio-and-cost) replace the upper bound $t_*$ by $.001213$ and the lower height by $Y_0$. With these replacements the midline ratio derivative still exceeds one. The argument gain in the rational part of $Z$ is at least $.05u^2$ and the absolute change from the other factor at most $.013u^2$. The upper bound for the $u$ derivative of $\log\sigma$ increases to $.208$ and the lower bound is still positive. Thus $.99<\sigma<1.01$ and
$$
 \frac{\Im z}{\Re z}\ge 2.033+.31|u|\ge 2.033+1.48(1-\sigma)_+.
$$
This is the region of the new packet. The earlier curvature estimate gives $|E''|<.009$, and the modulus loss is $|\sigma-1|/|z-i|\le .46|u|$. All these scalar substitutions, including
$.0045+.46^2/(2(1-(.46\cdot.04)^2))<.111$, are in the checker. Consequently
$$
 \tfrac12\log(2(\sigma-\Im z))-\Re D(W)
 \ge c/\cosh(\pi Y)-.111u^2 .
$$

Write $S_\pm=X^2+(V\pm B)^2-T^2$. The two terms in parentheses for one triple have combined real part
$$
 X\sum_{\pm}\frac{S_\pm}{S_\pm^2+4T^2(V\pm B)^2}
$$
by partial fractions. Let $J$ be the sum of the inner expressions over all triples, weighted by $d$. The new detour inequality is
$$
 0<J,\qquad J+14.9 XV^2/Q^2<.99999 .
$$
The code verifies both by directed interval subdivision, checking all denominators strictly positive. Each of the eight initial segments is parametrized by $[0,1]$, with bisection whenever any bound is unresolved. The 5,628 final intervals cover the full segments.

As before $\Re j\le A/\cosh(\pi Y)-X$, and $.111 A/(c(\pi\cdot.99999)^2)<14.9$. Together with $\pi|u|\le XV/(Q\cdot.99999)$, this gives
$$
 \Re U(w)\le c/\cosh(\pi Y)-.111 u^2 .
$$
The extra terms have zero real part on the straight banks. Conjugation supplies the other boundary estimates.

## Control inside the domain

The real part of $U$ is between zero and $c/A$ on the retained strip $0\le\Re w\le1$. Indeed the detour values satisfy both bounds since $J>0$ and $\Re j\ge0$. On the straight banks and vertical edges this holds directly. As $|\Im w|\to\infty$ the folded parameter tends uniformly to the set $\{\pm i\}$, where all rational terms and $j$ have zero real part. Apply the maximum principle to the real part on truncated regions and pass to the limit.

On the extension $-2b\le\Re w<0$ the real part of $a$ is negative wherever finite, by continuation. If $|\Im w|\ge1.5$ then $|\Im a|\ge1$ by the [left-edge estimate](../spectral/README.md#tilt-and-domain). For smaller heights $|a|^2>(412/56)^2-1>49$. Thus all poles of negative real part are avoided as well, and in the real-part formula each $S_\pm$ is positive, since $T<B<.55$ and $B^2+T^2<.345$ and in our data $B+T<1$. In particular $(1-B)^2>T^2$. Therefore $\Re U\le0$ on this extension. At zeros of $v$ all expressions are removable.

For $h=T\pm iB$ the summand $a/(a^2-h^2)$ equals $vR/(1-(1+h^2)v^2)$ with derivative
$$
 \frac{1-(1-h^2)v^2}{R(1-(1+h^2)v^2)^2}.
$$
We have $|1+h^2|<1$ and $|1-h^2|<1.345$ by the rational data. Thus at absolute heights at most $1.5$ the ratio to the derivative at zero is bounded in modulus by $(1+1.345e)/(1-e)^{5/2}$ with $e=(55.67/412)^2$. This works for $j$ as well since $|R|\ge\sqrt{1-e}$ and $|1+R|\ge1+\sqrt{1-e}$. Including the cosine gives $|U'|\le60 b$ up to height $1.5$, and $|U'|\le3b$ up to height $.51$.

For real $v$ with $|v|\le1/A$, the numerator has modulus at most one since $\Re(1-h^2)>1$. The derivative differs from one by less than $.001$ by $v^2<.000006$ and the same formula, so contributes positively in real part. Its modulus is bounded by $(1-v^2)^{-5/2}$, a bound that again works for the normalized derivative of $j$. Multiplying by $|\cos(\pi s)|\le 1-\sin^2(\pi s)/2\le(1-v^2)^3$ gives $|U'(s)|\le b$ with the sign of the cosine. For $1-s\le.0001$ in the unit interval the $j$ term alone ensures $-U'(s)\ge.9b$. For Cauchy estimates on the central disks up to height $1.95$ we have $|v|<.56$, so $|j|\le1$ and the modulus of each rational summand is bounded by $.56\sqrt{1+.56^2}/(1-.56^2)<1$. Thus $|U|<.0012$ there. The larger-height estimates in [the descent proof](../../a41/slit.md) require only $|\Re U|\le.0012$ in the retained strip, as in the [harmonic-bank argument](../../a55/README.md).

## Conclusion

The new paths are increasing then decreasing in $X$, of length at most $.55+2\cdot.2334$ in the $a$ plane. The derivative $|dw/da|<.3$ follows from the same $|a|<.6$ and $Q>.69$. Thus the [finite detour transfer](../../a55/detour.md) is unchanged. In its notation the normalized packet costs at most $60+1<m^2$ after diagonal subtraction, since $2(\sigma-\Im z)<1$. The normalization is applicable since $q_0\ge(2/\pi)(1-b)>.6366$. We have checked all other tilt hypotheses, including $1.36\cdot10^{-6}<b<7\cdot10^{-6}$ and $\tau=mb^2>4.45$ for $m=n/2\ge10^{12}$. Hence with
$$
 \eta=3.65\sqrt b+112b+\frac{3.35+\frac12\log\tau}{\tau}
$$
the finite Gaussian operator estimate of [the crossing theorem](../../a55/crossing.md) holds at $q_0=(2/\pi)(1-(1-\eta)b)$. In particular the density exponent gains at least $(1-\eta)b/(2\log2)$. This increases with $m$ and the indicated lower bounds follow by substitution. $\square$
