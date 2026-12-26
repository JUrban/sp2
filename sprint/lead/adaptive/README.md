# An explicit packing exponent of 0.60440288

**Theorem.** For the supremal density of packings of congruent balls in Euclidean space,
$$
 \boxed{\Delta_n<2^{-0.60440288\,n}\qquad(n\ge 2\cdot10^{16}).}
$$
This holds in odd and even dimensions. The proof gives the following strict lower bounds on $-\log_2\Delta_n/n$, with the same hypotheses as the [secant contour](../secant/README.md).

| Minimum dimension | Lower bound |
|---:|---:|
| $2\cdot10^{12}$ | 0.60440187107 |
| $4\cdot10^{12}$ | 0.60440233475 |
| $2\cdot10^{13}$ | 0.60440274931 |
| $2\cdot10^{14}$ | 0.60440286011 |
| $2\cdot10^{15}$ | 0.60440287348 |
| $2\cdot10^{16}$ | 0.60440288132 |
| $2\cdot10^{20}$ | 0.60440288152 |

We keep the [ratio 2.031 packet](../../a37/ratio/secant/README.md). Two changes are helpful. The available bound on the straight part of each slit grows with height after multiplication by $\cosh(\pi Y)$. We use part of this growth with a polynomial in the disk coordinate. On each curved bank we evaluate the allowance directly. All logarithms in the proof are natural unless a base is indicated.

## 1. Tilt and contour

Use the notation of the [two-bank construction](../spectral/README.md) and [the displaced-pole proof](../paired/README.md). Set
$$
 Y_0=2.135625,\quad A=\cosh(\pi Y_0),\quad c=.3124226,\quad
 v=\sin(\pi w)/A,\quad a=\sqrt{1-v^2}/v,\quad j=1/v-a .
$$
Let $k=.00148$, $l=.0002$, $h=.000037$. Define
$$
 \begin{aligned}
 P(j)&=j+k(j-j^3)+l(2j-3j^3+j^5)+h(5j-9j^3+5j^5-j^7),\\
 U(w)&=\frac cA\left(P(j)+\sum_{B,T,d}d\sum_\pm
                    \frac a{a^2-(T\pm iB)^2}\right).
 \end{aligned}
$$
The 116 triples and 21 vertices are the integers in [data.py](data.py) divided by $10^{12}$ and $10^8$ respectively. In the $(V,X)$ plane join the vertices consecutively by line segments. Delete the regions from the slits out to $a=X\pm iV$ as in the two-bank construction. The new slope is
$$
 b=U'(0)=\left(1+k+2l+5h+4\sum d\right)\frac{\pi c}{2A^2}
       =1.114528823468\,\frac{\pi c}{2A^2}.
$$
Indeed $j=v/2+O(v^3)$ and the individual rational terms are $v+O(v^3)$. In particular $3.1\cdot10^{-6}<b<3.3\cdot10^{-6}$ and $(2/\pi)(1-b)>.636615$.

All poles with positive real part are inside the removed regions. In detail the [script](cert.py) verifies $0<T<X(B)$, $0<T<B<.55$, $T+B<1$, $T^2+B^2<.345$, and $|1+(T+iB)^2|<1$. The inverse, removability at $v=0$, and absence of other poles on the left extension follow exactly as [before](../paired/README.md#control-inside-the-domain). We have $409<A<410$ and the extension uses $|\sin(\pi w)|<56$ through height 1.5. The polygon length is below $.55+.52$ and the inverse derivative below $.3$, giving length below $.33$ on each bank.

## 2. Packet region

Write $R=X/V$ by continuity, $Q=1+X^2-V^2$, $Q'=Q+X^2V^2$, $P_*=2(1-R^2)-V^2(1+R^2)^2$. Write $w=1/2-u+iY$ on the upper contour and $W=1-\bar w$. The checks are
$$
 \begin{gathered}
 |a|<.6,\quad Q>.69,\quad P_*>0,\qquad
 U_*=\frac{XV}{.99999\pi Q'}<.04,\\
 .99999P_*\left(1+P_* V^2/2+(P_* V^2)^2/3\right)Q'>
 (.962-.66U_*)R .
 \end{gathered}
$$
The [secant geometry](../secant/README.md) gives $|u|\le U_*$ and $2.135625\le Y<2.4$. By $4\pi(Y-Y_0)\ge-\log(1-P_*V^2)$ and the first three terms of this logarithm,
$$
 Y-Y_0\ge .2405 U_*-.165 U_*^2\ge .2405|u|-.165 u^2 .
$$
The second inequality uses monotonicity on $[0,.04]$.

Write $Z=Z(W)$, $\sigma=|Z|$. Keep the positive quadratic variation of the argument in the [spectral calculation](../spectral/README.md#packet-ratio-and-cost). At fixed $Y$ its increase from $u=0$ is at least $(.05-.013)u^2$. The tangent has derivative at least $1+2.031^2$ from the midline argument up to this argument. Thus the increase of $\Im Z/\Re Z$ is at least $.18u^2$. The checked midline derivative exceeds $1.0258$, the ratio at $Y_0$ exceeds $2.031$, and $0\le\partial_u\log\sigma<.2004$ as in the secant proof. Combining these estimates gives
$$
 \Im Z/\Re Z\ge2.031+1.0258(.2405|u|-.165u^2)+.18u^2
 \ge 2.031+1.23(1-\sigma)_+.
$$
Since $.99<\sigma<1.01$, this suffices for the packet. Its operator constant is $300M$.

## 3. Straight and curved banks

The required inequality is
$$
 \Re U(w)\le\tfrac12\log(2(\sigma-\Im Z))-\Re D(W). \tag{1}
$$
For the straight portions $a=\pm iV$, $.55\le V<1$, the rational terms are purely imaginary, $j=\sqrt{1-V^2}\mp iV$ and
$$
 \Re P(j)=\sqrt{1-V^2}\,(1+4kV^2+16lV^4+64hV^6).
$$
Thus the required comparison is between $c(1+4kV^2+16lV^4+64hV^6)$ and $C(Y)$ from the [straight-bank proof](../../a41/slit.md#sharp-bank-coefficient-for-this-u), where $Y=\operatorname{arcosh}(A/\sqrt{1-V^2})/\pi$. On each interval of width $1/10000$ take the polynomial at the right endpoint and $C_-$ at the left endpoint. This works since $C$ is increasing and $C_-\le C$. The final interval includes the limiting comparison. The script checks all 4,500 intervals.

On a curved bank let $\zeta=\sqrt{1+a^2}$ and set
$$
 t=\frac{\zeta}{A+\sqrt{A^2-\zeta^2}},\qquad
 W=\tfrac12+\frac{\log t}{i\pi},\quad
 \xi=i t,\quad Z=i\frac W{W-1}\frac{1+\xi}{1-\xi}.
$$
These are the inverse-coordinate formula and the spectral formula. This choice computes the inverse of $a$ itself. Both signs of $\Im a$ give the same comparison because $Z(1-\bar W)=1/\bar Z(W)$, the right side of (1) is even in $u$ by the reflection identity for $D$, and the real part of the tilt is also symmetric. Conjugation supplies the checks at the lower slit.

Here is the expression used for the right side of (1). From
$(D(W)+\log(W-1))'=2i\pi W\xi/(1-\xi^2)$, its primitive for large $Y$ is a constant plus
$$
 \sum_{q=1,3,5,\ldots}\frac{2\xi^q}{q}\left(W+\frac{i}{q\pi}\right).
$$
The constant has zero real part. Indeed on the midline $\log|Z-i|-\Re D(W)=C(Y)/\cosh(\pi Y)\to0$ and $|(Z-i)(W-1)|\to1$. Therefore, with
$$
 E_*=\Re\left(\log(1+(2W-1)\xi)-\log(1-\xi)
          -2\xi(W+i/\pi)-\tfrac23\xi^3(W+i/(3\pi))\right),
$$
we can use
$$
 E_*+\tfrac12\log\left(1-\frac{(|Z|-1)^2}{|Z-i|^2}\right)-4\cdot10^{-15}
$$
as a lower bound. This uses $2(\sigma-\Im Z)=|Z-i|^2-(\sigma-1)^2$ and the tail estimate $2\cdot3|\xi|^5/(5(1-|\xi|^2))<4\cdot10^{-15}$ from $|W|<2.5$ and $|\xi|<.00122$.

In the script the complex variable $a$ is affine on each segment in a real parameter $s\in[0,1]$. Compute the difference of the displayed lower bound and $\Re U$ at the midpoint $s_0$ of a closed subinterval. Enclose its derivative over the whole subinterval and add that enclosure times $s-s_0$ by the mean value theorem. The same test encloses $A\Re U/c$ between 0 and 1.125. The polynomial and elementary terms use first-order power series in Arb, retaining the actual values and first derivatives without an approximation error. For a complex series with constant and linear terms $z_0,z_1$ the squared modulus uses $|z_0|^2, 2\Re(\bar z_0z_1)$. For the rational terms the derivative with respect to $a$ of $a/(a^2-B')$ is $-(a^2+B')/(a^2-B')^2$. The sole truncation allowance above is a uniform value bound, so needs no derivative estimate. Unresolved intervals are bisected. This proves (1) on the full detours in 6,137 successful checks.

## 4. Interior and crossing

The maximum principle gives $0\le\Re U\le1.125 c/A$ on the retained strip, as in the displaced-pole proof. The polynomial has real coefficients and odd powers and hence purely imaginary values at purely imaginary arguments. For $|j|\le1$ and odd $m'$, $|\Re j^{m'}|\le m'|\Re j|$ by factoring $j^{m'}-(-\bar j)^{m'}$. Thus $\Re P(j)$ has the sign of $\Re j$ since, writing $d_i$ for its coefficients, $d_1>3|d_3|+5|d_5|+7|d_7|$. This proves the required nonpositive real part on the left extension along with the rational signs already proved. On central disks through height 1.95 each rational term before weighting has modulus at most one by the earlier estimate. The sum of the absolute polynomial coefficients plus $2\sum d$ times $c/A$ is below $.0012$.

At heights up to 1.5 put $e=(55.67/409)^2$. We have $|j|\le |v|\le\sqrt e$. In the derivative estimate of the [displaced-pole proof](../paired/README.md#control-inside-the-domain) the polynomial in $j$ adds at most
$$
 3|d_3|e+5|d_5|e^2+7|d_7|e^3<.0002
$$
to the factor $d_1$. Thus the normalized bound $(1+1.345e)/(1-e)^{5/2}$ can be multiplied by $1.0002$ before including the cosine. This still gives $|U'|\le60 b$ up to height 1.5 and $|U'|\le3b$ up to height .51. On the real segment $.99d_1\le P'(j)\le d_1$, using $j^2<.000006$ and $3d_3+5d_5j^2<0$. Each rational derivative with respect to $v$ still has real part at least $.999$ and modulus bounded by $(1-v^2)^{-5/2}$. The normalized derivative $2\,dj/dv$ is at least one with the same upper bound. So $U'(s)$ has the sign of $\cos(\pi s)$, with $|U'|\le b$ as before and $-U'\ge.99b\cos(.0001\pi)>.9b$ for $1-s\le.0001$ on $[0,1]$. The latter inequality uses **all** terms of the derivative.

These are precisely the changes needed in the [secant proof](../secant/README.md), which gives, with $m=n/2$, $\tau=mb^2$, and $\lambda=3.65$ up to $m<10^{16}$ and $2.17$ thereafter,
$$
 -\frac{\log_2\Delta_n}{n}\ge
 \frac12\log_2(2\pi/e)+
 \frac b{2\log 2}\left(1-\lambda\sqrt b-112b-
                 \frac{3.35+\frac12\log\tau}{\tau}\right).
$$
All four detours still have length below one. The bound increases on each range $m\ge10^{12}$ and jumps upward at the transition. Directed substitution proves every entry. $\square$

The [revised transfer](threshold.md) improves the threshold for this rate to $10^{15}$. A [shorter displacement](near.md) gives a rate of $0.604402888$ from $10^{18}$. These refinements use the same polynomial tilt and contours around the slits.

## Verification

Run the [secant proof](../secant/) checks, then from the repository root run

~~~sh
python -B sprint/lead/adaptive/cert.py
python -B sprint/lead/adaptive/threshold.py
python -B sprint/lead/adaptive/near.py
python -B sprint/lead/adaptive/rate_check.py
~~~

The [transcript](cert.log) records the new slope, gains, straight intervals and arc checks. The old geometry check is imported to reuse the fixed midline and derivative inequalities. The new data are checked separately and the crossing and exponent functions use the new slope. The optional numerical search files use SciPy and NumPy. They are unnecessary for verification. The final candidate was selected by [fit.py](fit.py) at scale 1 and width factor 1.02, then [freeze.py](freeze.py) reduced the rational weights by a factor .999 and rounded all parameters.
