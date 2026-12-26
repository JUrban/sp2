# Audit of the Laplace packet, variable contour and signed windows

I checked [the packet](../../a55/wide/laplace/README.md), [29 contour rows](../../a55/wide/laplace/contour.md), [the signed connectors](../../a55/wide/laplace/signed.md) and [the primal split](../../a55/wide/window/README.md) at 99d531c. I found no gap in the new arguments. This uses the underlying [a37 transform](../../a37/improve/README.md), [a52 packet audit](../../a52/new/audit.md), [envelope](../../a55/wide/envelope.md), [classical packet](../../a55/wide/reduced.md) and my [notch audit](../notch/README.md). These are mathematical checks with directed arithmetic.

[All seven source scripts passed](source.log). Independent [kernel checks](kernel.log), [cap checks](grid.log) and [boundary computations](audit.log) give the following bounds. Gains are lower bounds on the increment over $\frac12\log_2(2\pi/e)$ in $-\log_2(\Delta_n)/n$.

| Dimensions | Gain | Source reconstruction bound | Independent bound |
|---|---:|---:|---:|
| $4.5\cdot10^9\le n\le5\cdot10^9$ | $8.867\cdot10^{-9}$ | .984605 | .978991 |
| $5\cdot10^9\le n\le5.6\cdot10^9$ | $2.4386\cdot10^{-8}$ | .961266 | .978884 |
| 29 rows from their individual thresholds | As printed | .970090 | .958988 |

The first two bounds include every half-integer $m=n/2$ in the intervals. For all larger $n$ use the row at $5.6\cdot10^9$ or stronger. In particular the row at $5.4\cdot10^9$ has a smaller gain than the signed comparison in their overlap. The largest linear gain in the table is $2.154429\cdot10^{-6}$ from $2\cdot10^{13}$.

## Lowering the packet threshold

At $m=2\cdot10^9$, the rounded exponent increase per factor is bounded by $1/(1.999999m)<2.501\cdot10^{-10}$. The first factor is corrected before adding the independent rounding errors. In the source the changed array is also installed in the Fourier verifier. Its short check uses the uninflated cap table as intended, with the inflation accounted for analytically. I checked the altered root estimate by the reverse triangle inequality on $1+iup_j$. Both conjugate factors yield the coefficient $4$ in the cubic derivative bound. For $v=\sqrt{N\beta}\,u$ the two upper bounds on the remainder follow from $|u|\le70/\sqrt N$ and division by $\beta^{3/2}$, respectively. Their minimum gives modulus at most $e^{-.29v^2}$ and phase below $\pi/2$ for $|v|\le8$. The real integral has lower bound $(1.2-.003)/(2\pi\sqrt{500N})>.008/\sqrt N$. Thus the gamma and reciprocal-density estimates persist. See [the integer replay](packet_recheck.py), adapting a52's real and angular checks, modified curvature, frequency lines and tail to this dimension. [The independent run](packet.log) passed on 41 real cells, 251 curvature cells, 10,406 angular cells, all 14 frequency lines and the tail.

For the direct-radius count, [grid_recheck.py](grid_recheck.py) recomputes all spectral and entropy margins. On the full grid use one-based $i$, $Z=[0,1/(2m_0+1)]$, $t_i=a_i-wZ$, $y_i=b_i-Z$, $w=800$. The two shifted eigenvalues for row $i$ are $t_i-(i-1)Z,-1-t_i+(i+1)Z$ and the compressed pair are $y_i-iZ,-1-y_i+(i+1)Z$. The remaining full eigenvalue lies in $-rZ$. Taking the lower endpoints of all numerator distances and upper endpoints of all denominator distances in each residue gives the bounds for both orientations of every edge. The first-row shifts in units $10^{-6}$ consist of runs of lengths $4,4,16,2,8,1$ at values $1,2,3,4,6,7$ respectively. The least margin before subtracting $1.5\cdot10^{-7}$ exceeds $1.88134\cdot10^{-7}$ on these 35 rows and $2.86705\cdot10^{-6}$ on the 9 Gegenbauer rows. The row gap, mode loss, pair corrections and dimension prefactors remain valid, with $10^{80}(2m+1)^3<e^{m\epsilon}$ and the log margin increasing thereafter.

The change in the short exponents costs at most $.000041$. The old long comparison is uniform in the center. For the actual parameters one first uses the old proof at $D-.001$, then the inequality $R_D'\ge.897$ for $D\ge2.033$. The threshold radius is nondecreasing because $\kappa/h\le\kappa_0/h_0$. Every retained term has squared radius at least $.45/4$ including in the terminal interval. The payment per $m$ is at least
$$
 \frac{.99\cdot.897\cdot.001}2\frac{.45}4=.0000499516875>.000041 .
$$
Thus the old $-10^{-6}$ exponent survives even after both inflations. The path bound uses the transferred radial estimate at the actual center. No comparison across different centers is required. The prefactor $10^{12}m^5$ is absorbed by $e^{10^{-7}m}$ already at $m=2\cdot10^9$, and $8\cdot10^6<60^4$ gives the operator constant.

The detour change gives $H\in(413.76875,413.76876)$, $C_->.31246151$, midline ratio $>2.0340032$ and $3.073326168293\cdot10^{-6}<b<3.073326168294\cdot10^{-6}$. The smaller bound on $e^{-\pi Y_0}$ and larger lower height preserve the modulus and argument comparisons from [a52](../../a52/new/README.md). The height upper bound $2.4$, loss conversion $.111H/(c(\pi\cdot.99999)^2)<16.8$, and $1.48\cdot.208<.31$ preserve the entire polygon test. At both types of retained banks the packet acts on a normalized unit vector with $M=1$, and $2(\sigma-\Im z)<1$ bounds the removed diagonal by one in the same units. This justifies 61 for the eight arc and bank costs in the first interval.

## Uniform kernel estimates

The two new cuts meet $\Re w=-\epsilon\rho$ only at $|\Im w|\ge L\rho$, above the connectors at $.995L\rho$. Every shifted saddle line remains to their right. On the new left pieces $|w|<3.5\rho<.01$. The real correction has $0\le \rho V''\le\rho k/L=\rho\chi L/2$. This gives the claimed curvature estimates for variable $L$. Through $y_*=\min(.001,L\rho/2)$,
$$
 |S(z)|^2\ge L^2+(\Re z)^2-(\Im z)^2\ge\max(3L^2/4,|z|^2).
$$
Hence $|V'''|\le4k/L^2=2\chi$. The normalized window is bounded by $1.21$ there, its derivative by $1.8/(L\rho)$ below $s=.5$ and $7$ above, and $W(s)\ge.05b$ throughout the real segment. The contour error integral starts its first tail at $y_*\sqrt{mv}\ge\sqrt v\min(.001\sqrt m,62.5)>1$. When evaluating the lower endpoints, the first entry in this minimum is the smaller for both values of $m_0$. The tail bounds decrease at larger $m$.

For $s\le.001$, near zero the expansions $D'(w)=(1-w)^{-1}-\pi w/\sin(\pi w)$ and $Z(w)=w\cot(Tw)/(1-w)$ give $D'''(0)=2-\pi^2/3$, $Z''(0)=2p-2T/3$. The Cauchy bound for $D^{(4)}$ uses the radius $.4$ and $|D'|\le7$. The vertical segment fits in the $.002$ disk. With $x\le.001/p+2.04b<.002$ this gives $|F_x'''|<6$, $.49<a<.503$ and the $.48$ local drop. The first tail still uses $.3$. [kernel.py](kernel.py) reproduces the four integrated error bounds for both parameter ranges. At $m_0=2.25\cdot10^9$ they are below $.030109,.099024,.986914,.410581$, with pole errors below $.005876,.012895,.076414,.056274$. Thus the two kernel floors $.392,.08$ and reconstruction coefficient $2.58$ follow. At $2.5\cdot10^9$ the coarser central estimate gives the stated $.365,.09$ and $2.8$. All estimates use $L\sqrt{mb}\ge125$.

The translated line has distance at least $(2L-\rho)\rho>.995L\rho$ from any pole in the reconstruction interval. The horizontal parts and the imaginary rays satisfy the corresponding height bound, while the right edge has distance at least $.25$. Thus the pole cost is bounded by $1.01/L$ times the **full** normalized absolute cost. On the paid edges the right integral against the window has mass below one by the $.001$ bound in the local contour proof, so $8m^2+(m^2+3)\le10m^2$ suffices for the ordinary rows. In the first interval the separate tests with $8\cdot61$ and $5m^2$ both pass.

## Signed integration and shared primal mass

Fix $m$ and the normalized positive primal sum. Let $d\sigma=T^m e^{-mTq}d\mu(q)$, $\alpha=(Tq-1)/b$. The total mass is at most one. For $w=-\rho\zeta$ direct division by $\rho e^{-M f_0}$ in the contour integral produces the exponent
$$
 M f_0+m\big[D(1+\rho\zeta)-pZ(1+\rho\zeta)+1+\log p+h(-\rho\zeta)-\alpha b(pZ(1+\rho\zeta)-1)\big].
$$
The denominator is no larger than $\rho e^{mF_0}$. Its use is valid on the summed positive upper bounds. The upward left path has upper connector running to the right, and $dw=-\rho\,dj$ there, with $j$ decreasing. Pairing with the reversed conjugate lower connector gives $+\Im J/\pi$, including the sign of the imaginary part. Each upward vertical or ray pair gives the real part divided by $\pi$. This orientation affects the mass bound alone. The Cauchy comparison continues to use the absolute bound on every controlled piece.

At fixed $q$ the source's expansion follows by reflection of $V$ and third-order remainder for $pZ$. The coefficient multiplying $\alpha$ in $E$ is $-(pZ-1)/\rho$, giving exactly the stated $p\cdot10.3b|\zeta|^3/6$ error per unit of $|\alpha|$. For $\Re\zeta\ge.01$ on the connectors and translated line this coefficient has strictly negative real part. High primal terms are bounded in modulus at the splitting endpoint. On the rays $pA=\tanh(T\rho y)/(T\rho y)$. The estimate $1-\chi b y^2\le pA\le1$ follows by integrating $1-t^2\le\operatorname{sech}^2t\le1$ for positive $t$. The ratio of a primal term in $R(A)$ to its mass in $d\sigma$ is
$$
 e^{m[-I(pA)+\alpha b(1-pA)]}.
$$
For low terms this is at least $\ell(y)$ on $[t_0,2.5]$. Hence the remaining high terms there contribute at most $1-w_0\ell(y)$ in $R(A)$. The integral of this weight against the ray majorant, together with the unmodified tail, is nonnegative. Its $m$ dependence for **fixed** $w_0$ is a common exponential, which still decreases after multiplication by $\sqrt m$. The resulting affine bound holds for every $w_0\in[0,1]$ at every allowed dimension, even though the masses vary with dimension. The multiplication of signed comparisons by $\sqrt{m_1 b}$ uses a common positive upper bound. These steps justify checking both endpoints of the affine estimate.

## Independent comparison

[audit.py](audit.py) reads the 29 printed rows and computes the two additional intervals separately. I used 144-bit Arb balls, 1,536 cells per long segment, 100 on the short segment and a different bisection of the parameter rectangles. I retained the linear term in the real-part comparison and evaluated $W$ with its exponential. For an independent expansion set $x=\rho\zeta$,
$$
 \frac{\pi x}{\sin(\pi x)}=\sum a_j x^{2j},
 \qquad \frac{\tan(Tx)}{Tx}=\sum b_j x^{2j}.
$$
Division of the elementary power series through degree eight gives coefficients $a_{\lfloor i/2\rfloor}/i$ for $D(1+x)-D(1)$ and $b_{\lfloor i/2\rfloor}$ for $pZ(1+x)-1$ in degrees $1\le i\le8$. In their difference degrees one and two vanish and degree three is $-\chi/3$, canceled by reflection. For $d=|x|$, $q=.8$, the absolute errors are bounded by
$$
 \frac{11q}{9}\frac{(d/q)^9}{1-d/q},
 \qquad 12p\frac{(d/q)^9}{1-d/q}
$$
using the Cauchy bounds for $D'$ and $Z$. I added $4bd^3$ for the tilt before division by $\rho^3$. The reflected formula remains valid on the rays by the principal branch, since there $\Re(\zeta-\epsilon)=-\epsilon\ne0$. For absolute estimates with $B=(pZ-1)/\rho$ I allowed $d_+^2/(2(1-d_+)\rho^3)$ with $d_+=(\gamma b-(1-\gamma b)\rho\Re B)_+$. Every exponential upper bound on the notch and rays passes the monotonicity check after multiplication by $\sqrt m$.

For the ray credit I used 2,048 right-endpoint rectangles above $L$ on the product of the decreasing weight and $\ell$. The independent first interval required 200 accepted rectangles. Including common fixed costs, the high endpoint costs below $.974948$ and the low endpoint below $.978991$. The second interval used 13 accepted rectangles. The signed and absolute endpoint tests therefore both retain strict slack below $.99$. The gain columns are checked by enclosing $\gamma b/(2\log 2)$ directly. The final strict gap argument uses $(1-\gamma b)(1+b)>1$ in every row, including those with $\gamma$ near one. The density deduction follows from the same weighted Gaussian inequality as in the local proof.

## Replay

From the repository root with python-flint and NumPy installed run

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for f in laplace/{packet_check,caps_check,kernel_check,contour,signed} window/{kernel,rays}
do
    taskset -c 10 venv/bin/python -B sprint/a55/wide/$f.py || exit 1
done
for f in kernel grid_recheck packet_recheck audit
do
    taskset -c 10 venv/bin/python -B sprint/a59/window/$f.py || exit 1
done
~~~
