# Audit of the adaptive bank allowance

I reviewed [the proof](../../lead/adaptive/README.md), [its certificate](../../lead/adaptive/cert.py) and [the data](../../lead/adaptive/data.py) through de69c20. The changes from the [secant contour](../secant/README.md) pass independent checks. I take the preceding packet and crossing theorems as inputs. With the new slope the lower bound on $-\log_2\Delta_n/n$ is greater than $.604402881322550459$ for $n\ge2\cdot10^{16}$. All seven eleven-place floors pass. No unresolved issue was found in the changes.

## Geometry

[geometry.py](geometry.py) verifies the 116 pole locations, the exact slope factor $1.114528823468$, total variation $.51499352$ and five signs on each of the 20 full segments. Use the [previous homogeneous coordinates](../secant/README.md#polygon-and-bank-budget) and write
$$
 B=99999p(6H^8+3pH^4+2p^2)q_*-577200xvH^{14}.
$$
Since $U_*=xvH^2/(.99999\pi q_*)\ge 7xvH^2/(22q_*)$, the new height test follows from
$$
 22q_*B+396000\cdot7x^2v^2H^{16}>0.
$$
This has degree 20 before removing the exact tip factor $s^2$. The upper bound on $U_*$ uses $\pi>3.14159$. As in the previous audit, all resulting polynomials have nonnegative integer coefficients and positive coefficients at both ends. See [geometry.log](geometry.log).

The packet condition follows since $.2405U_*-.165U_*^2$ is increasing up to $.04$ and $.037(1+2.031^2)>.18>1.0258\cdot.165$. Thus the positive quadratic variation of the argument after conversion to the tangent covers the quadratic height loss. The previous linear and annulus bounds apply with the same $Y_0$ and $t_*$. The polygon length estimate actually gives an image of length below $.32$.

## Straight banks and the spectral primitive

On $a=\pm iV$, $j$ has modulus one and real part $\sqrt{1-V^2}$. Expanding the odd powers gives the stated factor $1+4kV^2+16lV^4+64hV^6$. The rational sum is imaginary by the paired poles. The endpoint comparison uses monotonicity of $C$ itself and $C_-\le C$ at each left endpoint. [scalars.py](scalars.py) independently evaluates the 4,500 intervals using
$$
 t=\frac{\sqrt{1-V^2}}{A+\sqrt{A^2-1+V^2}},\qquad Y=-\frac{\log t}{\pi}.
$$
The smallest margin in the scaled comparison exceeds $.00003967412435$ at the interval beginning at $.7618$.

On the upper strip $\xi=e^{i\pi W}$ has positive imaginary part. The principal logarithm gives $W=\log\xi/(i\pi)$, equivalent to the inverse in the paper. Taking $a$ or its conjugate interchanges $W$ and $1-\bar W$. Under this swap, $Z$ changes to $1/\bar Z$, and both $\tfrac12\log(2(\sigma-\Im Z))$ and $\Re D$ change by $-\log\sigma$. Hence either sign is sufficient.

Differentiating $2\xi^q(W+i/(q\pi))/q$ gives $2i\pi W\xi^q$. Summation over positive odd $q$ yields $(D+\log(W-1))'$ by absolute local convergence. The real integration constant is zero by the midline limit of $\log|Z-i|-\Re D$ together with $|(W-1)(Z-i)|\to1$. At $T=.00122$ the terms with $q\ge5$ have combined modulus bounded by $6T^5/(5(1-T^2))<3.244\cdot10^{-15}$. This verifies the allowance $4\cdot10^{-15}$.

## Independent curved-bank check

The source computes the derivative of the truncated comparison by first-order series, plus the exact rational derivative. Its error allowance is uniform in value. There is no need to estimate the derivative of the tail in this method. The squared modulus uses the real parameter derivative $2\Re(\bar z z')$. The logarithms and square roots remain on their regular branches by $Q>.69$, the angular bound and $|2W-1||\xi|<5T$. The midpoint and derivative enclosures apply to the same real segment parameter, with bisection covering both closed halves.

[arcs.py](arcs.py) instead uses the full derivative, with the series allowance only at the midpoint. The midpoint comparison uses $\frac12\log(2(\sigma-\Im Z))-\Re D$ directly. Writing dots for the affine parameter derivative and $\zeta=\sqrt{1+a^2}$ gives
$$
 \dot W=\frac{a\dot a}{i\pi(1+a^2)\sqrt{1-(1+a^2)/A^2}},\qquad
 L=\frac{\dot Z}Z=\left(\frac1W-\frac1{W-1}+\frac{2i\pi\xi}{1-\xi^2}\right)\dot W.
$$
Differentiate $\log|Z-i|-\Re D$ using the two elementary logarithms in the source and subtract the real part of $2i\pi W\xi\dot W/(1-\xi^2)$ for the primitive. With $r=\sigma-1$ the remaining derivative is
$$
 -\frac{r}{2(\sigma-\Im Z)}
 \left(\sigma\Re L-r\Re\frac{ZL}{Z-i}\right).
$$
This follows by differentiating $\tfrac12\log(1-r^2/|Z-i|^2)$. The tilt uses $j=1/(\zeta+a)$ with $dj/da=-j/\zeta$ and four simple fractions of weight $d/2$ at $\pm T\pm iB$ per triple. A mean-value enclosure proves the full comparison and $0<A\Re U/c<1.125$ in 927 closed intervals. See [arcs.log](arcs.log).

## Interior derivatives and crossing

The absolute odd-power bound in the paper follows by factoring $j^m-(-\bar j)^m$ on the closed unit disk. The polynomial preserves the sign of $\Re j$ there. Its size on the straight banks is controlled by $1+4k+16l+64h<1.125$ for the real part. At infinity $j$ tends to $\pm i$ and the rational terms remain regular and have imaginary sum. The previous maximum principle and extension signs follow.

For real $j$ the relative polynomial derivative has lower bound
$$
 \frac{d_1-3|d_3|-5|d_5|-7|d_7|}{d_1}>.990596418396.
$$
Its upper bound is one since $3d_3+5d_5<0$ and $d_7<0$. The rational derivatives in $v$ differ from one by less than $.000027$ on the real segment. Near the right edge the $.9b$ assertion uses **all** the positive derivative contributions before multiplying by the cosine magnitude. The updated checker tests the lower comparison against $.99d_1$. With the polynomial correction the complex derivative bounds are below $59.797b$ and $2.793b$ in their respective strips. The central disk bound and both large-height real-part bounds remain below $.0012$.

The slope satisfies $3.25401703323699\cdot10^{-6}<b<3.25401703323700\cdot10^{-6}$. The imported midline check prints the old slope for comparison. The assignment to the new slope precedes both crossing and gain computations. The [uniform correction proof](../secant/README.md#crossing-and-reconstruction) applies, and the detour integral test passes at $m=10^{12}$. The normalized gap exceeds $.636615$. Directed integer arithmetic confirms each reported floor in [scalars.log](scalars.log).

## Replay

From the repository root with python-flint installed, run

~~~sh
set -eu -o pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for check in lead/adaptive/cert a52/adaptive/scalars a52/adaptive/geometry a52/adaptive/arcs
do
  taskset -c 15 venv/bin/python -B sprint/$check.py | diff -u sprint/$check.log -
done
~~~

This is a numerical and mathematical review without formal verification.
