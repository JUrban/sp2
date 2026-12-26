# Finite slit application of the envelope

I also checked [the added finite slit proof](../a15/slit.md) and its
[radial lemma](../a15/radial.md) through `c72b67c`. I found no gap in
passing from the [effective envelope](README.md) to the stated finite
thresholds. Here I use [the packet estimates](../a04/packets.md) and
the analytic bounds of [the slit proof](../a14/slit.md) and
[endpoint descent](../a12/slit.md) as inputs. This check covers the
finite constants, dependence on these inputs and the contour arguments.

## Normalization and packet size

There is a positive maximizing pair for any finite set of at least two
points since the off-diagonal form times $t^m$ tends to zero uniformly
over the compact weight set at both ends. Dilation by $M_0^{1/(2m)}$
scales the maximum by $M_0^{-1}$ and multiplies the squared separation
by $M_0^{1/m}$. Thus the real energy bound holds with $M=1$ for every
nonnegative vector. For maximizing weights, Fourier inversion gives
$\nu$ by pushing forward $|\sum_i u_i e^{2\pi i\langle \xi,X_i\rangle}|^2d\xi$
under $\pi\|\xi\|^2/m$. The diagonal equals 1. This verifies all hypotheses
of the envelope, including the supremum and finiteness of both transforms.

The spherical lift to $N=2m+1$ uses $c\le1-.3183/4<.93$ after taking
the maximum with zero. At $a=10^{-9}$ the ceiling degree is at least 2
and below $N$ since $u<.87$. The [Sturm bound](../../notes/jacobi-local.md)
applies to the precise Jacobi parameters in the radial proof. In particular
its comparison coefficient on $[s,s+2(\xi-s)/3]$ is bounded below by
$(\xi-s)(A_0\xi+B_0)/12$, giving the stated cubic estimate.
The bound $\lambda\ge N^2(u(1+u)+a)-N$ follows by rounding up and using
$k<N$. Substitution gives $Q(c)>a N^2/2$ and $|Q'|\le20N^2$, so
$\xi-c>a/50$. Then $A_0>N^2/2$ gives the radius cubed below
$27000/(N^2a)<(a/50)^3$.

The [positive polynomial argument](../../weighted/README.md) uses
interlacing to get $K_j(s)>0$ for $j<k$, valid through $s<1$.
Thus summing the polynomial proves the binomial bound in the radial lemma.
For the entropy function there,
$H(k/N)\le H(u)+H(2a)$ by monotonicity and decreasing derivative.
Since $\log(1/(2a))<20.1$, $H(2a)\le2a(1+2a+20.1)<4.3\cdot10^{-8}$.
With $H(u)\le H(1)<2$, both the dimension offset and the factor 2 fit
in the claimed $10^{-7}m$ error. The two radial meshes have 5,200 and
39,150 cells. The separation allows at most one point of energy at most
$.15$, and the errors leave respective margins $.0015-10^{-7}$ and
$.0002-10^{-7}$ per $m$, enough even using $\log(40002)<40002$.
The tail beyond energy 4 uses the shifted bound at $.75$ as stated.

For $Y_0=4.0222$ the midline ratio exceeds $3.96$, and
$q_0\ge p(1-b)>.6366$. The unit-circle estimate covers the entire ray.
One may use only the unweighted packet norm bounds via
[the dyadic argument](../a04/weighted.md). On a class $h<u_i\le2h$
the modulus bound for the squared packet norm gains at worst
$16h^4 |I|\le16\|u_I\|_4^4$ in place of $|I|$.
The overlap then costs $(512)^{1/4}\sqrt2<7$ per shift after
Cauchy–Schwarz, since $\|u_I\|_4^4\le4\|u_I\|_2^4/|I|$ on the larger class.
There are at most $40m+3$ neighboring shifts. The far classes cost at most
$2^{2-\lceil20m\rceil}(2\sqrt2)^m<1$, uniformly up to the open end of the
ray. Removing the diagonal costs at most 1, giving (3). For $Y_0=4.2943$
the ratio exceeds $2+\sqrt5$, so the elementary two-copy proof suffices.

## Cutoff and low-energy contours

The slit input gives $b<2\cdot10^{-10}$, $\rho=\sqrt b<1.415\cdot10^{-5}$.
With $\lambda=8\rho$ and $\eta=100\rho$ the displaced-edge exponent
$C=(-.5-74\rho)b^2$ and minimum $F(s_0)\ge(-.5-69\rho)b^2$
leave margin $5b^{5/2}$. The saddle zero lies above $-1.5b$ since
$-1.5b+44(1.5b)^2+1.01b<0$ and $X$ increases.
Both banks have $\Re U\le.636 e^{-\pi |Y|}$, absorbed by the midline
margin $.6361 e^{-\pi |Y|}$. In $H$ one uses $Z(1-w)=\overline{Z(w)}$
on the midline and conjugation, so (3) applies to both signs.
The linear term leaves $-4b^{3/2}$ there and $-8b^{3/2}$ on the right.

At $1-\rho$, the sine comparison on $[0,T\rho]$ bounds $p-P$ between
$.5b$ and $.55b$, and $Z'\ge T-38\rho>1$.
Hence $0<p-x_*<2b$. The unperturbed inverse $\sigma_x$ satisfies
$1-\sigma_x\le\sqrt{3(p-x)}$ by the sine chord. Integrating
$(1-\sigma_x)/x$ to $p$, with $x>1/2$, gives excess below
$(4\sqrt3/3)(2b)^{3/2}<7b^{3/2}$. Therefore the envelope on
$[x_*,p]$ and $[p,1]$ costs at most $m^2 e^{7mb^{3/2}}$
against the untilted right-edge integrand before the window.
The tail above 1 costs 2. Multiplying by the right-edge savings proves (5).
This is the only use of the effective envelope and its tail estimate.
The finite one-sided gap estimate is unnecessary here.

For individual kernels move only the central segment of height at most
$3.5$ in absolute value. No cuts are encountered, even at $s=1/2$.
The $-1.14$ bound at larger heights follows from $\Re D\le-1.15$,
$\Re h\le6\cdot10^{-6}$ and $\Re Z>0$. Against $F_x(s)>-1.01$ the
loss is at least $.13$. The two connectors have total window mass at
most $2(1+2b)e/(2\pi)$ and the original tails at most 1.

For $v=1-s\ge\rho$, the short-height unperturbed derivative bound
$.4(p-.038)vy$ when $s\ge0$ loses at most $4154bvy$.
For $s<0$ the lower bound $(1/(1+y^2)-164|s|)y$ is stronger there.
After integration the drop dominates $.1vy^2$ up to height $.001$.
For $s\ge0$, dividing the second derivative estimate by $2v$ gives
an upper bound
$$
 \frac{388+38\cdot.823+(38\cdot2.02+1240)\rho}{2}<220.
$$
For $s<0$, $v>1$ gives the claimed bound directly.
The third derivative of $U$ is bounded by $.036$ by Cauchy with radius $.1$,
and that of the rational term by $3.6b^2\rho/(.1\rho)^4=36000\rho$.
Thus the total third derivative has magnitude below 400 on the short segment.

Condition (2) implies $mv\ge m^{4/5}$ and
$mv^3\ge(\log m)/b>2.7\cdot10^{11}$. Thus $l<10^{-9}$.
Integrating the Taylor comparison against $e^{-.1u^2}$ gives
$21l+30l^2+6700/\sqrt{mv^3}<.014$.
The rescaled exact tail has bound $2\sqrt\pi\, l^{-1}e^{-5\cdot10^{-10}/l^2}$
and the Gaussian tail is below $10l/.001$. The connector and original-tail
error is at most $8\pi m e^{-.13m}$ since $1/l\le m$.
Each is below $.0001$, using $e^{-z}\le2/z^2$ if needed.
Since $l\ge m^{-1/2}/\sqrt{1+2b}$, the prefactor gives
$(.119-.02)/(2\pi\sqrt{1+2b})>.01$, establishing (6) also at negative $s$.

## Reconstruction and thresholds

For $H$ itself, both sides of each cut are needed. Shrinking notches
at fixed height works because $U$ is bounded up to the tip, and the pole
is on the real axis. Then let the height tend to infinity. The inverse real
parts of $Z$ and $1/Z$ have at most polynomial growth on the enlarged
strip by the displaced-edge estimates. The Gaussian window dominates.
Before splitting the right integral use $a^m G(a)\le1+a^m$,
$a=\Re Z(1+iy)$, for absolute convergence. The banks, high energies
and subtraction together cost at most $8m^2 e^{-mb^{3/2}}$.
As $C\ge-b^2$ and $.99mb^{3/2}\ge(.99/b)\log m>14\log m$,
this is below $m^{-10} e^{mC}$. The left edge adds at most $e^{mC}$,
so (6) gives (7).

The original boundary denominator costs at most $1/b\le m$.
Condition (2) implies $b\ge m^{-2/5}$, so each shifted central line
$s_x\pm1/m$ stays inside $[-2b,1]$ and at least $1/m$ from the pole.
The $U'$ disks of radius $.1$ for these comparisons have heights at
most $3.6<Y_0$, and the rational derivative costs at most $60b^{3/2}$.
Thus $|F_x'|\le16$. The tails and connectors keep their earlier bounds
with pole cost at most $m$. After the shift the total remainder costs
at most $m(e^{16}+4)e^{mF_x(s_x)}$ per energy, giving the factor
$m^{5/2}$ after (7) and removal of $e^{mF(u)}$ via $F(u)\ge F(s_0)$.
The shifts cross a pole exactly for $s_x<u$. The residue bound follows from
$F(s_x)\ge F(s_0)$ and $Z(u)\ge Z(s_x)$, including any dual zero atom.
Thus the total prefactor is at most $m^3$ and the remaining exponential
at most $m^{-5}$. The outer real ranges use the same gap and monotonicity
bounds as in the envelope proof, now with $q_0 Z(1+b)>1$ since
$1+19p<14$ and $100\rho b>14 b^2$.

Undoing the dilation yields (1), and the periodic Gaussian limit gives the
claimed density expression. The gamma lower bound follows by integration
on $[m,m+2]$ since $2e^{-2/m}>1$. The last part of [check.py](check.py)
bounds $\cosh$ by its series through degree 68 with geometric remainder.
It checks both thresholds by $m^2 b^5>(3\log_{10}n)^2$ at the stated
powers of ten, then $m/\log m$ increases. The bit gains follow using
$\log 2<.693148$. I also reran `a04/check.py`, `a12/check.py`,
`a14/slit_check.py` and `a15/check.py` under `sprint/`. All passed.
