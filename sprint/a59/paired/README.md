# Independent audit of displaced poles at 4620df8

I verified the [displaced-pole theorem](../../lead/paired/README.md), assuming the [ratio 2.033 packet](../../a37/improve/README.md) as input. The [crossing transfer](../../a55/detour.md) works for the new poles and polygon. At $n=2\cdot10^{15}$ my lower bound on the exponent is $0.60440280260974127$, and the bound increases thereafter. All seven lower bounds for the gain pass.

**One correction in the replay.** In [cert.py](../../lead/paired/cert.py) at 4620df8, line 115, change the first summand on that line from `2*pi*pi*T*T/(1-T*T)**2` to `2*pi*pi*T*T/(1-T)**2`. This is the denominator used for the $\log(1-\xi)$ remainder in [the earlier proof](../../lead/spectral/README.md#packet-ratio-and-cost). Keep the second denominator on the same line unchanged. With this correction I obtain $|E''|<.008576196<.009$. No change to the proof parameters or conclusion is needed.

## Exact check of the detours

[polygon.py](polygon.py) uses the eighteen integer triples and eight segments from the statement, with all coordinates scaled by $N=10^7$. It checks the slope, each strict inclusion $0<T<X(B)$, $0<T<B$, $B+T<1$, $B^2+T^2<.345$ and $|1+(T+iB)^2|<1$. The vertices imply $X\le.73V$ throughout the removed polygons, so
$$
 P\ge 2(1-.73^2)-.55^2(1+.73^2)^2>0,
 \qquad |a|^2\le.55^2+.2334^2<.36 .
$$
Consequently $\Re(1+a^2)=Q>.69$, $|\zeta|^4=1-PV^2\le1$ and the [topology argument](../README.md#topology) applies without change. In detail the inner root of $\xi^2-2iAv\xi-1=0$ gives the unique upper preimage of $Av$ in the strip. Two $a$ values with the same $w$ can only differ by sign. The two sides with $X>0$ thus do not intersect, and on the common base $X=0$ they glue to the original slit. The tip is an analytic image in the $a$ parameter with derivative vanishing to first order. The poles with positive real part are strictly inside the deleted polygons. Poles with negative real part are absent from $0\le\Re w\le 1$ by the choice of branch. No pole lies on either original slit bank.

For $a=X+iV$, partial fractions combine the reciprocal factors in pairs with real offsets $\pm T$. For either $L=V\pm B$, their half-sum of real parts is
$$
 \frac12\left(\frac{X-T}{(X-T)^2+L^2}+\frac{X+T}{(X+T)^2+L^2}\right)
 =\frac{X(X^2+L^2-T^2)}{((X-T)^2+L^2)((X+T)^2+L^2)}.
$$
This gives $XJ$ in the tilt with precisely the stated weights. All denominator factors are positive on the polygon by $X(B)>T$ and $V\ge0$. At pure imaginary $a$ it is the conjugate pair together that has zero real part.

Write $x=NX$, $v_1=NV$ temporarily, and $q=N^2Q$, $p=N^4PV^2$. Both $x,v_1$ are affine integer polynomials in a parameter on $[0,1]$. After multiplication by $2\cdot10^5 N^{10}V^2$, the height difference $.99999P(1+PV^2/2)Q-1.24r$ becomes
$$
 99999p(2N^4+p)q-248000xv_1N^8 .
$$
The offset comparison uses $\pi>3.14$. For the tilt, clearing each denominator successively gives $J=N F/G$ with integer polynomials $F,G$ and $G>0$. The last two tests become
$$
 F>0,\qquad q^2(99999G-100000N F)-1490000N x v_1^2G>0.
$$
For each polynomial $f$ of degree $k$, the code checks both endpoint signs and nonnegativity of the coefficients of $(1+t)^k f(1/(1+t))$. This proves strict positivity on the entire segment. The first segment cancels the exact factor $t^2$ in $p$ and the height test, corresponding to continuity at zero. Where necessary the code halves a segment, replacing $f(t)$ by $2^k f(t/2)$ and $2^k f((1+t)/2)$. Only the last tilt test on segments six and eight needs a split, once per segment. The original Arb checker also replayed with 5,628 intervals.

## Geometry and packet region

[check.py](check.py) uses the [fixed-point evaluator](../../a52/enclose.py). At $Y_0$ it gives $412<A<413$, $C_-(Y_0)-c>5.6052\cdot10^{-8}$ and the midline ratio greater than $2.03300795839$. Throughout the detour
$$
 \cosh^2(\pi Y)=A^2/|\zeta|^2+\sin^2(\pi u),
 \qquad \cosh^2(2.4\pi)>A^2/.69+1 .
$$
Thus $Y_0\le Y<2.4$ and $\tanh(\pi Y)>.99999$. The same lower bound on height holds on the deleted interiors. Differentiating $\log\cosh$ and using $-\log(1-s)\ge s+s^2/2$ gives $\pi(Y-Y_0)\ge PV^2(1+PV^2/2)/4$. The relation $|\arg\zeta|=\arctan(\tanh(\pi Y)\tan(\pi |u|))\le XV/Q$ gives $\pi |u|\le XV/(.99999 Q)$ by concavity of arctangent. The polynomial checks therefore give $|u|<.04$ and $Y-Y_0\ge.31|u|$.

Put $T_*=.001213$ and $\xi=e^{i\pi W}$, so $|\xi|\le T_*$. The rational first part of the argument of $Z$ increases by at least $.05u^2$, using the derivative in $u^2$ bounded below by
$$
 Y_0/(2.4^2+(2.4^2+.04^2)^2).
$$
The remaining argument has positive tangent $2\Im\xi/(1-|\xi|^2)$ bounded above by $2T_* /(1-T_*^2)<Y_0/2.4^2$, so $Z(W)$ stays in the first quadrant. The argument term is even with second derivative at most $2\pi^2T_*(1+T_*^2)/(1-T_*^2)^2$ in modulus. The loss is therefore below $.013u^2$ away from zero. For the midline parameter $x=(Y+t/2)/(1-2Yt)$, $t=e^{-\pi Y}$, $x<2.42$ and
$$
 (1+1/(4x^2))x'\ge
 (1+1/(4\cdot 2.42^2))(1-\pi(2Y_0^2+1/2)T_*)>1 .
$$
Here $(2Y^2+1/2)e^{-\pi Y}$ decreases on this interval. At greater heights the same derivative formula gives strict monotonicity on the retained banks.

The two rational terms of $\partial_u\log\sigma$ are $s/(s^2+Y^2)$ at $s=1/2\pm u$. Their sum is bounded above by $1/(Y^2+1/4)$ by concavity, below by $1/(Y^2+.54^2)$. The remaining term is negative and at most $2\pi T_* /(1-T_*^2)$ in modulus. Integration from $u=0$ gives $.99<\sigma<1.01$ and $(1-\sigma)_+\le.208|u|$. As $1.48\cdot.208<.31$, the precise region in the assumed packet theorem covers both sides.

For $E=\log|z-i|-\Re D(W)$ the [previous expansion](../README.md#off-axis-estimates) still applies. In particular with $f=\log(1-\xi)+\xi$ one has
$$
 |f''|\le\frac{|\xi\xi''|}{1-|\xi|}+\frac{|\xi'|^2}{(1-|\xi|)^2}
 \le \frac{2\pi^2 T_*^2}{(1-T_*)^2}.
$$
The other logarithm uses $|2W-1|<5$ and the $D$ remainder derivative has denominator $1-\xi^2$. Substituting these into the earlier estimate gives the corrected curvature above. The modulus quotient estimate gives $|\sigma-1|/|z-i|\le.458384 |u|$. Evenness of $E$ and $2(\sigma-\Im z)=|z-i|^2-(\sigma-1)^2$ therefore yield a loss bounded by
$$
 \left(.0045+\frac{.46^2}{2(1-(.46\cdot.04)^2)}\right)u^2\le.111u^2 .
$$
Also $|z-i|\le(1+5T_*)/(Y_0(1-T_*))<1$. The requisite tilt multiplier $.111A/(c(\pi\cdot.99999)^2)$ is below $14.867$. Using $\Re j=\Re\zeta-X\le A/\cosh(\pi Y)-X$, the bound on $J$ covers the full loss after multiplication by $X$. Equality of the rational real part to zero handles $X=0$ directly.

## Tilt signs and derivatives

On $0\le\Re w\le 1$ the lower detour bound comes from $J>0$ and $\Re j\ge0$, the upper bound from the loss comparison. The straight banks have $\Re U=c/\cosh(\pi Y)$ and the original verticals have $\Re U=0$. As $|\Im w|\to\infty$, $\zeta\to0$, $a^2\to-1$ and $j=\zeta-a$. The paired rational functions have purely imaginary limiting values, uniformly away from their poles. The harmonic maximum and minimum principles on truncations thus give $0\le\Re U\le c/A$ on the retained domain between the original verticals.

On $-2b\le\Re w<0$, $\Re a<0$ by continuation from the real segment. At heights above $1.5$ in absolute value, $|\tan(\pi\Re w)|<.00005<\tanh(\pi|\Im w|)$ implies $|\Im a|\ge1$. Else $|a|^2>(412/56)^2-1>49$. Thus $|a\pm iB|>T$ by $B+T<1$ in the first case and the reverse triangle inequality in the second. Both $S_\pm$ in the formula are positive, and $\Re U\le0$ by $\Re j\le0$. These upper bounds are sufficient above the central rectangle, since the descent estimates there only require an upper bound on $\Re U(w)$ and a lower bound at the real saddle.

For $h=T\pm iB$ write $k=1+h^2$, $l=1-h^2$. The summand $vR/(1-kv^2)$ is regular at zero, odd there, and has derivative $(1-lv^2)/(R(1-kv^2)^2)$. Consequently the slope factor relative to $j$ is $1+4\sum d=1.0938036$. At real $v$ with $v^2\le H=.000006$ one has $|1-lv^2|\le1$ by $\Re l>1$ and $|l|^2H<2$. The denominator differs from one by at most $H+(2+H)H$ since $|k|<1$ and $1-R\le H$. Thus the derivative differs from one by at most
$$
 \frac{(1.345+3+H)H}{(1-H)^{5/2}}<.000027.
$$
This verifies positivity in real part. Its modulus is at most $(1-v^2)^{-5/2}$, and the normalized derivative $2/(R(1+R))$ of $j$ obeys the same bound. The factor $|\cos(\pi s)|\le1-\sin^2(\pi s)/2\le(1-v^2)^3$ therefore gives $|U'(s)|\le b$ with the required sign. At $1-s\le.0001$ in $[0,1]$ the $j$ term alone supplies the $.9b$ lower bound on $-U'$.

At complex heights up to $1.5$, the derivative factor is at most $(1+1.345e)/(1-e)^{5/2}$ for $e=(55.67/412)^2$. Including the cosine gives $59.727b$, or $2.790b$ for heights up to $.51$. Thus all Cauchy derivative estimates from the [crossing audit](../README.md#crossing-and-the-smaller-dimension) hold. Up to height $1.95$, $|v|<.56$ gives $|vR/(1-kv^2)|<1$, hence $|U|\le(c/A)(1+2\sum d)<.0012$ on the central disks.

## Crossing and exponent

The assumed packet is valid for real $M\ge1$, squared gap at least $.6366$, $m\ge10^{12}$, including half-integers. Joint normalization gives $M=1$, and under the contrary gap assumption $q\ge q_0$ we have $q_0>(2/\pi)(1-b)>.6366$. By conjugation and subtraction of the diagonal the bank packet cost is at most $60+1<m^2$. The new tilt plus the $D$ exponent has been covered by the packet cost inequality. In the [a55 crossing](../../a55/crossing.md), the rational penalty has nonpositive real part and the linear one contributes at most $-.46\cdot1.25 b^{3/2}$ on the new arcs, at most $-.625 b^{3/2}$ on the straight banks.

Each new path has $a$-length at most $.55+2\cdot.2334$. Since $|dw/da|\le |a|/(\pi Q\tanh(\pi Y))<.3$, the image length is less than one. Its distance to the reconstruction pole is greater than one. The [four-detour transfer](../../a55/detour.md#transfer-and-arithmetic-review) uses the bound
$$
 10m^2 e^{-m(.04-1.44\sqrt b)b^{3/2}}<.001 b .
$$
This passes already at $m=10^{12}$ and the left side decreases thereafter by differentiation. All low-energy deformations stay below $1.9$ in absolute height, clear of the deleted sets. The real minimum, displaced edge, saddle kernel and reconstruction arguments use only the tilt properties verified above.

Numerically $3.15478168466425\cdot10^{-6}<b<3.15478168466426\cdot10^{-6}$ and $\tau=mb^2>9.9526$. With $\eta=3.65\sqrt b+112b+(3.35+\tfrac12\log\tau)/\tau$ one has $2b<\eta<.94$ and $\eta$ decreases with $m$. Applying the [finite Gaussian to density conversion](../../a15/slit.md#consequences),
$$
 -\frac{\log_2\Delta_n}{n}\ge\frac{\log(2\pi)-1-\log(1-(1-\eta)b)}{2\log 2}
 \ge \beta+\frac{(1-\eta)b}{2\log 2}.
$$
The integer enclosures in [replay.log](replay.log) verify each published lower bound on the second summand and $\beta=0.60440054429167\ldots$. The endpoint $m=10^{15}$ gives a margin over $.6044028$ exceeding $2.60974\cdot10^{-9}$, proving the strict statement for all $n\ge2\cdot10^{15}$.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for f in polygon check
do
    taskset -c 18 venv/bin/python -B sprint/a59/paired/$f.py
done
~~~
