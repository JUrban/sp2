# Two packet improvements

The [product correction](product.md) gives the stronger result using the sheared Laguerre construction, covering unit-circle ratios from $2.070$ with a finite packing gain of $1.62355\cdot10^{-6}$ from dimension $2\cdot10^{14}$. The [optional numerical search](search.py) produces the polynomial parameters. The exact verifiers use only python-flint.

## Breaking the original absolute packet determinant threshold with Hermite overlaps

For every integer $n=2m\ge 2\cdot10^{24}$, the [localized contour theorem](../lead/exponent/finite.md) gives
$$
 -\frac{\log_2\Delta_n}{n}\ge\frac12\log_2(2\pi/e)+
 \begin{cases}
 7.5907\cdot10^{-11} & n\ge 2\cdot10^{24},\\
 7.6055\cdot10^{-11} & n\ge 10^{27}
 \end{cases}
$$
using the second line of this table. The first line is an alternative using only the classical spherical-code bound and gives $5.5673\cdot10^{-11}$ throughout, or $5.5871\cdot10^{-11}$ for $n\ge10^{27}$.

| minimum scaled squared separation $q$ | minimum packet ratio $D$ | slit height $Y_0$ | shell estimate |
|---|---|---|---|
| $.6366$ | $3.75$ | $3.8154$ | [classical](../a15/radial.md) |
| $.6366197$ | $3.70$ | $3.7663$ | [one-row and classical](../a14/one_row.md) |

Here we prove the needed packet estimate. Both ratios are below $\sqrt{15}$. The [absolute overlap obstruction](../a04/limits.md#a-density-lower-bound-for-the-absolute-four-point-sum) is avoided by retaining phases in a positive semidefinite comparison with Hermite packets. Their degrees are chosen by a cubic generating function. For short differences of displacements, this allows concentration at the same Gaussian radius as in the original packet argument. For long differences it gives an exponential gain.

## Notation and claim

Take any finite nonempty family of $N$ points in $\mathbb R^{2m}$ with scaled squared separation at least the $q$ shown and real Gaussian operator bounds $\|K_u\|_{2\to2}\le1+u^{-m}$ for every $u>0$, as in [the finite normalization](../a15/slit.md#normalization-and-packets). Write $|v|^2=(\pi/m)\|v\|^2$ and $K_u(v)=e^{-mu|v|^2}$. Use the packets of [the lead](../lead/exponent/arc.md#the-unit-circle) and [the four-point coordinates](../a14/duplicate.md#setup). In particular $z=a+ib$ is on the unit circle in the open first quadrant, $D=b/a$,
$$
 t=1/D,\quad h=\sqrt{1+D^2}/4,\quad \ell=4h-D,\quad C=(D-t)/4,
$$
$$
 P=X_i-X_j,\quad Q=X_k-X_l,\quad V=X_i-X_k,\quad W=X_j-X_l,\quad
 A=(P+Q)/2,\quad B=(V+W)/2,\quad G=P-Q=V-W.
$$
Write
$$
 R=t|A|^2+D|G|^2/4,\qquad
 E=R+\ell(|V|^2+|W|^2)/2=t|A|^2+\ell|B|^2+h|G|^2.
$$
The Gaussian packet $H$ is a sum indexed by $(i,k)$, with coefficient $K_{\ell/2}(V)$, center $V$, frequency $(X_i+X_k)/2$ and width $D/2$. Its complex Gram entries including coefficients have absolute values $D^{-m}e^{-mE}$. We prove
$$
 \|H\|_2^2\le 10^5m^2 N\ell^{-m}. \tag{1}
$$
The same upper bound multiplied by $(2d)^4$ holds if each term is weighted by $u_i u_k$ with $0\le u_i\le 2d$.

## A positive semidefinite comparison

For each integer $k\ge0$, multiplying the unweighted complex Gram matrix entrywise by the ordinary Laguerre polynomial $L_k^{(2m-1)}(2mR)$ gives a positive semidefinite matrix. To see this, use the probabilists' Hermite polynomials $H_j(x)=\mathbb E(x+iU)^j$ for $U$ a standard real normal. Their identity
$$
 \sum_{j\ge0}\frac{v^j}{j!}H_j(x)H_j(y)
 =(1-v^2)^{-1/2}
 \exp\left(\frac{2vxy-v^2(x^2+y^2)}{2(1-v^2)}\right)
$$
follows by integrating $\exp(v(x+iU)(y+iU'))$ for independent normals, first near $v=0$. Multiply the packet at center $V$ in the integration variable $p$ by
$\prod_d H_{\alpha_d}(\sqrt{2\pi D}(p-V)_d)/\sqrt{\alpha_d!}$
using one multi-index $\alpha$ throughout each Gram matrix. Sum the matrices with coefficients $v^{|\alpha|}$. In the overlap integral before modulation, the preceding identity changes the product of Gaussian factors into
$$
 (1-v^2)^{-m}
 \exp\left[-\pi D\frac{1-v}{1+v}\|p-B\|^2
  -\frac{\pi D}4\frac{1+v}{1-v}\|G\|^2\right].
$$
After integrating with modulation $e^{2\pi i A\cdot p}$, the phase is unchanged and the ratio to the original entry is
$$
 (1-v)^{-2m}\exp(-2mRv/(1-v))=\sum_{k\ge0} L_k^{(2m-1)}(2mR)v^k .
$$
Coefficient comparison is valid by differentiation near zero under Gaussian domination. The degree-$k$ matrix is a finite sum of Gram matrices. This proves the assertion, including $k=0$ giving the original matrix.

Put $\lambda=5$, $r=.33$, $\epsilon=.06$, and define a real multiplier
$$
 \begin{split}
 \Phi(v,w;R)&=-2\log(1-v)-2Rv/(1-v)-2vw+\epsilon w^3,\\
 M(R)&=\frac{2\lambda m}{\pi(1-e^{-2m\lambda r^2})}
 \int_{|v|\le r} e^{m\Phi(v,\lambda\bar v;R)}\,dA(v).
 \end{split} \tag{2}
$$
Here $dA$ is plane area and the logarithm is zero at $v=0$. Expand the Laguerre series and $\exp(m\epsilon\lambda^3\bar v^3)$, uniformly absolutely on the disk for each $R$. Angular integration leaves a nonnegative coefficient at each Laguerre degree divisible by three, zero otherwise. The coefficient at degree zero equals one by the prefactor. Consequently the original complex Gram matrix is dominated in positive semidefinite order by the matrix multiplied entrywise by $M(R)$. Taking absolute values at this point gives
$$
 \|H\|_2^2\le D^{-m}\sum_{ijkl} |M(R)|e^{-mE}. \tag{3}
$$
The same step gives the claimed factor for weights. No absolute comparison is used before the positive semidefinite inequality.

## Bounds for the multiplier

Write $\alpha=.2106$. We have $|M(R)|\le 100m\exp(mU)$ with the following choices of $U$.

| Range | $U$ |
|---|---|
| $0\le R\le1$ | $.24(1-R)^2$ |
| $1\le R\le2.5$ | $\min(0,\alpha-.14R)$ |
| $2.5\le R\le3.35$ | $.3R-.873$ |
| $3.35\le R$ | $.5R-1.545$ |

To prove this, use the closed holomorphic two-form $e^{m\Phi}dv\wedge dw$ on $|v|<1$. On the disk of (2) its differential factor pulls back to $-2i\lambda\,dA$. Translate the disk to $(v,w)=(\zeta+u,\lambda\bar\zeta+s)$ for real $u,s$, and include the cylinder $(\zeta+\theta u,\lambda\bar\zeta+\theta s)$ over $|\zeta|=r$, $0\le\theta\le1$, by Stokes' theorem. In all shifts $0\le u\le.1$ and $|s|\le1$. With angle and $\theta$ as parameters, the absolute Jacobian on the cylinder is at most $r(|s|+\lambda u)$. Thus an upper bound $U$ on $\Re\Phi$ on the translated disk and the cylinder gives the stated estimate, since the total absolute differential area is bounded by $2\lambda\pi r^2+2\pi r(1+\lambda/10)$ and the prefactor after dividing by $2\lambda$ is less than $m$.

For $R\le1$ take no shift. The degree two and higher terms of $-2\log(1-v)-2Rv/(1-v)$ have coefficients of absolute value at most 2, so $\Re\Phi\le2(1-R)|v|-(10-2/(1-r)-\epsilon\lambda^3 r)|v|^2$. The quadratic coefficient in parentheses exceeds $4.5$, which proves the first bound.

For $1\le R\le1.4$, take $u=0$ and $s=1-R=-d$. Now the degree two and higher terms have coefficients bounded in absolute value by $2.8$. On the disk at shift $\theta$ this gives
$$
 \Re\Phi\le-\epsilon\theta^3d^3+
 [2(1-\theta)d+3\epsilon\lambda\theta^2d^2]|\zeta|-
 [10-2.8/(1-r)-\epsilon\lambda^2(3\theta d+\lambda r)]|\zeta|^2.
$$
The last bracket is at least $1.54$. At $\theta=1$ the linear term against this quadratic costs at most $.9^2 d^4/(4\cdot1.54)\le.06d^3$. For the cylinder discard the negative constant. The remaining upper bound at $|\zeta|=r$ is convex in $\theta$ and negative at both endpoints for $d\le.4$. This proves $U=0$ here.

For larger $R$ take the following shifts, verified by [cert.py](cert.py) with [output](cert.log).

| $R$ | $u$ | $s$ |
|---|---|---|
| $[1.4,1.5]$ | $.02$ | $-.5$ |
| $[1.5,1.64]$ | $.05$ | $-.7$ |
| $[1.64,1.73]$ | $.07$ | $-.85$ |
| $[1.73,2.5]$ | $.10$ | $-1$ |
| $[2.5,3.35]$ | $.10$ | $-1$ |

For fixed shift it suffices to check interval endpoints because $\Re\Phi$ is affine in $R$ and the desired upper bound on each interval is concave. The last shift continues to infinity, since $\partial_R\Re\Phi=-2\Re(v/(1-v))\le 2r/(1+r)<.5$ whenever $v$ is in the disk of radius $r$ translated by a nonnegative real number up to $.1$. Indeed first maximize at fixed $\Re v$ by increasing $(\Im v)^2$, then on that circle the maximum is at the left endpoint since the circle lies to the left of 1.

For the interval check put $x=\Re\zeta$, $y=\Im\zeta$, $a=x+\theta u$, $c=\lambda x+\theta s$, $B=y^2$, $L=1-a$, $\delta=L^2+B$. The real part being bounded is
$$
 -\log\delta+2R(1-L/\delta)-2(ac+\lambda B)+\epsilon c(c^2-3\lambda^2 B).
$$
On the translated disk take $\theta=1$, $y\ge0$ by symmetry. On the cylinder substitute $B=r^2-x^2$ with free $\theta$. The script bisects rectangles in both coordinates, dropping boxes disjoint from the disk. In each retained box it adds to the center value the two half-widths times upper bounds for the corresponding absolute derivatives over the box, using 128-bit Arb intervals.

## Summation

For any $d>-1$ the form $E+dR$ has parameters
$$
 t_d=(1+d)t,\qquad h_d=h+dD/4,\qquad C_d=(1+d)C
$$
with $\ell$ unchanged. Throughout we use $t_d,\ell\le1$. For $d=0$ and for all $0\le d\le .5$, the short part $|G|^2\le.6$ satisfies
$$
 \sum_{\rm short}e^{-m(E+dR)}\le 8N(t_d\ell)^{-m}. \tag{4}
$$
Indeed, the short shell check below gives $\sum_{|X_i-p|^2\le.6}K_{C_d}(X_i-p)\le2$ for every shift $p$. Replace the geometric mean of $K_{t_d}(P)$ and $K_{t_d}(Q)$ by the arithmetic mean, use symmetry and Schur's test in $k,l$, then the real Gaussian operators at $t_d,\ell$ as in [the short part of the four-point argument](../a14/duplicate.md#easy-regions-of-the-sum). Without the restriction the same proof with [the two-copy bound](../lead/exponent/arc.md#the-two-copy-inequality) at $C_d$ gives $8N(t_d\ell\min(C_d,1))^{-m}$ also for negative $d$.

On $R\le1$ subdivide $1-R$ into at most $2m$ intervals of length $1/(2m)$. For an interval with lower endpoint $x$ take $d=x/2$. Then
$$
 .24(1-R)^2-d(1-R)+d-\log(1+d)
 \le .24x^2+.24/m-.5x^2+.125x^2\le .24/m.
$$
Here $(1-R)^2-x^2\le1/m$. Thus (4) absorbs the multiplier on each interval with cost at most $100m e^{.24}$. For $1\le R\le2.5$ the short part uses $d=0$. For $R\in[2.5,3.35]$ and $R\ge3.35$ use the unrestricted comparison with $d=-.3,-.5$ respectively. The corresponding products $(1+d)\min(C_d,1)$ exceed $e^{-.873+.004}$ and $e^{-1.545+.004}$ by [radial.py](radial.py). This covers both tails regardless of $G$.

For $|G|^2\ge.6$ and $R\le2.5$ we have $R\ge.6D/4>.5$, so the bound $U\le\alpha-.14R$ holds even below 1 by the first line of the table. Take $d=.14$ and put $\beta=h_d+(t_d+\ell)/4$. The long shell check below gives, uniformly in $p$,
$$
 \sum_{|X_i-p|^2\ge.49} K_\beta(X_i-p)
 \le \left(\frac{(1+d)h_d}{\beta}\right)^m e^{-m(\alpha+.0001)}. \tag{5}
$$
Choose a corner as follows. The half-gradient of $E+dR$ at $i$ is $q_i=h_dG+(t_d A+\ell B)/2$. Its squared norm averaged over the four row and column flips of the array $(\begin{smallmatrix} i&j\\k&l\end{smallmatrix})$ is at least $h_d^2|G|^2$ by the distinct signs of the three modes. Thus some flip gives $|q_i|^2/\beta^2\ge.6 h_d^2/\beta^2>.49$. All restrictions and the form are invariant under these flips. Pay a factor four and restrict to that last inequality for $i$.

Complete the square as $E+dR=M_3+|q_i|^2/\beta$. Here $M_3$ is independent of $i$ and $q_i/\beta=X_i-p$ for $p$ depending on the others, so (5) applies. In the successive differences for $(j,l,k)$, the remaining form $M_3$ is bounded above by the diagonal form with coefficients $\ell,t_d$ by setting $G=0$ before minimizing. Its determinant is $t_d\ell h_d/\beta$, by the unit determinant change of variables to $A,B,G$ followed by eliminating $i$. Therefore the [path estimate](../a14/duplicate.md#two-tools) gives
$$
 \sum_{jlk}e^{-mM_3}\le4N(t_d\ell h_d/\beta)^{-m}.
$$
Together this bounds the long contribution in (3), before the factor $D^{-m}$, by $1600mN(t\ell)^{-m}e^{-.0001m}$. Adding all the preceding estimates proves (1).

## Shell checks and transfer

For either line of the theorem let $D_0$ be its endpoint. The quantities $C,\beta,h_d/\beta$ used in the shell estimates are increasing with $D\ge D_0$. For $d=.14$ this follows from $4\beta=2\sqrt{1+D^2}-.86D+1.14/D$ and the decrease of $t_d+\ell$. Hence it suffices to check the short bound and (5) at $D_0$. The needed estimates on $C$, $.6 h_d^2/\beta^2$ and the tail costs are checked there as well.

The [directed comparisons](radial.py) and [output](radial.log) cover $[.15,.6]$ and $[.49,4]$ with intervals $[l,L]$ satisfying
$$
 C l-B(L)>.0002,\qquad
 \beta l-B(L)>\alpha-\log((1+d)h_d/\beta)+.0002
$$
respectively. Here $B(L)$ is the hemisphere-lift exponent from [the finite classical estimate](../a15/radial.md) with $c=\max(0,1-q/(2L))$. In the second theorem line only, at upper endpoints in $[.54,1.01]$ the script also uses the smaller value when available from [the one-row estimate](../a14/one_row.md#shell-rate), checking its scalar hypotheses at each such endpoint. A common error $10^{-7}$ and the displayed numbers of intervals leave ample room for the asserted margins. At most one point lies at squared radius below $.15$ by separation. Beyond 4 use the [shifted Gaussian estimate](../a04/weighted.md#dyadic-decomposition-and-summation) at $.75$, giving $(1+(2/.75)^m)e^{-4m(\beta-.75)}$.

Finally on any dyadic class with $d_0<u_i\le2d_0$, the extra $(2d_0)^4$ in (1) gives a squared norm bound $16\cdot10^5m^2\ell^{-m}\|u_I\|_4^4$. Thus in [the dyadic transfer](../a15/slit.md#normalization-and-packets) the neighbor-class constant 7 can be replaced by $100\sqrt m$, since $(32\cdot10^5)^{1/4}\sqrt2<100$. The $40m+3$ shifts, far classes and diagonal fit in $m^2$ for $m\ge10^{24}$. This gives the normalized packet estimate at the indicated heights by the [midline formula](../a14/slit.md#the-unit-circle), with monotonicity as in [the five-point proof](../a14/duplicate.md#interval-verification-and-transfer). Substitute $c=.318$ and these heights in [the variable-slit theorem](../lead/exponent/finite.md#variable-slit-and-alternative-envelope). The separation check $2(1-b)/\pi>q$ and the stated gains at both dimension thresholds are included in [the replay](radial.log).
