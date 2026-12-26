# Referee audit of the $D_0=2.0315$ rational packet

**Verdict.** I found no gap in [the packet theorem](../../a37/ratio/README.md) at commit e3ab7d486e1d6de51c6249137efc75f0e989415b. This includes [the positivity argument](../../a37/ratio/positivity.md), the finite caps and the two-sided transfer. I checked the following exact scope. In the notation of the packet theorem, $n=2m$ is an integer, $m\ge10^{12}$, the scaled squared separation is at least $.636615$, $M\ge1$ satisfies $\|A_t\|_{2\to2}\le M(1+t^{-m})$ for all $t>0$, and $\Re z,\Im z>0$. Then
$$
 .99\le \sigma=|z|\le 1.01,\qquad
 D=\frac{\Im z}{\Re z}\ge 2.0315+1.23(1-\sigma)_+
 \ \Longrightarrow\
 [2(\sigma-\Im z)]^{m/2}\|A_z\|_{2\to2}\le300M .
$$
Two details matter for reuse. The nonclassical caps use $.636615$ even though the classical rows use $.6366$. Recompute the first coefficient from the derivative equation before rounding any signed exponent upward. Its corrected value starts with $.06730578572628$, which differs from the literal first row by more than the rounding allowance.

The [secant refinement audit](secant/README.md) checks the subsequent threshold $2.031$ separately.

## Numerical verification

All five original scripts ran successfully, with output matching the committed logs. See [replay.log](replay.log). I also wrote a separate verification using exact fractions and 128-bit Arb/Acb intervals with python-flint 0.9.0. It reads only literal data from the original directory. [witness.py](witness.py) records the subdivision depth and numerator of $h_0=j/5000$ from each successful transfer test. The subdivision widths and all inequalities are rechecked directly with no floating-point search. From the repository root,

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for k in params angles radial transfer
do
    taskset -c 14 venv/bin/python -B sprint/a20/ratio/$k.py || exit 1
done
~~~

The [new output](check.log) includes 6692 angular rectangles, 494 curvature cells, 3665 Fourier intervals, all 761 caps and the 149 finite long ranges plus the infinite tail. The table gives conservative lower bounds on the **excess margin** after paying the indicated requirement.

| Test | Requirement already paid | Excess margin |
|---|---:|---:|
| Classical spectral | $10^{-9}$ | $8.65\cdot10^{-8}$ |
| Classical entropy | $10^{-9}$ | $1.23\cdot10^{-6}$ |
| Orthogonal-group spectral | $10^{-9}$ | $2.50\cdot10^{-7}$ |
| Orthogonal-group entropy | $10^{-9}$ | $1.86\cdot10^{-8}$ |
| Direct short | $.001$ | $.00587$ |
| Short cap intervals | $.001$ | $.01544$ |
| Direct residual | $10^{-6}$ | $.02211$ |
| Finite residual caps | $10^{-6}$ | $9.15\cdot10^{-7}$ |
| Final residual cap | $10^{-6}$ | $1.10\cdot10^{-7}$ |

The smallest final-cap excess occurs for $[1.570,1.585]$, $h_0=3170/5000$. The smallest finite-cap excess is on $[1.210,1.224]$ at cap radius $.882$ in the squared-radius convention. The numbers are certified upper-bound tests. They do not measure optimality of the method.

## Radial inversion

Write $p=.4995$ for the pole and $N=dm$, $d=1.999999$. [params.py](params.py) solves the first-coefficient equation exactly over the rationals. Since $0\le \lceil Nc_j\rceil/N-c_j<1/N$, adding independent intervals $[0,1/(d\,10^{12})]$ covers all roundings including negative entries. There are 208 positive entries, nine negative entries for conjugate pairs with real part below $p$, and the negative real factor $-\alpha$. The total degree of the rational correction is $2\sum N_j\in(.07N,.09N)$ in the sense of degree at infinity.

Let $Z=1+a/d$. A polynomial term $Z^k$ times $Z^{-N}$ is the Laplace transform with kernel $e^{-mat}$ of the gamma density with shape $N-k$ and rate $N$. A proper fraction term $Z^{-N}(Z-2w)^{-k}$ gives the stated convolution since the shifted gamma factor transforms to $(1+(a-2dw)/d)^{-k}$. Every shift has $\Re w\le p<1/2$. This gives absolute integrability on each required line and continuity of the signed density for $t>0$. The transform decays faster than $|\Im a|^{-.91N}$ at infinity there, so pointwise inversion is justified. Integer powers on the quadratics avoid any branch choices at the zeros. $Z^{-N}$ uses the right half-plane logarithm and permits odd $n$.

At the saddle set $x=(r-p)/r$ and $\zeta_j=a_j+i b_j$. The combination $1-rJ'(r)$ tends to $+\infty$ at $p$ because the real-pole contribution to $J'$ is $-2\alpha/(r-p)$. Its limit at infinity is finite, proving existence for each $t>0$. The substitution $Z=2r(1+i x\theta)$ contributes the factor $2Nrx$ to the inversion. The first log derivative vanishes by $2rt=1-rJ'(r)$. The second is $-\beta$ with the sign given in the proof.

For $r-p\le .0001$ the small factor $x$ must be retained. The bound for $J+N^{-1}\log x$ comes from replacing $N$ only in the latter term by its minimum and using the upper endpoint of $r-p$ for the two resulting negative logarithms with their respective signs. [radial.py](radial.py) verifies this bound. For $.4996\le r\le 10$ outside the central interval about $.5$, it checks $J>0$ using
$$
 J'(r)=2\sum_j\nu_j\Re\frac1{r-\zeta_j}.
$$
Above 10 it checks $rJ'(r)>0$ in $1/r$. On the central interval $J''>.5$ and $|J'(.5)|<5000/N$ give $J\ge-5000^2/N^2$ by completing the square. Since $\log x>-9$ in the latter regions this gives $NJ+\log x\ge-10$.

For curvature the independent calculation uses $P_j=px/(p-\zeta_j(1-x))$ on the whole compact interval $0\le x\le1$ for nonreal roots, and $P_0=1$. The bound $|P_j|\le\sqrt{1+((a_j-p)/b_j)^2}<18$ is Cauchy–Schwarz. On $|\theta|\le15000/\sqrt N$, each third derivative denominator costs less than two. The two verified bounds on $2W$ therefore imply the stated quadratic and cubic errors after scaling by $\sqrt{N\beta}$. In particular the entire region $|v|\le10$ is central. On $|v|\le1$ the real part exceeds $.6$, and up to 10 it stays positive. The inner tail costs at most $e^{-30}/3$ in $dv$. The outer two bounds follow from $\log(1+y)\ge y/2$ for $0\le y\le1$ and $1+y^2\ge2y$ for $y\ge1$, using (3) below. All tail tests hold at the minimum $N$ and remain valid for larger $N$.

The inversion integral is thus at least $.1/\sqrt N$ in $d\theta/(2\pi)$. Dividing by the comparison gamma density gives the lower bound
$$
 .1\sqrt N\,\Gamma(N)N^{-N}s^{1-N}e^{Ns+NJ+\log x},\qquad s=2rt .
$$
The minimum of $s^{1-N}e^{Ns}$ occurs at $s=1-1/N$ and exceeds $e^{N-1}$. The Stirling lower bound gives more than $10^{-6}$ for the displayed expression. The reciprocal cost follows by integrating the quotient of gamma densities with shape and rate pairs $(m,m)$ and $(N,N)$. The residual shape and rate $2m-N$ are positive. Stirling's formula with upper log error $1/(12a)$ at argument $a$ gives the quotient below 1000, hence $\int p_c^2/p\le10^9$.

## Independent angular check of (3)

For $u=x\theta$, $s=u^2/(1+u^2)$ put $z_j=p/(p-\zeta_j(1-x))$. The exact identity
$$
 |(1+iuz_j)(1+iu\bar z_j)|^2=|1+u^2z_j^2|^2
$$
gives $q_j=|1+sL_j|^2$, $L_j=z_j^2-1$. The real factor gives $q_0=(1+s(x^{-2}-1))^2$. The desired bound $|U|\le(1+\theta^2)^{-N\epsilon/2}$ at $\epsilon=5\cdot10^{-7}$ is therefore equivalent away from zeros to
$$
 \sum_{j\ne0}\nu_j\log q_j + (1-2\sum_j\nu_j-\epsilon)\log(1-s)
 -(2\alpha-\epsilon)\log(1+s(x^{-2}-1))\le0 .
$$
A zero of a positive factor is harmless. There is no negative-factor zero for $r>p$.

The original angular checker uses second-order real Taylor errors for negative weights. Its signs and both endpoint cases agree with the formulas. The independent [angles.py](angles.py) instead uses the lower bound
$$
 \log q\ \ge\ \log z+(q-z)/z-(q-z)^2/(zq)
$$
from $\log(z/q)\le z/q-1$. For each rectangle take the reference $z=q_j(x_0,t)$ with $x_0$ the center, $t$ the midpoint in $s$ or 0 on a cell starting at zero. Positive factors use the usual upper tangent, with an arbitrary positive reference when close to a root.

Write $q_j=1+a_js+b_js^2$ locally, with $a_j=2\Re L_j$, $b_j=|L_j|^2$. Enclose the derivatives over the horizontal interval by $L_j'=-2\zeta_j z_j^3/p$. The summed linearization in $q_j$ has variation in $x$ at most
$$
 R s\left|\sum_j (\nu_j/z)(a_j'+s b_j')\right|
$$
with interval evaluation, horizontal radius $R$, and each reference specific to its term. For a negative factor use
$$
 |q_j-z|\le |s-t|\,|a_j(x_0)+(s+t)b_j(x_0)|+Rs\,|a_j'+s b_j'|.
$$
Enclose the right side by $\Delta$ and use $q_j\ge z-\Delta>0$ in the reciprocal error. When $t=0$ factor out $s$ first, so that the reciprocal error is bounded by a constant times $s^2$. The pole contribution increases with $x$ and is convex in $s$. Bound it by its chord at the rightmost $x$. For $t=0$, division by $s$ now leaves an affine bound, with exact equality at $s=0$ before division. On other cells the possibly concave quadratic costs at most its negative coefficient part times the squared half-width above its chord. Endpoint tests cover the full rectangles. The checker uses only dyadic subdivisions and directed arithmetic.

## Fourier lines and cap counts

The Gaussian Fourier identity follows by integrating $p(y)$ first or last, using the polar Jacobian $m^mR^{m-1}/\Gamma(m)$. The normalized quadratic factors in $\mathcal M(c/w)$ become products $(1-W_j/w)(1-\bar W_j/w)$, so there is no missing constant in the logarithmic formula. The original chord error uses $|(\log|w-W|)''|\le |w-W|^{-2}$ along vertical lines. The independent proof in [radial.py](radial.py) uses midpoint value plus half-width times the absolute summed slope, plus half the squared half-width times the summed second derivative bounds. Positive terms near a zero are first frozen at an upper bound on the cell. The vertical tail uses $\mathcal M(0)=1$ and positivity. The inversion prefactor is at most $3R\sqrt m\,e^{-m(1+\log R)}/(2\pi)$, giving the factor 40 on $.15\le R\le6$. For $R\ge6$ the change $w=(1+iy)/R$ cancels every power of $R$. The independent check uses 100 intervals through 4 and $|y|^{-m}$ beyond 4.

For the caps I checked [the classical argument](../../a51/README.md) and [the Casimir compression and trace proof](../../a26/three.md) with one, two or three nonzero rows, using the standard spherical harmonic, Weyl and Casimir formulas there. The classical sine test is on positive degrees since $(30000+2)/N'<1.6\cdot10^{-8}<a$. The harmonic recurrence and positive kernel product give the displayed dimension cost in that proof. For the other rows, $N'=2m+1$ and $(2w+10)/N'<\eta$ give strict interlacing even at the ends of the grids. The stable vector tensor rules add or remove a box in any of the $r$ rows, or add a new row. The reverse rule after compression cannot include the new row by branching. Taking the Casimir differences gives
$$
 \lambda_i-i+1,\quad-\lambda_i-N'+i+1,\quad-r
 \qquad\text{and after compression}\qquad
 \mu_i-i,\quad-\mu_i-N'+i+1.
$$
This includes both parities since the last weights vanish far above the nonzero rows. The cofactor formula gives the residue products. [transfer.py](transfer.py) forms their lower bounds with exact rationals, using $\eta$ on each difference. The product sine vector gives the required symmetric eigenvalue lower bound. Pairing reverse edges with the positive left Perron vector bounds the directed eigenvalue below by that value. In the trace proof the $U$ blocks for a fixed output are orthogonal by inequivalence, and their squared norms on each input sum to one by the left Perron equation. Their contraction with $x\otimes P_x$ gives the square root of that eigenvalue times $P_x$. This proves the claimed code inequality.

For the Weyl dimensions, each lower pair correction is at least $1/2$ since $\mu_i\ge2\mu_j$ for $i<j$. The smallest entropy input satisfies $b_r-1/N'>5\cdot10^{-7}$ so $H'<15$ there. Each binomial denominator harmonic bound thus loses at most 24 in its exponent and a factor $2N'$ at the mode. The prefactor $8(2N')^3w^3e^{72+3}/10^{-9}$ fits inside $10^{80}(N')^3<e^{10^{-9}m}$ at the threshold, with the latter comparison improving thereafter.

Hemisphere lift preserves the lower distance bound. For a larger ball of squared radius $y$, lift to the larger sphere and keep a randomly oriented cap of cosine $\sqrt{1-x/y}$. It lies in an ambient ball of squared radius $x$ centered along the cap axis. Project this ball back onto the **original** point space, recovering the original points with their original separation. Cap probability at least $(x/y)^m/(4m)$ gives the extension used in the theorem.

## Residual and operator

The short sum uses disjointness up to squared radius $.15$, then the first count and convexity, then partial summation through $.45$. For each long interval the envelope exponent after multiplying by $e^{mCR}$ is convex in $R$. On each residual cap interval ending at $y$, the exponent from counting and the Gaussian is bounded by $e_j-\log\kappa-I_-(\kappa y)$. This is the maximum after enlarging the interval to $(0,y]$. The infinite last interval uses $\int_0^\infty m e^{m(1+\log t-t)}dt\le2m+2$ by splitting at 2. Including the direct count gives prefactor $1+760\cdot4m(1+2m)+4m(2m+2)<10^4m^2$. The static witness check covers the entire interval $[.45,6]$ with exact rational endpoints, then the tail at $C=0$.

For $\sigma\ge1$ the two monotone comparisons of $\kappa$ and $\kappa/h$ hold as printed. For $\sigma<1$, $g\le g_0$ and $h\ge h_0$ by the derivative lower bound $D_0/R_{D_0}>.897$. First decrease $h$ to $h_0$ at fixed $g$ to enlarge the truncated sum and its prefactor at the same center. With $\kappa'=h_0+g\le\kappa_0$, every rate in (4) can only decrease since the direct term has derivative $1/\kappa'+p h_0^2/(\kappa')^2$ and $I_-$ is nonincreasing. Uniformity over centers justifies this replacement even when the completed-square center depends on the original parameters.

In [the two-sided shear](../../lead/spectral/packet.md) the mixed width is $\sigma R_D/2$ and the center is $DV/R_D$. The remaining coefficient on $V$ is $L(1+D/R_D)/2=\sigma/(2R_D)$. This gives the stated mixed product for complex weights. The $F$ norm uses $\sigma^2/L>1$. In the absolute $H$ overlap the correction to $\gamma$ is $(\sigma^2-1)/4$, giving $\delta$. Both are nonnegative for the full ratio range. The short Schur cost is less than 3 in the chosen units.

For the long sum average the weights over the two diagonals, retaining $|u_j u_k|^2$ by symmetry. Completion of the square in $G$ gives residual $G-(P+LV)/(2\kappa)$. The half-turn sends $P,V$ to $G-P,G-V$ and leaves $G$ fixed, so the two residuals average to $(h/\kappa)G$. Paying a factor two to retain the larger-radius condition on one residual is valid. The remaining matrix is a rank-one subtraction from $\operatorname{diag}(1,L)$ with determinant $Lh/\kappa>0$. For this matrix $B$ and ordinary path coordinates $Z$, averaging
$e^{-\pi\|Z-W\|^2+\pi\|W\|^2}$ with $W=(I-B)^{1/2}g$ and $g$ of density $e^{-\pi\|g\|^2}$ gives $e^{-\pi Z^\top BZ}$. Each translated unit Gaussian costs $2M$ by positivity on two copies, and the remaining exponential moment is $(\det B)^{-m}$. This gives exactly the factor four and residual ratio in the proof. The total long cost is below one. Cauchy–Schwarz yields the fourth-power factor $8\cdot10^9 M^3<300^4 M^4$. Finally $A_z^*=\overline{A_z}$ implies the induced fourth-norm bound controls the Euclidean norm via the spectral radius of $A_z^*A_z$.
