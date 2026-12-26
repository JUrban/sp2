# Product-packet audit from dimension $2\cdot10^{14}$

I found no gap in [a37/product.md](../../a37/product.md) through `d701c4d`, including the threshold change at `f1ef2c2`. The hypotheses are the scaled squared separation $.6366$, $n=2m$ an integer, $m\ge10^{14}$, $M\ge1$, and the real Gaussian norm bound $\|A_c\|\le M(1+c^{-m})$ for every $c>0$. The correction gives $|z-i|^m\|A_z\|_{2\to2}\le10^4M$ for the open first-quadrant unit arc at $D\ge2.070$ with two orthogonal-group caps or $D\ge2.084$ with classical caps alone.

The original a37, a51 and a41 checks passed. The independent [replay](replay.log) below uses the exact rational input from [model.py](../../a37/model.py), rechecks the stationary equation, and evaluates the inequalities again by integer intervals. The root search and its floating-point linear program are unnecessary. This is a mathematical audit with directed arithmetic.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for s in positive fourier caps gains
do
  taskset -c 13 venv/bin/python -B sprint/a52/product/$s.py || exit 1
done
~~~

[The scalar code](scalar.py) uses [our fixed-point arithmetic](../enclose.py) with outward rounding in units $10^{-40}$. To evaluate $\log x$, reduce each endpoint by powers of two to $[1,2]$, then use $2\operatorname{atanh}((x-1)/(x+1))$ with 44 terms, rounding down or up at each step. The omitted series is below $(9/4)3^{-89}<10^{-40}$. The finite gain check also uses Taylor enclosures for cosine. All interval comparisons at a boundary require the claimed strict sign.

## Product positivity

For one triple suppress the index and set $B=b^2$, $w=a^2+B$, $q=(r-a)^2+B$, $s=r/q$ and $d=2r(r-a)/q$. All triples have positive weights and $0<a<1.6$, so $Q(r)\ge1$ for $r\ge3$. At $1/2$ each $Q=1$, and the exact rational sum of logarithmic derivatives vanishes. [positive.py](positive.py) verifies strict convexity of $L$ on $[.498,.502]$ and positivity elsewhere in $[0,3]$ by centered Taylor evaluation with interval second derivatives. This takes 34 subintervals. Each rounding $N_j-c_jm$ lies in $[0,1)$, so
$$
 mJ(r)\ge mL(r)+\sum_j\log\frac{b_j^2}{(1/2-a_j)^2+b_j^2}>-13.767.
$$
I used independent weight intervals $[c_j,c_j+10^{-14}]$ in the remaining checks.

For the angular estimate a useful simplification is
$$
 \frac{|Q(re^{i\theta})|^2}{Q(r)^2}
 =1+uK,\qquad K=4as+4(uw-2B)s^2,\qquad u=1-\cos\theta.
$$
It follows by expanding the two cross terms with $\cos\theta$ and $\cos(2\theta)$. The sign of $d'$ is that of $-ar^2+2wr-aw$, so the extrema of $d$ are $1\pm\sqrt w/b$ at $(w\pm b\sqrt w)/a$. Also $s$ peaks at $\sqrt w$ with value $(a+\sqrt w)/(2B)$. Using $t=r/(1+r)$, we bound each of $s,d$ by its endpoints and these stationary values on each subinterval. This includes $t=1$ by continuity. The maximum of $K$ on the resulting rectangle in $s,u$ occurs at the upper $u$ endpoint and either an endpoint in $s$ or the vertex of a concave quadratic.

For fixed upper bound $K_*$, the quotient $\log(1+uK_*)/u$ decreases with $u$ by concavity, including the value $K_*$ at zero. Taking the lower $u$ endpoint therefore gives an upper bound on the log quotient. The inequality $\log(1+x)\le x$ also permits using $K_*$ directly. A zero of the original factor makes the product modulus zero, so it causes no exception in the exponential inequality. This checks $-1<rJ'<.95$ and the combined upper bound $.99$ in 732 rectangles. In the original Arb scripts, taking just the upper endpoint before a logarithm when its interval reaches zero is valid for this same one-sided purpose since every weight is positive.

The real saddle equation has a solution by the intermediate value theorem as $2p_0rY/m+rJ'$ starts at zero and grows unboundedly for $Y>0$. At zero energy the polynomial degree is $2\sum N_j<m/2<k$. The normalized coefficient integrand at positive energy has modulus at most $\exp(-m(\alpha-.99)u)$, with $\alpha-.99>.009$. The factor $r/|r-v|$ for each root $v=a\pm ib$ is at most $\sqrt w/b$ by minimizing $|1-v/r|$. At $|\theta|\le10^{-5}$ the triangle inequality enlarges this by at most $(1-16\cdot10^{-5})^{-1}<1.001$, so a continuous logarithm is available. Differentiating $p=re^{i\theta}/(re^{i\theta}-v)$ gives $p'=ip(1-p)$ and the first logarithmic derivative is $ip$. The resulting bounds on $|f''|,|f'''|$ are below $9.120$ and $76.309$ respectively.

Conjugation makes $f''(0)$ real. For $|t|\le100$, the imaginary part of $mf(t/\sqrt m)$ is bounded by $77|t|^3/(6\sqrt m)<\pi/2$. For $|t|\le.2$ the modulus is at least $e^{-.2}$ and the real part exceeds $.65$. Beyond 100 the two Gaussian tails cost at most $e^{-18}/.18<.001$ in $dt$, so the real integral with $d\theta/(2\pi)$ exceeds $.001/\sqrt m$. The restored Cauchy factor at radius $r'=2p_0r$ is at least $e^{-14}e^{r'Y}(r')^{-k}$. Minimizing the last two factors gives $(eY/k)^k\ge\sqrt{2\pi k}Y^k/k!$. Since $2\pi k>m$ and $.001e^{-14}>10^{-10}$ this proves the required coefficient bound.

## Spectral density and Fourier contours

Use the Gaussian $p_s$ and $L_0$ of a37. The coefficient inequality makes $p$ at least $10^{-10}$ times the Laguerre probability density from [a42](../../a42/laguerre.md#the-spectral-distribution), positive except possibly at the origin. Polar integration for the reciprocal Gaussian ratio uses $2/c-1/s=(1-\alpha)/c>0$ and gives
$$
 \frac{\Gamma(m+k)\Gamma(m-k)}{\Gamma(m)^2}
 (1+\alpha)^{-(m+k)}(1-\alpha)^{-(m-k)}
 \le \frac{\exp(1/(6m(1-\alpha)))}{\sqrt{1-\alpha^2}}<1000.
$$
The inequality uses Stirling with log remainder between zero and $1/(12x)$, applicable also for half-integers. In the same way
$L_0 e^{-mH(\alpha)}\ge e^{-1/(6m\alpha)}/\sqrt{4\pi m}>1/(5\sqrt m)$.
Thus $\int p_c^2/p\le10^{13}$. No upper normalization of $p$ by total mass is used in the operator estimate.

The generating Gaussian at complex width $(1-z)/s$ converges locally uniformly in $\Re z<1$. Extracting coefficients after Fourier transformation gives the displayed $L_0\psi$ in a37 on this whole half-plane, which permits the shifted large circle even where $|z|>1$. The modulus bound has the Cauchy factor $|dz|/(2\pi|z|)$ and multiplier $5\sqrt m$. On the small circle $|z|=p_0$, the non-product part of $W$ is $-\log(1+J_0u)/2$ and $c-C=c\alpha(1+2\alpha)u/(1+J_0u)$ by substitution. For the negative logarithmic quotient take the upper $u$ endpoint. For the product use the quadratic method above with $r=1/2$. The upper bound $-.1u$ then gives a Gaussian integral of size at most $5\sqrt{5\pi}/2<10$ after restoring the prefactor.

[The independent long-circle check](fourier.py) uses $z=z_0+y e^{i\theta}$ with $z_0=-.21$, $y=.95$, $x=z_0-2p_0a$, $B'=(2p_0b)^2$. The numerator of $|Q(z/(2p_0))|^2$ after clearing $(2p_0)^4$ is
$$
 ((x+y)^2+B'-2xyu)^2-4B'y^2 u(2-u).
$$
It is convex in $u$, so its maximum is attained at one of the interval endpoints. Both $|z|^2$ and $|1-z|^2$ increase with $u$. Also $C=s(1-z_0-y+yu)/|1-z|^2$ decreases, so an upper bound for $W$ follows from the individual quadratic maxima and the left endpoint for the two negative log terms. For the first radial cost use the minimum $C$, since $\kappa/h$ decreases and $h^2/\kappa$ increases with $C$. For the finite cap costs bound $-\log h$ at minimum $C$ and $-I_-(\kappa Y)$ at maximum $C$. This checks all three costs below $-.0002$, $C>0$ and $\kappa<2$ at each base ratio. The independent counts are 1763 and 1816 intervals respectively. The Jacobian costs at most $.95/.74<2$.

## Finite caps

I checked [a51](../../a51/README.md) against [the trace and compression argument](../../a26/three.md). [caps.py](caps.py) re-evaluates the four classical and two additional rows using $N=2m+1$, $w=30000$, $\epsilon=10^{-9}$ and $\eta=3.01\cdot10^{-10}$. In particular the nearest spectral margin, at $.75$, is greater than $2.601\cdot10^{-9}$ before deducting $\epsilon$. The smallest entropy margin before this deduction exceeds $1.994\cdot10^{-6}$, including the radius rescaling.

For the classical rows the Gegenbauer recurrence gives the indicated positive edges. The degree interval fits above zero with the stated floor losses. The sine vector implies every coefficient of $(t-u-\epsilon)p(t)$ in the orthonormal basis is nonnegative, including both outside edges. Multiplication by $p$ preserves positive semidefiniteness by the Schur product theorem. The kernel $p^2$ dominates its mean as a constant kernel by centering its feature map, giving $\epsilon K^2\sum_i v_i^2$ in the ordered sum. Cauchy–Schwarz at 1 now produces the claimed dimension upper bound.

For the two additional rows all interlacing gaps exceed three after the floor and grid errors. The branching and vector tensor rules in a26 apply in both parities because the last nonzero row is far from the rank. For $r$ rows, the quadratic Casimir difference divided by two has eigenvalues $\lambda_i-i+1,-\lambda_i-N+i+1,-r$ on the $E_\mu$ multiplicity space. Compressing away the $e_N\otimes E_\mu$ direction deletes all generators involving $N$. The remaining types are $\mu\mp e_i$ for the subgroup with a vector tensor, so the corresponding eigenvalues are $\mu_i-i,-\mu_i-N+i+1$. The cofactor formula gives the squared projection coefficients in a26. Scaling by $N$ changes each difference from its limiting value by less than $(2w+10)/N<\eta$ in either orientation. Thus the lower edge products and the sine Rayleigh bound are valid uniformly.

The left Perron equation and orthogonality of distinct summands make the block map isometric. Its adjoint applied to $x\otimes\Psi_x$ gives $\sqrt q\Psi_x$ with $q$ the directed Perron root, as the phases can be chosen independently on the directed edges. Pairing each edge with the reverse by arithmetic-geometric mean shows that $q$ dominates the symmetric Rayleigh bound. This verifies the trace inequality. In the Weyl dimension quotient every pair correction on the denominator is at least $1/2$ by $\mu_i\ge2\mu_j$. The lower harmonic factors use the mode mass of the binomial with exponent at least $(N-2i-1)H(b_i-1/N)\ge NH(b_i)-24$ by $H'<15$ above $5\cdot10^{-7}$. The grid, trace and dimension losses fit under $10^{80}N^3<e^{m\epsilon}$ from the initial $m$ onward.

For a squared radius $y$ the hemisphere lift preserves or increases distances. A cap of cosine $d=\sqrt{1-\sigma R/y}$ lies in the ball of squared radius $\sigma R$ about $d\sqrt y$ times the cap direction, also after orthogonal projection. The projected subset consists of the original separated points. Its expected size is at least $N_p(y)(\sigma R/y)^m/(4m)$, by the density proportional to $(1-t^2)^{m-1}$ and integration of $t(1-t^2)^{m-1}$ from $d$ to 1. Thus the six radial bounds follow with $\sigma=1$ or $.6366/.6366197$ as appropriate.

## Packet transfer and tails

With the inner product linear in the first argument, the mixed $y$ integral cancels the two factors involving $p$ and gives $K_c(x-V)$. The vector factor changes the width to $c+\delta$, hence $D/2$ including the original $1/2$. In the $x$ integral $D+\ell=1/a$, $D/(D+\ell)=b$ and $\ell(1+b)=a$, giving $(2a)^m\overline{A_z(i,j)}A_z(k,j)$. The $F$ estimate follows from its Gram matrix. For the $H$ Gram matrix the $x$ integral has modulus $K_{1/4}(G)K_1(P-G/2)$ before the outer factors. This gives exactly the exponent $E_\delta$ in a42 with multiplier $|\psi(G)|$.

For the short part the first ball contains at most one point since $4\cdot .15<.6366$. The next region through $.337$ costs $e^{m(.013-.15c)}$. On finite intervals $[x,Y]$ the count bound gives
$$
 \sum_{x\le R_l\le Y}e^{-m\lambda R_l}
 \le4m(1+m\lambda Y)\exp\left(m\sup_{x\le y\le Y}(1+e+\log y-\lambda y)\right)
$$
by partial summation, including endpoint atoms. At $\lambda=c$ the two upper endpoints $.40,.45$ give the checked margins below $-.003$, so the truncated Schur cost is at most $10(1+e^{-.002m})$. Averaging the two unit Gaussian factors and exchanging rows leaves $r^\top A_1 r$ with $r_i^2=|u_i|^2\sum_k |u_k|^2K_\ell(X_i-X_k)$. Since $\ell<.25$ the norm factors are $2M$ and $M(1+\ell^{-m})$, yielding the coefficient 30.

For the long part the two opposite weight squares give equal sums by exchanging rows. Retaining $|u_j u_k|^2$, square completion in $G$ gives the residual $G-(P+\ell V)/(2\kappa)$. The half turn preserves the exponent and this weight while replacing $P,V$ by $G-P,G-V$. The average of the two residuals is $(h/\kappa)G$. Thus a factor two suffices to retain only squared residuals at least $.45(h/\kappa)^2$. In the remaining two differences the exponent matrix is a rank-one subtraction from $\operatorname{diag}(1,\ell)$ with determinant $\ell h/\kappa>0$. The Gaussian shift in a51 gives determinant cost $(\ell h/\kappa)^{-m}$ while the two translated kernels cost $(2M)^2$ by Cauchy–Schwarz on the enlarged Gaussian Gram matrix. No third power of $M$ is needed.

After removing $\ell^{-m}$ the radial estimate thus includes $e^{mW}(\kappa/h)^m$. For actual $D\ge D_0$, the additional $\delta$ increases $h,\kappa$ while $\kappa/h$ decreases since $-1<\ell'<0$. This also increases the cutoff and decreases each summand, so only $D_0$ is needed. Through $.337$ the count and cutoff give the first exponent. On finite cap intervals substitute $v=\kappa y$ and bound $1+\log v-v$ by $-I_-(\kappa Y)$. For the final infinite interval integrate the cap envelope against $m\kappa e^{-m\kappa y}$ and enlarge the domain to $(0,\infty)$. The remaining integral of $m e^{m(1+\log v-v)}$ costs at most $2m+2$ by splitting at 2 and using derivative $\le-1/2$ thereafter. This gives the last exponent. All of these are below $-.0002$, and the radial prefactors, factor 8 and $10\sqrt m$ fit under $10^9m^5<e^{10^{-7}m}$. Hence the long part costs less than one unit.

Combining the two $H$ bounds and $F$ by Cauchy–Schwarz gives the stated $4\to4$ bound since $31\cdot2\cdot10^{13}<10^{16}$, $M\ge1$ and $2a\ell=|z-i|^2$. The adjoint is the entrywise conjugate by symmetry, so the same bound holds for it. Apply the induced norm bound to the spectral radius of $A_z^* A_z$.

## Slit substitution

[The gain check](gains.py) confirms both slit ratios and the harmonic slopes independently using 4608 midpoint cells. The [harmonic proof](../../a41/optimal.md) obtains the slope by extracting the first Taylor coefficient of the Poisson extension. Odd symmetry across the imaginary diameter and real symmetry force an odd real series, and subtracting $\cos\theta/\pi$ controls every higher coefficient by $.009$ by Cauchy–Schwarz. This retains the real and complex derivative estimates. The differentiated formula for $C$ gives $|C'|<.05$, $|C''|<.5$ on this range. Applying the chain rule to $\cos^2\theta(C(Y(\theta))-.31)$ gives the stated $.16$ second derivative bound, so the normalized midpoint cost is below $.033/N^2$. The subtracted constant integrates exactly also in the midpoint rule by pairing complementary angles. For the lower estimate I used $t=\cos\theta/(A+\sqrt{A^2-\cos^2\theta})$ and $Y=-\log(t)/\pi$ directly in $C_-$.

The resulting slope floors exceed $.3135429814$ and $.3136898161$, respectively. In the joint normalization $M=1$, the normalized packet estimate including the diagonal subtraction costs at most $10^4+1<m^2$. The scaled gap threshold exceeds $.6366$. Applying [the low crossing theorem](../../lead/exponent/low.md) gives the four stated gains since $(5+\log(\tau)/2)/\tau$ decreases here. This last application uses the low crossing theorem as an input.
