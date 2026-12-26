# Audit of the packing exponent

**Verdict.** Conditional on the [Poisson conversion theorem](../a14/README.md), the [packing argument](../a14/packing.md) at e54038f yields the claimed gain of $9\cdot10^{-28}$ bits per dimension **after the local correction below**. I checked the finite-set normalization, both versions of the packet estimates, the moving-edge interpolation, its use on the displaced arcs, and the density limit. I found no other gap. The later packet and interpolation changes through 06fdf11 also allow $1.4\cdot10^{-26}$ bits using the same conversion theorem. The [independent scalar checks](check.py) use Arb, including a positive series for the Poisson integral.

## Correction to the short-distance count

In [packets.md](../a13/packets.md), at e54038f the derivative of $B$ has an erroneous factor $1/2$, and the subsequent simplification of $c(1-c)/(4us^3)$ is false. Commit 6613b22 fixes the derivative. The next display still has a problem at 06fdf11. For instance $c=.55$ occurs at $L=.318/.45<.72$, and the stated left side is less than $1.5$. The scalar check in a13 tests the erroneous right side.

Replace that argument by the following. On $0<c\le.56$ write $s=\sqrt{1-c^2}$, $u=(1-s)/(2s)$, $J=\log((1+s)/(1-s))$. Then
$$
 LB'(L)=\frac{c(1-c)}{s^3}J,\qquad
 \frac{c(1-c)}{2us^3}=\frac{1+s}{c(1+c)}>2,\qquad J>2.
$$
Indeed $Lc'=1-c$, $du/dc=c/(2s^3)$ and $dB/du=2J$. The last two lower bounds follow by evaluating at $.56$ since $s$ decreases. Hence $LB'>4uJ>2u(1+J)\ge B$, where $B=2\log(1+u)+2uJ$. For $c=0$ the rate is zero. Thus $B(L)/L$ is nondecreasing and $B(.72)<.684$ gives the needed $B(L)\le.95L$. No change of the packet threshold is required.

Here is my check of the underlying rate. Lift the centers with $\pi\|X_i-p\|^2/m\le L$ to the upper hemisphere of radius $\sqrt{mL/\pi}$ in dimension $d=n+1$. Distances do not decrease, so off-diagonal unit-vector cosines are at most $c=\max(0,1-.318/L)$. For $k/d\to v>u$ the largest zero $s_k$ of the [endpoint kernel](../../weighted/README.md#1-spherical-polynomial-and-averaging-inequality) eventually exceeds $c$. Indeed the [Jacobi comparison](../../notes/jacobi-local.md#explicit-sturm-estimate-and-rate) puts it within $O(d^{-2/3})$ of the positive root of $N(t)$, where $N(t)/d^2\to 4v(1+v)-(1+2v)^2t^2$. The limiting root $\sqrt{1-(1+2v)^{-2}}$ exceeds $c$. Only this lower bound for $s_k$ is needed.

For clarity, $K_k(t)/(t-s_k)$ is a positive multiple of the kernel through degree $k-1$ at $s_k$ for the measure $(1-t)d\mu(t)$, by the reproducing property and $K_k'(s_k)>0$. Its coefficients in the basis $K_j$, $j<k$, are positive by interlacing. Thus its product with $K_k$ is positive definite with constant coefficient $K_k(1)/(1-s_k)$ by reproduction. The product is nonpositive on $[-1,c]$. Summing gives code size at most $K_k(1)$ without any upper restriction $s_k<1/2$. Stirling applied to the two binomials in $K_k(1)$ and then $v\downarrow u$ yields the asserted $\limsup$ for the logarithm divided by $m$, also at $u=0$. This count is uniform over locations and configurations at each fixed $L$.

At most one point has squared energy $\le.15$, since $4(.15)<.636$. A fixed finite cover of $[.15,.72]$ by $[l,L]$ with $L/l\le1.004$ works for all large dimensions because $.95(1.004)<.957$. Each interval contributes exponentially little to the sum of $K_C$ for every $C\ge.957$. Together with the one possible point this gives the uniform bound 2.

## Normalization and the packet calculation

Use $n=2m$, $p=2/\pi$, $q_*=p(1-.99b)$. On a finite set of size $N\ge2$ the maximized expression is at most $(N-1)t^m e^{-\pi tr^2}$ uniformly over nonnegative unit weights. Compactness away from the endpoints and positivity at some $t$ give a joint maximum $M_0>0$. Dilation by $M_0^{1/(2m)}$ divides every supremum over $t$ by $M_0$. Consequently the real full energy bound holds for every nonnegative vector with $M=1$, including vectors supported on subsets. A maximizing vector gives a nonzero primal measure with gap at least $q=\pi r^2 M_0^{1/m}/m$. Its dual is the pushforward of
$$
 \left|\sum_i u_i e^{2\pi i\langle \xi,X_i\rangle}\right|^2d\xi
 \quad\text{by}\quad \xi\mapsto\pi\|\xi\|^2/m
$$
on the dilated points. Gaussian inversion verifies crossing, with the unit diagonal, the principal power and positive measures having finite transforms on the positive axis. This establishes all normalization hypotheses. In any putative countersequence $q\ge q_*>.636$. No separate exclusion argument for other weights or periodic sets is needed.

I checked the [lead packet identity](../lead/exponent/arc.md#the-unit-circle) together with its scale change in 6613b22. Let $z=a+i\beta$, $a,\beta>0$, $D=\beta/a\ge4.075$, $\rho=|z|\in[1,D]$, $a\le1$, $\ell=(\rho-\beta)/a$. Thus $\rho\ell=\rho a/(\rho+\beta)\le1$. For the original proof take $\rho=1$. Apply the packet identity at $z/\rho$ on $\sqrt\rho X$ with the coefficients $\bar u_i u_k c_{ik}$ in $H$, where
$c_{ik}=K_{\rho\ell/2}(X_i-X_k)$. In $F$ take nonnegative coefficients $d_j$. With $A_z=(K_z(X_i-X_j))$ the identities and estimates are
$$
 \langle H,F\rangle=(2a/\rho)^m\sum_j d_j|(A_z u)_j|^2,\quad
 \|F\|^2=\ell^{-m} E_{\rho/\ell}(d)\le2\ell^{-m}\|d\|_2^2,\quad
 \sum_i r_i^2=E_{\rho\ell}(|u|^2)\le2(\rho\ell)^{-m}\|u\|_4^4,
$$
where $r_i^2=\sum_k |u_i u_k c_{ik}|^2$. The mixed Gaussian has width $(D+\ell)/2=\rho/(2a)$ and the center is $(\beta/\rho)$ times the scaled difference. Its phase is $+\pi i\beta(\|X_i-X_j\|^2-\|X_k-X_j\|^2)$ in the exponential, explaining the conjugate on $u_i$.

For $P=X_i-X_j$, $Q=X_k-X_l$, the $H$ overlap in absolute value before coefficients is
$$
 D^{-m}K_C(P-Q)\sqrt{K_t(P)K_t(Q)},\qquad
 C=\rho(D-1/D)/4,\qquad t=\rho/D.
$$
This follows by completing the square and using $\|P+Q\|^2=2(\|P\|^2+\|Q\|^2)-\|P-Q\|^2$. The coefficient moduli are symmetric under $i,k$ and $j,l$ interchange. Hence either arithmetic mean in the split has equally contributing terms.

* If $C\ge1$, use the arithmetic mean of $K_t(P),K_t(Q)$. For fixed $i,j$ the kernel in $k,l$ compares translated reflected copies of $X$. Cauchy–Schwarz in the positive Gaussian form on their union gives a bound $2r_ir_j$, even for coincident sites. Summing with $K_t(P)$ gives at most $4(Dt)^{-m}\sum_i r_i^2$ for $\|H\|^2$ since $t\le1$.
* Otherwise $D<2+\sqrt5$ and $C>.957$. Restrict first to $\pi\|P-Q\|^2/m\le.72$. The short-distance count bounds both row sums and column sums by 2, using centers $X_k-P$ and $X_l+P$ respectively. The same bound follows by the Schur test.
* On the complementary part put $\lambda=.91$ and $t'=t-(1-\lambda)^2>0$. The overlap after removing $D^{-m}$ equals
$$
 K_{C-\lambda}(P-Q)
 \sqrt{K_1(Q-\lambda P)K_{t'}(P)K_1(P-\lambda Q)K_{t'}(Q)}.
$$
Expanding the squares verifies both diagonal and mixed terms. Extract $e^{-.72m(C-\lambda)}$, average the two products and drop the restriction. Use translated copies for the $K_1$ kernel, and the real bound at $t'$ for $r$. This costs at most the preceding $4(Dt)^{-m}\sum_i r_i^2$ times $e^{-m(.72(C-\lambda)+\log(t'/t))}$. The exponent in parentheses exceeds $.0005$ at $\rho=1,D=4.075$, increases in $\rho$, and at $\rho=1$ its derivative in $D$ exceeds $.72/4-.0081/(1-.0081(2+\sqrt5))>0$.

Thus $\|H\|^2\le16(\rho^2\ell)^{-m}\|u\|_4^4$. At $\rho=1$ in the [dyadic argument](../a04/weighted.md), take $d=1_J$ and restrict $u$ to $I$. Cauchy–Schwarz twice gives
$$
 [2(1-\beta)]^{m/2}|S_{IJ}|
 \le 32^{1/4}\|u_J\|_2|J|^{1/4}\|u_I\|_4
 \le 3\sqrt2\|u_I\|_2\|u_J\|_2
$$
when $|I|\ge|J|$, because in a dyadic class each weight on $I$ is at most $2\|u_I\|_2/\sqrt{|I|}$. By symmetry this holds in both orders. Using Cauchy–Schwarz for the class norms at each shift, summing shifts of size at most $L=\lceil20m\rceil$ costs $3\sqrt2(2L+1)$ for unit weights. Far pairs satisfy $u_i u_j\le2^{-L}u_i^2$ with the larger weight first. For an arbitrary location $p_0$ and $v_i=K_{a/2}(X_i-p_0)$ the terms in $E_{a/2}(v)$ are $v_i^2 v_j^2 e^{\pi a\langle X_i-p_0,X_j-p_0\rangle}$. The exponential tangent gives $E_{a/2}(v)\ge\|v\|_2^4$ and hence $\sum_i K_a(X_i-p_0)\le1+(2/a)^m$. Both orders together cost at most $2^{2-L}(2\sqrt2)^m$ after scaling, so $300m+50$ suffices for $m\ge1$.

The alternative in c450425 takes $d_j=|(A_z u)_j|^2$. Cauchy–Schwarz and cancellation for $A_z u\ne0$ give
$$
 [2(\rho-\beta)]^{m/2}\|A_z\|_{4\to4}\le32^{1/4}
$$
since $2a\ell=2(\rho-\beta)$. Symmetry gives $A_z^*=\overline{A_z}$, so $\|A_z\|_{2\to2}^2$ is the spectral radius of $A_z^*A_z$ and bounded by $\|A_z\|_{4\to4}^2$. This proves the claimed stronger estimate with constant 3 directly.

## Moving lower edge and the weighted profile

The [interpolation note](../a13/interpolation.md) changed the left boundary data in 06fdf11. For the original packing proof retain $g(v)=v^2/(2x_0^2)$ as in e54038f. The new, smaller datum uses the extra packet estimate throughout the strip. A top-edge estimate alone only justifies the original datum.

Take $x_0=4.136$, $w=x+iy$, $x\ge x_0$, $0\le y\le1/2$, $z=i+1/w$ and
$$
 V=m^{-1}\log\big(|w|^{-m}|1+f(z)|/C_m\big)
$$
with $C_m=300m+50$ or $3$ in the stronger version. This is subharmonic, including at zeros, and tends to $-\infty$ at infinity for each fixed set because the sum is bounded by $N$. The real estimate gives $V\le\log(|w|/x)\le y^2/(2x^2)$. Here $a=x/|w|^2<1$, $D=x-y(1-y)/x>4.075$, and $1\le\rho\le1+1/x<D$. At the top $\rho=1$ and $2(1-\beta)|w|^2=1$, so $V\le0$.

For the stronger version let $d=1/2-y$ and $J=x^2+1/4$. Direct expansion gives
$$
 2(\rho-\beta)|w|^2=1-\frac{2d^2}{J+d^2+\sqrt{(J+d^2)^2-d^2}}
 \ge1-d^2/J.
$$
The square root is at least $J$ as $2J>1$. Thus the variable-width estimate gives $V\le d^2/(2(J-d^2))\le d^2/(2x^2)$, justifying $g(v)=\min(v,1/2-v)^2/(2x_0^2)$.

In the strip above a lower edge $\delta\in[0,d_{\max}]$ put $h=1.0001\,(\delta^2/2)\Re(w^{-2})$. It is nonnegative and dominates $V$ along $y=\delta$, by $(1-r)/(1+r)^2\ge1-3r$ at $r=\delta^2/x^2$. The sine integral $G$ of $g$ in the interpolation note has nonnegative kernel, since $\cos(\theta-\phi)\ge\cos(\theta+\phi)$ for angles in $[0,\pi]$ and the disk Poisson kernel increases in the cosine. Its limits at interior points of the left, upper and lower edges are the stated data by the odd periodic extension. At the two left corners $\limsup(V-h)\le0$ by upper semicontinuity and the horizontal bounds. Truncating at large $x$ and using the maximum principle now gives $V\le h+G$.

Put $H=1/2-\delta$, $t=e^{-\pi(x-x_0)/H}$. Using $|\sin k\theta|\le k\sin\theta$ in both factors, $\sin\theta\le\pi(y-\delta)/H$ and $\sum k^2t^k=t(1+t)/(1-t)^3$ gives
$$
 G\le c_0(y-\delta)e^{-2\pi(x-x_0)},\qquad
 c_0\ge
 \frac{\pi(1+t)}{Hx_0^2(1-t)^3}(I+d_{\max}).
$$
Here $I=\int_0^1 2x_0^2g(u/2)\sin(\pi u)\,du$ is $(\pi^2-4)/(4\pi^3)$ originally, $(\pi-2)/(2\pi^3)$ in the stronger version. Replacing $u/2$ by $\delta+Hu$ changes $2x_0^2g$ by at most $\delta$ since its Lipschitz constant is at most 1. The checks use $x\ge Y_0-10^{-5}$, $H\ge1/2-d_{\max}$ and $t\le e^{-2\pi(Y_0-10^{-5}-x_0)}$, so extension below the respective heights in a13 uses a fresh estimate.

| Bound | $Y_0$ | $b$ | $d_{\max}$ | $c_0$ | $a_{\max}$ |
|---|---:|---:|---:|---:|---:|
| Original | 6.77 | $1.265\cdot10^{-27}$ | $10^{-7}$ | .0175 | .15 |
| Two obstacles | 6.47 | $1.9609\cdot10^{-26}$ | $1.3\cdot10^{-7}$ | .0068 | .16 |

On $Y_0\le Y\le Y_0+1$, write $z=Z(1+2b+iY)=a+i(1-D_0)$ and $w=1/(z-i)$. The displacement is at most $16b$ by $|Z'|\le8$. The undisplaced $D_0$ is $2e^{-\pi Y}/(1+e^{-\pi Y})$, and the undisplaced $aY$ is $1-D_0$. Thus $1.9999<D_0 e^{\pi Y}<2.0001$, $|aY-1|<10^{-8}$ and $a<a_{\max}$. Using $x=1/(a(1+(D_0/a)^2))$ and $y\le D_0/a^2$ yields $|x-Y|<10^{-5}$ and $0<y<d_{\max}$, by monotonicity of $Y^2e^{-\pi Y}$.

Set $Q=y^2/(2x^2)=D_0^2/(2a^2)>1.99Y^2e^{-2\pi Y}$, $u=e^{-\pi(Y-Y_0)}$, $\delta=.98uy$. Choosing this edge individually is legitimate because the estimate is pointwise for every edge and $\delta<y$. We have
$$
 \log(|w|/x)\ge Q-Q^2\ge.9999Q,\qquad
 h/Q\le1.0001(.98u)^2,\quad G/Q\le2(.981)u(1-.98u).
$$
For the last inequality use $x^2/y\le1/D_0$ and $c_0 e^{\pi(2x_0+.00002-Y_0)}/1.9999<.981$. Subtracting the two upper bounds from $.9999$ leaves at least $.999(1-u)^2$ by concavity of the difference from this quadratic and positivity at $0,1$. Multiplication by $a^m$ costs the factor $(x/|w|)^m$ on returning from $V$. Therefore the even profile
$$
 A(Y)=1.98Y^2e^{-2\pi Y}(1-u)^2
$$
on the arc, reflected and zero elsewhere, gives
$$
 a^m|f(z)|\le C_m e^{-mA(Y)}+a^m\le(C_m+1)e^{-mA(Y)} .
$$
Here $1.99(.999)>1.98$, $A\le10^{-6}$ and $a_{\max}e^{10^{-6}}<1$. This verifies the uniform $o(m)$ including the endpoint where the profile vanishes. Conjugation handles the reflected arc. Both supports lie within the prescribed range and a jump at the outer endpoint is allowed.

## Conversion and density

For positive $Y$, $1/(\cosh(\pi Y)-1)\ge2e^{-\pi Y}$. Accounting for both arcs gives
$$
 B\ge3.96\pi e^{-3\pi Y_0}(I_3-2I_4+I_5),\qquad
 I_k=\int_0^1(Y_0+t)^2e^{-k\pi t}\,dt .
$$
As an independent check, expand $e^{k\pi(1-t)}$ and integrate each power against $t^r$ for $r=0,1,2$. This gives moments $e^{-k\pi}\sum_{j\ge0}(k\pi)^j r!/(j+r+1)!$. The omitted terms beyond $j=100$ sum to less than the last retained term by the ratio bound $5\pi/100<1/2$. The two resulting lower bounds exceed $1.266\cdot10^{-27}$ and $1.96097\cdot10^{-26}$ respectively, each larger than the corresponding $b$. Thus the assumed conversion theorem excludes every countersequence.

Undoing dilation gives $M_0<(m q_*/(\pi r^2))^m$ in all sufficiently large dimensions uniformly over finite sets. Homogeneity and taking absolute values give the real off-diagonal operator inequality, also for zero weights or a singleton. For a periodic packing apply it to equal weights on growing period boxes, divided by the number of centers. At fixed $t>0$ the frequency of each translation tends to its full frequency, and the absolute terms are dominated by the summable periodic Gaussian. As $t\downarrow0$, $t^m$ times the per-center off-diagonal sum tends to the point density by periodization, with the diagonal contributing $t^m$. Multiplication by the ball volume then gives
$$
 \Delta_n\le \frac{(m q_*/4)^m}{\Gamma(1+m)} .
$$
This extends to arbitrary packings at fixed dimension by repeating centers in a half-open cube of side $S$ with period $S+r$, at a density loss factor $(1+r/S)^n$. Grid cubes meeting a ball of radius $L+r/2$ lie within radius $L+r/2+\sqrt n S$, covering all centers whose packing balls meet the radius-$L$ ball. First let $L$ tend to infinity and then $S$ tend to infinity. Finally Stirling and $-\log(1-.99b)\ge.99b$ give the exponent $\frac12\log_2(2\pi/e)$ plus at least $.99b/(2\log 2)$. The checked gains exceed $9\cdot10^{-28}$ and $1.4\cdot10^{-26}$ respectively. These are asymptotic statements with no effective dimension threshold.

Replay from the repository root with

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 18 venv/bin/python sprint/a22/check.py
~~~
