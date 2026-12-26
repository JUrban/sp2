# Two limits on improvements of the packet argument

The following two calculations separate limitations of a shell estimate from limitations of a particular type of packet proof. They do not give upper bounds on possible improvements by other means.

## Near saturation of the five-point shell calculation

For $\sqrt{15}\le D\le3.89007$, [the five-point argument](../a14/duplicate.md) cannot recover its long-residual estimate (2) by tightening the numerical mesh or the elementary constants, if it continues to use the stated Kabatyanskii–Levenshtein spherical count down to squared radius $.527$. Indeed one needs
$$
 \beta L - B(L)\ge\log(\beta/h^2),\qquad
 h=\sqrt{1+D^2}/4,\quad C=(D-1/D)/4,\quad
 \kappa=2h-C,\quad\beta=\kappa+C^2/\kappa.
$$
This is necessary for the direct shell-by-shell comparison of those exponents. Put $L=.527$ and use even the limiting gap $q=2/\pi$ in $B$, so that $c=1-1/(\pi L)$ in the definition of [the spherical rate](packets.md#radial-estimates). At $D=3.89007$ the left side minus the right is below $-2.6\cdot10^{-6}$ by [limits.py](limits.py). For $D$ in the stated interval this difference increases with $D$. To see this, one has $0<\kappa'<.25$, $0<C'<.267$, $.24<h'<.25$ and thus $0<\beta'<.784$ by differentiation. Since $C>.90$ and $\beta\ge2C>1.8$, $\beta'/\beta<.436<2h'/h=2D/(1+D^2)$. This proves the claimed monotonicity.

At $Y=3.95317$ the [midline expression](../a14/slit.md#the-unit-circle) gives $x-1/(4x)<3.89007$. Thus for this particular derivation of the packet bound at a threshold in the stated range, the gap between the usable height $3.95321$ and this obstruction is below $.00004$. For comparison, the [sharp derivative calculation on a fixed slit](../a14/optimal.md) gives $b<1/(2\cosh^2(\pi Y_0))$. Even converting the entire derivative to a relative gap improvement $b$ would therefore give
$$
 -\log_2(1-b)/2 < 2.3548\cdot10^{-11}
$$
bits per dimension for $Y_0\ge3.95317$. The proved gain of [Astra 14](../a14/refine.md) is already above $2.3523\cdot10^{-11}$.

## A density lower bound for the absolute four-point sum

There is a separate restriction even if the spherical estimate is replaced. Write $n=2m$, $K_s(x)=e^{-\pi s\|x\|^2}$ and use the packet parameters $D>0$, $t=1/D$, $\ell=1/(D+\sqrt{1+D^2})$, $h=(D+\ell)/4$. Let $X$ be a periodic configuration in $\mathbb R^n$ of center density $\rho$. Define the periodic sum per center of the absolute packet overlaps before the factor $D^{-m}$ by
$$
 S_4=\frac1N\sum_{i\ {\rm in\ cell}}\sum_{k,j,l\in X}
 K_{\ell/2}(X_i-X_k)K_{\ell/2}(X_j-X_l)
 K_t\!\left(\frac{X_i+X_k-X_j-X_l}{2}\right)
 K_{D/4}(X_i-X_k-X_j+X_l),
$$
where $N$ is the motif size. Then
$$
 S_4\ge\rho^3(t\ell h)^{-m}. \tag{1}
$$
This inequality uses only positivity. In particular it applies without a minimum distance. For a discrete periodic configuration all sums here converge absolutely because the exponent is positive definite in the three independent differences.

To prove (1), write $\Lambda$ for the period lattice of covolume $V$, so $\rho=N/V$. The pair displacement measure per center is
$$
 \gamma=\frac1N\sum_{i\ {\rm in\ cell}}\sum_{k\in X}\delta_{X_i-X_k}.
$$
For each such pair $a=(i,k)$ denote its displacement by $v_a$, its midpoint by $p_a$ and set $c_a=K_{\ell/2}(v_a)$. Group the sum for $S_4$ by simultaneous period translations of the second pair. This gives
$$
 S_4=\frac1N\sum_{a,b}c_ac_b K_{D/4}(v_a-v_b)
            \sum_{\lambda\in\Lambda} K_t(p_a-p_b+\lambda).
$$
Expand the periodized Gaussian by Poisson summation. Every Fourier mode contributes a nonnegative amount since $K_{D/4}(v_a-v_b)$ is positive definite, applied to the coefficients $c_a e^{2\pi i\langle \xi,p_a\rangle}$. The absolute convergence of the Fourier series and $\sum_a c_a<\infty$ justify summation. Keeping the zero mode gives
$$
 S_4\ge\rho t^{-m}\int K_{\ell/2}(v)K_{\ell/2}(w)K_{D/4}(v-w)\,d\gamma(v)d\gamma(w).
$$
The Fourier transform of $\gamma$ is a nonnegative discrete measure on $\Lambda^*$, with weights
$$
 \frac1{NV}\left|\sum_{i\ {\rm in\ cell}} e^{2\pi i\langle \xi,X_i\rangle}\right|^2.
$$
This follows by Poisson summation of its finite motif of displacement cosets. The zero weight is $\rho$. The integrated Gaussian on two vector variables has positive Fourier transform and determinant $\ell(\ell+D)/4=\ell h$ in the two scalar coordinates. Keeping the double zero mode gives (1).

Consequently if one proves $S_4\le e^{o(m)}(t\ell)^{-m}$ at a fixed $D<\sqrt{15}$ along a class of periodic configurations, then that argument by itself proves $\limsup\rho^{1/m}\le h^{1/3}<1$ in the same normalization. The unweighted finite bound transfers to the periodic sum by box averaging as the overlap summands are nonnegative. At normalized gap $q\le p+o(1)$ this would yield a direct packing exponent improvement of at least $-\log_2(h)/6$ bits per dimension independently of the slit argument. For $D\ge\sqrt{15}$ and the direct midline ratio condition, [limits.py](limits.py) gives $Y_0>3.936$ and the analogous full-derivative comparison is below $2.6231\cdot10^{-11}$.

Thus an absolute-overlap proof below the determinant threshold would already be a new density argument. The estimate (1) leaves open methods retaining the phases of the overlaps.

## Sharp obstruction allowing correlated copies

The new [correlated five-point estimate](../a14/correlate.md) improves the first result above by tuning $\beta$. Here is a uniform obstruction allowing arbitrary tuning. It concerns a direct radial estimate from the stated spherical-code exponent, without extra constraints on codes in the residual shell.

Suppose the shell argument uses
$$
 B(L)-\beta L\le\log(h^2/\beta)
$$
on an interval containing $L=1/\beta\ge1/\pi$. This holds as a necessary condition for the proposed direct shell comparison in both the [correlated](../a14/correlate.md) and [Gaussian-averaged](../a33/noise.md) variants, since their selected intervals contain this point. Use the most favorable gap $q=2/\pi$ again. Then
$$
 2\log h\ge B(L)-1-\log L\ge\delta_*,
 \qquad \delta_*:=\min_{0\le c<1}
 \left(2H\left(\frac{(1-c^2)^{-1/2}-1}2\right)-1+\log(\pi(1-c))\right),
$$
with $H(u)=(1+u)\log(1+u)-u\log u$. The second inequality uses $L=1/(\pi(1-c))$. The difference defining $\delta_*$ is the gap in natural logarithms per half-dimension between the two-point LP benchmark and the optimized Kabatyanskii–Levenshtein spherical projection bound.

For $s=\sqrt{1-c^2}$ the derivative of the minimized expression is $cF(c)/s^3$, where
$$
 F(c)=\log\frac{1+s}{1-s}-\frac{s(1+c)}c,
 \qquad F'(c)=\frac{(c-1)(c^2+c-1)}{s c^2}.
$$
Thus $F$ increases until $(\sqrt5-1)/2$, then decreases to zero. Since $F(.3)<0<F(.6)$ the unique root before this maximum gives the global minimum. Bisection and direct interval evaluation in [limits.py](limits.py) give
$$
 c_*=.4540306200155\ldots,\quad L_*=.5830178355292\ldots,\quad
 \delta_*=.0074094348145\ldots .
$$
Consequently
$$
 D\ge\sqrt{16e^{\delta_*}-1}=3.8883147045442\ldots .
$$
This is within $.000006$ of the attained $3.88832$. It gives $Y_0>3.951451$ by the midline formula, so the sharp fixed-slit comparison above, even with full conversion of the derivative, gives a ceiling of $2.38036\cdot10^{-11}$ bits per dimension under these assumptions. The correlated proof obtains $2.3784\cdot10^{-11}$ bits. Further changes to the spherical estimate, the exponent of $h$ in the comparison, the packet analysis or the contour could bypass this obstruction.

## Full optimization of the one-row rate

The [one-row argument](../a14/one_row.md) replaces the classical spherical estimate used above and thus bypasses the classical obstruction. With this additional freedom, the analogous necessary lower bound is
$$
 D>3.87736,
$$
within $.00001$ of the attained $3.87737$. This concerns direct shell estimates on an interval containing $L=1/\beta\ge1/\pi$ as before. It allows arbitrary asymptotic one-row degree and rank parameters and arbitrary choices of $\beta$ satisfying that condition. We take the limiting one-row threshold as stated in [Astra 23](../a23/README.md).

Let $a>b\ge0$, $Q=a(1+a)$, $G=b(1+b)$ and
$$
 r=2\sqrt{Q/(1+4Q)},\qquad s=2(Q-G)/\sqrt{Q(1+4Q)} .
$$
For any choice of one-row parameters admissible at the cosine $1-1/(\pi L)\le s$, the exponent used in the shell test is $2H(a)-2H(b)$, ignoring finite error terms. We need
$$
 2\log h\ge 2H(a)-2H(b)-1-\log L
 \ge 2H(a)-2H(b)-1+\log(\pi(1-s)).
$$
The last expression includes the classical bound when $b=0$. Since $1-s=(1-r)(1+4(1+r)G/r)$, it equals
$$
 g_0(r)+j(r,b),\qquad
 g_0(r)=2H\left(\frac{(1-r^2)^{-1/2}-1}{2}\right)-1+\log(\pi(1-r)),\qquad
 j(r,b)=\log(1+4(1+r)b(1+b)/r)-2H(b).
$$

For fixed $r$ minimize $j$ over all $b\ge0$, even allowing $b\ge a$, to obtain a lower bound $J(r)$. This is decreasing in $r$ since the logarithmic summand is. For $K=1+r$, $z=1/(1+2b)$,
$$
 \partial_b j=4\left(\frac{Kz}{K-z^2}-\operatorname{atanh}z\right).
$$
The derivative of the parenthesis with respect to $z$ is
$$
 \frac{z^2[K(3-K)-(K+1)z^2]}{(K-z^2)^2(1-z^2)} .
$$
For $1<K\le2$ it changes sign once from positive to negative in $0<z<1$. The parenthesis starts at zero and tends to negative infinity. Thus its unique positive zero gives the minimum in $b$, and a simple bisection evaluates $J$ rigorously.

On $r\le.455$ use $g_0(r)\ge\delta_*>.0074094$ from the preceding proof and $J(r)\ge J(.455)$. For $.455\le r<1$ the previous derivative calculation shows that $g_0$ increases. Hence on every interval $[l,u]$ there we have $g_0(r)+J(r)\ge g_0(l)+J(u)$. A subdivision into 2943 such intervals gives the uniform bound
$$
 g_0(r)+J(r)>.00211780 .
$$
The trial $(a,b)=(.10565,.005)$ gives $g_0(r)+j(r,b)<.00211790$. Run [limits.py](limits.py) and [one_row_limit.py](one_row_limit.py) for the directed Arb certificates. Consequently $D\ge\sqrt{16\exp(.00211780)-1}>3.87736$, $Y_0>3.940666$, and the ideal full-derivative comparison for the same slit gives less than $2.54725\cdot10^{-11}$ bits per dimension.

## Three-row comparison

The [three-row bound](../a26/three.md) uses additional representation-theoretic input beyond the one-row comparison. For this range it is more informative to calculate the determinant benchmark directly. The sharp estimate from [limits.py](limits.py) at $D=\sqrt{15}$ gives $Y_0>3.93635754$ for the direct midline ratio condition. Thus for $D\ge\sqrt{15}$ the ideal fixed-slit comparison above is **below $2.617148\cdot10^{-11}$** bits per dimension. The absolute-sum result (1) explains why going below $\sqrt{15}$ would already imply a new packing density bound for the class in question.

Taking the three-row packet result (1) in [Astra 26](../a26/three.md) as input, one can slightly sharpen its numerical substitution. Use
$$
 Y_0=3.9365512,\qquad c=.318242,\qquad b=\frac{\pi c}{2\cosh^2(\pi Y_0)}.
$$
The exact [midline formula](../a14/slit.md#the-unit-circle) gives $x-1/(4x)>3.87318$ at this height and increases thereafter. Also $c<1/\pi-1.025Y_0^2 e^{-\pi Y_0}$ and $(2/\pi)(1-b)>.6366197$, so the bank and packet conditions still hold. The [gamma conversion](../a32/improvements.md#finite-operator-and-density-bounds) with $\tau=mb^2$ and $\eta=7.25\sqrt b+(4+\frac12\log\tau)/\tau$ thus gives
$$
 -\frac{\log_2\Delta_n}{n}\ge\frac12\log_2(2\pi/e)+
 \begin{cases}
 2.59818\cdot10^{-11}&n\ge2\cdot10^{24},\\
 2.61325\cdot10^{-11}&n\ge10^{27}.
 \end{cases}
$$
This uses the stronger row when both apply. Apply the conversion at $m=10^{24}$ and $m=5\cdot10^{26}$, where $\tau>1312$, $\eta<.006$ and the gain $(1-\eta)b/(2\log 2)$ exceeds the displayed value by [limits.py](limits.py). Monotonicity then covers all larger $m$. I checked this substitution and the angular determinant argument; the three-row code estimate and gamma conversion themselves are inputs here.
