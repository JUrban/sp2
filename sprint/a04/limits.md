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
 S_4=\frac1N\sum_{i\ {m in\ cell}}\sum_{k,j,l\in X}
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
 \gamma=\frac1N\sum_{i\ {m in\ cell}}\sum_{k\in X}\delta_{X_i-X_k}.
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
 \frac1{NV}\left|\sum_{i\ {m in\ cell}} e^{2\pi i\langle \xi,X_i\rangle}\right|^2.
$$
This follows by Poisson summation of its finite motif of displacement cosets. The zero weight is $\rho$. The integrated Gaussian on two vector variables has positive Fourier transform and determinant $\ell(\ell+D)/4=\ell h$ in the two scalar coordinates. Keeping the double zero mode gives (1).

Consequently if one proves $S_4\le e^{o(m)}(t\ell)^{-m}$ at a fixed $D<\sqrt{15}$ along a class of periodic configurations, then that argument by itself proves $\limsup\rho^{1/m}\le h^{1/3}<1$ in the same normalization. The unweighted finite bound transfers to the periodic sum by box averaging as the overlap summands are nonnegative. At normalized gap $q\le p+o(1)$ this would yield a direct packing exponent improvement of at least $-\log_2(h)/6$ bits per dimension independently of the slit argument. For $D\ge\sqrt{15}$ and the direct midline ratio condition, [limits.py](limits.py) gives $Y_0>3.936$ and the analogous full-derivative comparison is below $2.6231\cdot10^{-11}$.

Thus an absolute-overlap proof below the determinant threshold would already be a new density argument. The estimate (1) leaves open methods retaining the phases of the overlaps.
