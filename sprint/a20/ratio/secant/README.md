# Referee audit of the $D_0=2.031$ secant packet

**Verdict.** I found no gap in [the secant proof](../../../a37/ratio/secant/README.md) at b60bb5fa241bcee285677cd545b343fe6aa2c4ad. The [full audit of the common argument](../README.md) applies with the changes below. In particular the ratio condition is
$$
 D\ge2.031+1.23(1-\sigma)_+,\qquad .99\le\sigma\le1.01.
$$
The bound is $[2(\sigma-\Im z)]^{m/2}\|A_z\|_{2\to2}\le300M$ under the same real operator assumption for integer $n=2m$, $m\ge10^{12}$ and **scaled squared separation at least $.636615$**. The first coefficient in this data set must be recomputed by the exact linear equation, giving a value beginning $.39783335325859096$.

## Verification

The four secant scripts reproduced their committed logs exactly, see [replay.log](replay.log). The previous cap checks still apply. The expanded scripts reproduce the earlier independent log unchanged when run without the secant flag. The independent recheck uses rational coefficients and 128-bit Arb/Acb intervals. It takes [witness.py](witness.py) as a list of proposed subdivisions and integer numerators of $h_0$, certifying the cover and all inequalities independently of their selection. From the project root,

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for k in params transfer radial angles
do
    taskset -c 14 venv/bin/python -B sprint/a20/ratio/$k.py --secant || exit 1
done
~~~

[The output](check.log) records the following checks.

| Check | Result |
|---|---:|
| Quadratic factors | 194 positive, 27 negative conjugate pairs, one negative real factor |
| Angular proof by reciprocal tangents | 15,731 cells |
| Curvature and signed cubic | 2,953 cells |
| Fourier bounds on 31 lines | 7,844 intervals |
| Finite caps | 761 |
| Long transfer | 299 subintervals plus the infinite tail |
| Short direct excess over $.001$ | $>.00287$ |
| Short cap excess over $.001$ | $>.01544$ |
| Direct residual excess over $10^{-6}$ | $>.02210$ |
| Finite residual cap excess over $10^{-6}$ | $>5.42\cdot10^{-8}$ |
| Final residual cap excess over $10^{-6}$ | $>9.72\cdot10^{-8}$ |

The smallest finite-cap excess is on $[.746,.752]$, with $h_0=6589/5000$ and cap starting at squared radius $.6047$. The smallest final-cap excess is on $[441/320,111/80]$ with $h_0=3616/5000$. The calculations do not use the optimality of the selected secants or the optional LP.

## Real pole and signed angular check

Write $p=.49995$, $N=dm$, $x=(r-p)/r$, $\zeta_j=a_j+i b_j$ and $\nu_j=\lceil Nc_j\rceil/N$. The correction is a rational function of degree at infinity $2\sum N_j\in(.79N,.81N)$. Thus the vertical inversion integrand at infinity has decay faster than $|\Im a|^{-.19N}$, sufficient for inversion. The real pole is at $p<1/2$ and all nonreal poles have real part below $p$. Thus every shifted gamma convolution is absolutely integrable under the prescribed tilts, and the transformed terms $Z^{-N}(Z-2w)^{-k}$ are integrable on each inversion line. In the proof of $NJ+\log x\ge-11$ the upper endpoint near the pole is now $p+.00001$. At greater $r$ the lower bound on $\log x$ is $-10.9$. The real-axis checks outside $|r-.5|\le.000005$ and the derivative bound on $r\ge10$ pass. Inside that interval $J''>.5$, and the exact equation followed by rounding gives $|J'(.5)|<10^5/N$, so $NJ\ge-10^{10}/N>-.01$.

For inversion let $u=x\theta$, $s=u^2/(1+u^2)$ and $z_j=p/(p-\zeta_j(1-x))$. The normalized log-modulus contribution of each quadratic is obtained from
$$
 |1+u^2 z_j^2|^2=(1+u^2)^2 q_j,\qquad q_j=|1+s(z_j^2-1)|^2 .
$$
For the real root $z_0=1/x$ and $\nu_0=-\alpha$. After multiplying the logarithm by $2/N$ and including the target decay $(1+\theta^2)^{-\epsilon N/2}$, the expression to bound above by zero is
$$
 \sum_{j\ne0}\nu_j\log q_j+
 (1-2\sum_j\nu_j-\epsilon)\log(1-s)
 -(2\alpha-\epsilon)\log(1+s(x^{-2}-1)).
$$
The sum in the middle coefficient includes the real pole. Both coefficients in parentheses are positive, with $\epsilon=5\cdot10^{-7}$. In particular the real-pole term increases with $x$ and is convex in $s$. Its chord using the right endpoint in $x$ is an upper bound even on cells abutting $x=0$.

For negative nonreal weights the original proof uses a tangent with positive error bounded by $-\nu_j\Delta^2/(2(z-\Delta)^2)$ at reference $z$ with $|q_j-z|\le\Delta<z$. On cells abutting $s=0$ the difference carries an explicit factor $s$, so the error is quadratic there. Both signs and the needed positive denominator checks are present. For independent verification [angles.py](../angles.py) uses the different error $-\nu_j\Delta^2/(z(z-\Delta))$ obtained by applying $\log t\le t-1$ to $z/q_j$. The derivatives are evaluated directly as complex intervals via $(z_j^2)'=-2\zeta_j z_j^3/p$. The proof of the resulting rectangle bounds is in the [common audit](../README.md). Every rounding direction is included in the independent intervals. Positive factors at zeros give vanishing modulus, and the negative nonreal factors have $a_j<p$ so cannot vanish on the integration line.

## Signed cubic cancellation

For $P_j=(r-p)/(r-\zeta_j)$, separate the linear term in $f=N^{-1}\log U$. The rest of the normalized log near zero is
$$
 -\log(1+i x\theta)+
 \sum_j\nu_j\left[\log(1+iP_j\theta)+\log(1+i\bar P_j\theta)\right].
$$
The third derivative of $\log(1+iP\theta)$ at zero is $-2iP^3$. Thus $f'''(0)=iC$ with
$$
 C=2x^3-4\sum_j\nu_j\Re(P_j^3).
$$
The real factor contributes $+4\alpha$ because $P_0=1$. The fourth derivative on $|\theta|\le\tau=15000/\sqrt N$ is bounded in absolute value by
$$
 (1-18\tau)^{-4}\left(6x^4+12\sum_j|\nu_j||P_j|^4\right).
$$
Here $|P_j|<18$ throughout by the root geometry, and $\tau/(1-18\tau)^4<.026$ at the smallest $N$, decreasing thereafter. Integrating once proves the second bound on $|f'''|$. The unsigned $2W$ remains a valid simultaneous upper bound, so taking the minimum preserves the estimate.

I checked the signed real-part formula of [the original script](../../../a37/ratio/secant/saddle.py) by expanding $(t+i b y)^3$. The [independent calculation](../radial.py) instead uses $P_j=p x/(p-\zeta_j(1-x))$ and direct complex powers over $0\le x\le1$. It verifies $.000008<\beta<2$ and both required comparisons of the minimum with $105\beta$ and $5000\beta^{3/2}$. The central region still contains $|v|\le10$ since $15000\sqrt{.000008}>10$. The old tail estimates and the $.1/\sqrt N$ integral lower bound remain valid. The new exponent cost 11 in the gamma comparison gives $.1\sqrt{2\pi}e^{-12}>10^{-6}$ and the same reciprocal integral bound.

The gain from keeping the cubic sign is substantial at $x=.021$. Uniformly over the rounding intervals,
$$
 2W>.0109,\qquad
 .0014<\min(105\beta,5000\beta^{3/2})<.0015,\qquad
 |C|+.026F<.000085.
$$
This points out where relying on the earlier absolute-value estimate alone would fail. See [the witness](cubic.py) and [its output](cubic.log), reproduced by the cubic check below.

## Remaining transfer

The Fourier-line upper bound now has a negative coefficient on $\log|w|$. Its argument stays away from zero since all $\beta>0$. The sign-sensitive handling of near zeros in both implementations treats only positive coefficients by freezing an upper bound. The independent midpoint Taylor check and the original chord check both pass. The new $D_0/R_{D_0}>.897$, $R_{D_0}<2.265$ and $R_{D_0}-D_0<.233$ give all required sign and monotonicity conditions on both sides of the unit circle. The long cost has prefactor at most $300\cdot40\sqrt m\cdot8\cdot10^4m^2<10^{12}m^5$. Thus the full operator argument, including conversion from the induced fourth norm, carries through.

## Optional obstruction at $2.03025$

I also checked [the parabolic slit obstruction](../../../a37/ratio/barrier.md), which concerns the Fourier and residual majorants (1) in that note. Its conclusion only restricts this method. It does not enter the packet upper bound. The original script reproduced its log. The auxiliary commands for the cubic witness and [independent obstruction verification](barrier.py) are

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 14 venv/bin/python -B sprint/a20/ratio/secant/cubic.py --secant
taskset -c 14 venv/bin/python -B sprint/a20/ratio/secant/barrier.py --secant
~~~

In the obstruction notation the favorable error $E(k)$ is no greater than the actual cap cost since $I_-$ is nonincreasing and the final constant error is positive. For finite $J$ the Gaussian Cauchy–Schwarz step gives $JP(x)\ge [x(x+d)/(x+d+c/2)^2]^m$, which implies (2). In the polar integral for (3), the first range integrates exactly against $R^{m-1}$ after dropping the Gaussian. From $.3184$ to $.45$ its exponent per $m$ is at most $-g\cdot.3184$. From $.45$ to 20 the maximum of $1+\log(hR)-(h+t)R$ is bounded above by $-\log(1+t/h)$ over all positive $R$. Above 20, $hR\ge6$ gives the stated linear decay. Together with $B(t)>-.08$ from $h=1$, the prefactor is covered by $1/m+\log(20/.3184)+1/(3m)<10$ after removing $\sqrt m K$.

The cosine integral formula follows by factoring $2u(z-\cos s)=(1-u e^{is})(1-u e^{-is})$. Its finite cosine expansion extends to the slit by the integrable logarithmic limit, including both endpoints. The signed density of the potential is allowed because only harmonicity and the specified boundary inequalities are needed. The denominator on the slit has roots $X$ and $ia/b-X$. The symmetry $s\mapsto\pi-s$ and complex conjugation permit the half-arc test. The potential vanishes on the imaginary axis and tends uniformly to zero at infinity. Since $|P|\le1$, truncation followed by the subharmonic maximum principle gives the stated bound in the slit domain.

The independent checker evaluates the potential from both quadratic root pairs, selecting the small Joukowski root by a certified modulus comparison. On the slit it evaluates the boundary value directly as a cosine polynomial. It bounds $E$ at the left endpoint of each of the 8192 intervals and the infinite tail by considering the cap terms up to the first $kx_j\ge1$. From then on they are simply the decreasing $e_j$. For the linear comparisons it rounds both coefficients and $t$ down to multiples of $2^{-70}$, and the tested exponential up to that mesh, then compares integers. All 2049 nodes passed against all 8193 lines. The second derivative uses $|w'|\le a+b$, $|w''|\le a+2b$, the cosine polynomial error and the elementary log derivatives from the proof. [The independent log](barrier.log) gives a bound below 16, sufficient for the interpolation cost below $2\cdot10^{-6}$. The real-point margins exceed $.000043$ and $.000172$ at $D=2.03025$ and $2.030$ respectively. Monotonicity of $c+2d$ and the estimates in (3) then give both advertised lower bounds on $JK$.
