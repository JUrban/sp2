# Secant design for ratio 2.031

The [rational packet theorem](../README.md) holds with **$D_0=2.031$** and the same slope $1.23$, modulus range $.99\le\sigma\le1.01$, squared gap $.636615$, $m\ge10^{12}$ and operator bound $300M$. Here are the changes and independent checks.

## Radial inversion

Use the [positive density proof](../positivity.md) with $p=.49995$ and all 222 factors in [data.py](data.py). Keep the first-coefficient adjustment and signed upward rounding. The [coefficient checker](model.py) gives $\alpha>.000004$ and $.79<2\sum\nu_j<.81$, so the polynomial part has degree $<.81N$. All other negative factors have real parts below $p$. The angular decay (3) and its proof are unchanged. The [angular checker](angular.py) uses these new factors.

For the saddle replace (2) of that proof by
$$
 NJ(r)+\log x\ge -11,\qquad .000008<\beta<2,\qquad
 \min\{2W,\ |C|+.026F\}<\min(105\beta,5000\beta^{3/2}),
$$
where
$$
 C=2x^3-4\sum_j\nu_j\Re(P_j^3),\qquad F=6x^4+12\sum_j|\nu_j||P_j|^4 .
$$
The [saddle checker](saddle.py) verifies the real bound on $p<r\le p+.00001$ by the same pole estimate. On $.49996\le r\le 10$ we have $\log x>-10.9$. Within $|r-.5|\le.000005$, $J''>.5$ and $|J'(.5)|<10^5/N$, giving $NJ\ge-10^{10}/N>-.01$. Elsewhere the same bisections certify positivity through $10$ and positive slope beyond. The curvature check uses the same compactification as before. In the central region $|\theta|\le15000/\sqrt N=\tau$ we have $f'''(0)=i C$ and $|f^{(4)}(\theta)|\le F/(1-18\tau)^4$ by $|P_j|<18$. Since $\tau/(1-18\tau)^4<.026$ this gives $|f'''|\le |C|+.026F$, alongside the old bound $2W$.

Thus the same saddle integral lower bound $.1/\sqrt N$ holds. The ratio to the gamma density in (1) of the positive density proof is bounded below by
$$
 .1\sqrt N\,\Gamma(N)N^{-N}s^{1-N}e^{Ns-11}
 \ge .1\sqrt{2\pi}\,e^{-12}>10^{-6}.
$$
All density and reciprocal estimates therefore hold unchanged.

## Fourier lines and residuals

Use the 31 lines of [data.py](data.py), beginning with $\beta=4$ and $B=-1.501$, followed by $\beta=1.5$ and $B=-.711007$. The [Fourier checker](packet.py) repeats the vertical-line, short sum and tail estimates. The finite cap data and checks [are unchanged](../caps.py). The [residual checker](transfer.py) proves (4) of the rational packet theorem with the same $10^{-6}$ saving, now on 299 subintervals plus the tail. The long cost in that proof now uses 300 in place of $150$, still absorbed by $10^{12}m^5$. The comparison for $\sigma<1$ uses $D_0/R_{D_0}>.897$, $R_{D_0}<2.265$ and $R_{D_0}-D_0<.233$, verified in the same checker. The rest of the operator proof applies verbatim.

The numerical search targeted secants for the optimal $B$ as a function of distance. More precisely write $E(\kappa)$ for the maximum of the finite cap terms $e_j-I_-(\kappa x_{j+1})$ and $e_{\rm last}$. At a single radius $R$, the supremal $\mu(\beta+iy)$ allowance in (4) before inserting any margin is
$$
 A(R)-(\beta-g_0)R,\quad
 A(R)=\max_{h}\left[1+\log(Rh)-Rh-
 \max\{\log(h+g_0)+.00001-Rh^2/(h+g_0), E(h+g_0)\}\right].
$$
The search sampled the maximum on a mesh and chose $\beta-g_0$ close to the slope of a secant of $A$ over each of the critical distance intervals. The signed logarithmic weights came from a linear program with constraints as in the rational packet search. These choices do not enter the proof once the parameters are given.

## Replay

From the repository root with Python, NumPy and python-flint, run

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 0 venv/bin/python -B sprint/a37/ratio/caps.py || exit 1
for check in saddle packet transfer angular
do
    taskset -c 0 venv/bin/python -B sprint/a37/ratio/secant/$check.py || exit 1
done
~~~

The optional [search script](search.py) reruns the sampled linear program on the retained candidate supports using NumPy and highspy. It finds a maximum Fourier excess near $-2.35\cdot10^{-5}$ at $d=2$. The numerical optimizer may return different weights, while the proof uses the fixed [data](data.py). The [parabolic slit argument](../barrier.md) rules out $D\le2.03025$ with these residual estimates even if the density and Fourier bounds are chosen freely.
