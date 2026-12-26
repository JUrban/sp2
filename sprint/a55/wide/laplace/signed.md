# Signed connector bound from dimension $5\cdot10^9$

For every integer $n\ge5\cdot10^9$ the unrestricted packing density satisfies
$$
 -\log_2(\Delta_n)/n\ge\tfrac12\log_2(2\pi/e)+2.4386\cdot10^{-8}.
$$
The [variable contour](contour.md) gives a stronger result from $5.6\cdot10^9$ onward. This note treats $m_0=2.5\cdot10^9\le m=n/2\le m_1=2.8\cdot10^9$.

Use the [ratio 2.034 packet](README.md) with $L=1.535$, $\lambda=.019$, $\gamma=.011$. The same notation and all kernel and pole estimates of [the variable contour](contour.md) apply. The change is that in the kernel mass bound (9) of [the local displacement proof](../notch.md) the two short connectors are paired by conjugation and integrated at fixed primal energy. This uses the positivity of the original weights after normalization.

## Splitting the comparison

Write $M=m\rho^3$, and use $f_0$ as in the variable proof, so that $F_0\ge-\rho^3 f_0$. Divide the boundary costs by $\rho e^{-M f_0}$. These normalized upper bounds also suffice in the previous proof with divisor $\rho e^{mF_0}$, since their summed bounds are positive. Denote the absolute bound for all the controlled boundaries by $B_{\rm all}$. For the mass estimate, retain absolute values only on the boundaries other than the two horizontal portions $.01\le j\le2L$ with $w/\rho=-j\pm i t_0$. Call this partial bound $B_{\rm rest}$. In particular the vertical portion at $\Re w=-2L\rho$ is still bounded absolutely.

Let $B_{\rm pair}$ be an upper bound on the real contribution from the omitted pair, with the same divisor. In (9) the inequality uses $B_{\rm rest}+B_{\rm pair}$ in place of $B$. Indeed the entire left boundary is traversed upwards when equating the right integral to the left one. The top connector goes to the right, and the bottom one goes to the left. The separate estimate using the Cauchy pole still uses $B_{\rm all}$ everywhere. Consequently the reconstruction upper bound is
$$
 (1.01/L)B_{\rm all}+2.8\sqrt{mb}\,(B_{\rm rest}+B_{\rm pair}).
$$
The earlier monotonicity check applies to $B_{\rm all}$ and $\sqrt m B_{\rm rest}$. Their combined contribution at $m_0$ is below $.638875$ by [signed.py](signed.py), using 1024 cells on the original integrations and 64 for the interval $0\le j\le.01$.

## Connector integral

Write $f(t)=\int e^{-mtq}\,d\mu(q)$, where $q\ge q_0$ is now an individual primal energy. Use the measure
$$
 d\sigma(q)=T^m e^{-mTq}\,d\mu(q)
$$
of total mass $R(T)\le1$. For $\alpha=(Tq-1)/b\ge-\gamma$ and $\zeta=j-it_0$ put
$$
 \begin{aligned}
 E(\zeta,\alpha)&=\frac{D(1+\rho\zeta)-pZ(1+\rho\zeta)+1+\log p
               +h(-\rho\zeta)-\alpha b(pZ(1+\rho\zeta)-1)}{\rho^3}+f_0,\\
 W_*&=e^{b\zeta^2}\left(\frac{1+r}{r+S(\zeta-\epsilon)/L}\right)^2 .
 \end{aligned}
$$
This is obtained by substituting $d\sigma$ into the first formula for $H$ and using $Z(1-w)$ with $w=-\rho\zeta$. Thus the normalized sum of both connector contributions is the integral against $d\sigma$ of
$$
 \frac1\pi\int_{.01}^{2L} \Im\big(W_* e^{M E(\zeta,\alpha)}\big)\,dj .
 \tag{1}
$$
The imaginary part results from the orientation just described and $dw/(2\pi i)$. The primal sum is finite.

For $-\gamma\le\alpha\le.2$ use the complex Taylor enclosure $E=A-\alpha B+\delta$ with
$$
 \begin{aligned}
 A={}&V(\zeta-\epsilon)+P_*(\zeta-\epsilon)-P_*(\zeta)
 +(k-1+\lambda)\zeta-\frac{\pi^4\rho}{288}\zeta^4
 -\frac{\pi^4b}{225}\zeta^5+f_0,\\
 B={}&\zeta+\chi\rho\zeta^2,\\
 |\delta|\le{}&36\rho^3|\zeta|^6+4b|\zeta|^3+
 .2p\cdot10.3b|\zeta|^3/6.
 \end{aligned}
$$
Indeed use the series and reflection (1) of [the local proof](../notch.md#cost-of-the-left-boundary), with $pZ(1+v)=1+v+\chi v^2+O(p\cdot10.3|v|^3/6)$ from the third derivative bound. For $\alpha\ge.2$ the modulus at $.2$ suffices since
$$
 (p\Re Z(1+\rho\zeta)-1)/\rho\ge j-p\cdot2.85\rho|\zeta|^2/2>0
$$
on the integrated portion. Only the exact value at $.2$ is enclosed in this latter calculation.

The script uses 1024 closed intervals covering $[.01,2L]$, with complex balls for the functions on each interval and the full absolute error allowed separately on the real and imaginary parts. For $\alpha\ge.2$ it checks $\Re E(\zeta,.2)<0$ and sums the absolute upper bounds using $M=m_0\rho^3$. For smaller $\alpha$ it bisects the rectangle $[m_0\rho^3,m_1\rho^3]\times[-\gamma,.2]$, summing upper bounds for the signed integrand in (1). The sums include the mesh width divided by $\pi$. On every accepted rectangle, (1) times $2.8\sqrt{m_1 b}$ has a common positive upper bound $.322391$ that also covers the absolute calculation above $.2$. Hence integration against the positive measure of mass at most one yields
$$
 2.8\sqrt{mb}\,B_{\rm pair}\le.322391.
$$
This proves the strict comparison $.638875+.322391<.99$. The rest of the reconstruction and the finite weighted inequality follow unchanged. The claimed gain follows by $\gamma b/(2\log 2)>2.4386\cdot10^{-8}$.

Run the checks of [the variable proof](contour.md) and from the repository root

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 13 venv/bin/python -B sprint/a55/wide/laplace/signed.py
~~~

See [signed.log](signed.log) for directed values.
