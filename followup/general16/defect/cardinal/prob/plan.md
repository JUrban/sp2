# Can the modular defect control the signed field?

December 29, 19:58 UTC. Normalize $F(0)=1/16$, $\widehat F=G$, as in the [marked packing paper](../../color/README.md). Let $C$ be the [signed cardinal function](../README.md). Use $G(s)$ at squared frequency $s$ and $H(s)=\widehat C(\sqrt s)/16$. Write $\sigma(s)=\sin(\pi s)/(\pi s(1-s))$.

1. For a periodic packing with counting measure $\mu$, $N$ points in a period cell of volume $V$ and $\rho=N/V$, the ordered pair sum $B$ of $16F$ off the diagonal equals
$$
     N(16\rho-1)+16 V\sum_{\xi\ne0} G(|\xi|^2)|\widehat\mu(\xi)|^2 .
$$
Here the Fourier coefficients are per unit volume. A possible excess density needs enough positive contributions from the forbidden intervals to pay both terms. Can we estimate the second term from the local oscillations of $C*\mu$? The easiest test is $G\ge H^2$. Better bounds could control many derivatives and point evaluations.

2. In [the signs of the cardinal paper](../cardinal.pdf) write $U(t)=L(t)-\beta(t)/6$. Put $P(t)=\psi(it)$ and $Q(t)=U(t/2)$. In the variable $t$ let $\partial=\pi^{-1}d/dt$. Integration by parts for $s>1$ suggests
$$
   G(s)/\sigma(s)^2=\int_0^\infty \frac\pi2\partial^2(\partial-1)^2P(t)\,e^{-\pi st}\,dt,\qquad
   H(s)/\sigma(s)=\int_0^\infty 2\partial(\partial-1)Q(t)\,e^{-\pi st}\,dt.
$$
Both densities look positive, despite the oscillations of the original radial functions. Prove these two complete monotonicity statements with absolute tail estimates and rigorous polynomial or interval checks in between.

3. Call the two variables $T_G,T_H$. From sampled data $2T_H$ looks stochastically larger than $T_G$. A more demanding test compares $T_G$ plus an independent gamma variable of rate $\pi a$ and integer shape $n$ against $2T_H$. It would imply
$$
   G(s)\ge(1+s/a)^n H(s)^2
$$
by Jensen's inequality, simultaneously at all frequencies. Test $n>8$ to control point samples, and see how closely one can approximate the order at zero. Even if stochastic order fails, a Laplace comparison using interval masses might work. Explore the analogous transform of the cosine partner, particularly when it contributes to the price per additional site.

4. A Fourier comparison alone cannot close the packing problem. Test nonlinear consequences first on a field observable smaller than the full spectral energy. Avoid demanding that the signed off-diagonal sum be nonpositive at low density. An isolated pair already prevents that.
### 20:04 UTC · Stronger target after the first tests

Use $x=\pi t$. Include the cosine partner $G_+$ from the marked argument. For $i=1,2$ let $G_i$ denote respectively $G,G_+$ and
$$
         \mathcal R_i(s)=\frac{G_i(s)/\sigma(s)^2}{(H(s)/\sigma(s))^2}.
$$
The three inverse Laplace densities have positive samples. The CDFs near $x=0$ look like constants times $e^{-i\pi^2/x}$ and $x^4e^{-3\pi^2/(2x)}$, respectively, so the exact large-$s$ scales of the ratios should be $s^{15/4}\exp(b_i\sqrt s)$ with $b_i=2\pi(\sqrt6-\sqrt i)$. Write $m_i=(\log\mathcal R_i)'(0)$ and choose $c_i$ to match the first derivative in
$$
    \mathcal R_i(s)\ \ge\ (1+s/6)^{15/4}
                       \exp(b_i(\sqrt{s+c_i}-\sqrt{c_i})).
$$
The match requires $\sqrt{c_i}=b_i/(2m_i-5/4)$. Test these two sharp endpoint inequalities. For small $s$ it looks enough to prove the log ratio has positive second derivative, the difference of the tilted variance and twice that for $H$. For large $s$ use the small-argument bounds on the CDFs. On the compact interval in between, compare Laplace transforms directly by monotone sums. Check two discretizations. The earlier probability ordering with a gamma variable would be weaker for the application.
