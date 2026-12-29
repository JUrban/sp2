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
