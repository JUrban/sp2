# Let the weights choose the root

The [one-direction kernel](../cyclic.pdf) with $p(x)=-K(0,x)=K(x,x)/2$ satisfies $p(x)>0$ for every $x\ne0$. Indeed apply (1.2) on $\delta_x-e^{-\alpha s}\delta_0$. More generally suppose $K$ is cyclic and symmetric, invariant under simultaneous reflection, and its quadratic form on $p^\perp$ is nonnegative, testing against finite measures. Take any even $b$ with $b(0)=1$ such that
$$
 K(x,y)+p(x)b(y)+b(x)p(y)\succeq 0.
$$
This suffices to make $b$ copositive on finite configurations. In fact for the displacement matrices $P,B$ and any $w\ge0$, summing the inequality over all rooted triples gives
$$
 0\le \sum_i w_i(Pw)_i(Bw)_i .
$$
Minimize $w^TBw$ over the simplex. At every site in the support $Bw$ equals the minimum. Thus the minimum is nonnegative.

Now take any nonnegative finite measure $\mu$ with $A=\int p\,d\mu>0$. The choice
$$
 b_\mu(x)=-K\mu(x)/A+p(x)\langle\mu,K\mu\rangle/(2A^2)
$$
has $b_\mu(0)=1$ and the required property by projection onto $p^\perp$. Apply this to a displacement autocorrelation $\mu$, or a mixture of such autocorrelations. This gives
$\langle\mu,K\mu\rangle\le0$. The weighted Lorentz cone inequality is independent of the variance of the heat sum in the companion paper. It also applies on the Fourier side. The first quartic example unfortunately has the needed negative sign for the tapered and cyclic numerical data, by a wide relative margin at the intermediate scales.

The main target is a stronger test using the hard core. We only need a positive kernel $L$ on $|x|\ge2$. For all realizable triples of distinct sites require
$$
 \sum_{\rm cyclic} L(x,y) \le \sum_{\rm cyclic} [p(x)b(y)+b(x)p(y)]
$$
and for nonzero displacements $L(x,x)\le 2p(x)(b(0)+b(x))$. Then the weighted inequality holds with $p(0)=0$ and $p>0$ on the tested distances. If $p$ has zeros it suffices to verify copositivity on sets where all pairs have $p=0$. Optimize $b$ against the estimated displacement measure. Can this improve existing inequalities, including those using the shared chord count? Compare the [copositive kernel framework](https://arxiv.org/abs/1812.00274), where the usual constant multiplier gives a related test. Here the multiplier depends on the distance to the chosen centre.
