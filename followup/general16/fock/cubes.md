# The simplest version uses only cubes

07:35 UTC. The entropy argument does not require the holomorphic kernel. In $\mathbb R^n$ take any measurable unit vector map with
$\int k_x k_x^*\,\lambda\,dx=I$
and uniformly small tails for the squared pairings. A single orthonormal vector per cube of volume $1/\lambda$ works. Its Gram determinant **is the indicator of distinct cubes**.

Choose independent centered Gaussian moves with variance $\sigma^2$ per coordinate. For any fixed $\sigma>0$ the existence of an exponential lower bound on the chance that all sites land in distinct cubes, uniformly over finite two-separated sets, is equivalent to maximal density at most $\lambda$. At $\lambda=1/16$, $\sigma^2=2$, in dimension sixteen the required bound can be taken as $e^{-2N}$. The limiting logarithmic cost per center is $H(\rho/\lambda)/(\rho/\lambda)$ as $\sigma$ tends to infinity, provided the true optimum $\rho$ is at most $\lambda$. If $\rho>\lambda$ the supremal cost per center is infinite at every fixed width.

Present the cube probability first, with the general frame version so that the Gaussian kernel has a concrete application. Treat the more detailed fixed-width asymptotic for complex Gaussian kernels separately. Investigate analytic or combinatorial means to lower-bound this probability. In particular the independent-coordinate structure makes elementary rearrangement and induction possible candidates.
