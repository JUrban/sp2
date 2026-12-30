# Can we force a radial pressure at every scale?

December 30, 07:57 UTC. Let $W$ be the least total squared displacement
needed to spread $N$ sites to continuous density at most $\lambda$.
Maximize $W$ over finite two-separated sets. The [finite rate](quantiles.pdf)
is known and grows like $N^{1+2/n}$ if $\lambda$ is below the optimal
number density $\rho$. What must the hardest configurations look like?

Dual weights $p_i$ assign to each point $x_i$ the region $C_i$ where
$p_i-|x_i-y|^2$ is positive and largest. At the optimum all have
volume $1/\lambda$. With $b_i$ the centroid of $C_i$, stationarity
requires
$$
 b_i-x_i=\sum_{j:|x_i-x_j|=2} w_{ij}(x_i-x_j)
$$
with symmetric nonnegative weights. Summing against $x_i$ and integrating
by parts with $\phi(y)=\max_i(p_i-|x_i-y|^2)_+$ gives a matrix identity
$$
 \sum_{i<j} w_{ij}(x_i-x_j)^{\otimes 2}
 +\lambda\sum_i \int_{C_i}(y-x_i)^{\otimes 2}\,dy
 =\frac{\lambda}{2}\int\phi(y)\,dy\, I .
$$
Here assigned sites need not lie inside their own cells. Forces use only
true contacts. The formula suggests a pressure condition for a
counterexample to the sharp bound.

Pick sizes with increment $W_N-W_{N-1}\gg N^{2/n}$. This forces *every*
weight $p_i$ to be of order $N^{2/n}$ at a maximizer. In normalized
coordinates, the distribution of sites puts a fixed amount of mass in
a bounded neighborhood of each of its points. Equality arguments in
the finite rate proof should force a uniform ball in the limit by
Brunn–Minkowski, with no outliers. The displacement should then be
radial uniformly at every site. Can we recover the full local contact
stress from this information? The positive balance equation for a
periodic pressure on its own allows stress supported on just a few
long strings. Aim to exclude such behavior in a finite witness.
