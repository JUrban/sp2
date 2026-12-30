# Sharp finite sandwich for every convex increasing cost

07:42 UTC. There is an elementary improvement on the moment estimate in [the plan](quantiles.md). Maximize cardinality in the closed ball of radius $R_\rho+2$. For every $2<r\le R_\rho+2$ the number of sites inside $B_r$ is at least $\rho\kappa_n(r-2)^n$. Otherwise discard those points and insert a translate of a portion of a periodic packing in $B_{r-2}$, using the expected count under translations and approaching the maximal density. Take the nearest $N$ sites. Since the count is integral, the $k$th radius is at most $2+R_\rho ((k-1)/N)^{1/n}$ by taking limits from above. Meanwhile a uniformly chosen destination under an admissible assignment has radius quantile at least $R_\lambda u^{1/n}$.

For any increasing convex cost $c$ the increasing coupling of radii minimizes $c((r'-r)_+)$. Thus on this one array all assignments have mean cost at least
\[
            \int_0^1 c\big((\Delta u^{1/n}-2)_+\big)\,du .
\]
Together with the upper argument this gives worst normalized $L^p$ cost within **two** of $(n/(n+p))^{1/p}\Delta$ for every $p\in[1,\infty]$. In particular the discrepancy is independent of dimension. The comparison works in an arbitrary norm with its own unit ball volume. The lower argument applies to every prefix of the array, using the corresponding shorter radius.
