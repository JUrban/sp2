# Can we control every quantile of the movement?

07:41 UTC. For $N$ two-separated points in $\mathbb R^n$ put
$R_b=(N/(\kappa_n b))^{1/n}$, $\kappa_n$ the volume of the unit ball,
$\rho$ the optimal number density, and $\Delta=(R_\lambda-R_\rho)_+$.
There should exist probability laws $\mu_i$ with sum bounded by
$\lambda\,dy$ such that the movement of a uniformly chosen point
is stochastically bounded by
\[
                        2+\Delta U^{1/n}
\]
for a uniform $U$ on $[0,1]$.

To see it for each increasing continuous cost $c$, solve the
semi-discrete transport dual with weights $\alpha_i$ and penalty
$h(y)=\max_i(\alpha_i-c(|x_i-y|))_+$. Order the $\alpha_i$ decreasingly.
The union of radius-two balls at the first $k$ points has volume at least
$k/\rho$ by the optimal-density union lemma. Its expansion by
$\Delta (k/N)^{1/n}$ has volume at least $k/\lambda$ by Brunn--Minkowski.
More precisely for $0<u<1$ and $k=\lceil Nu\rceil$ the expansion by
$\Delta u^{1/n}$ has volume at least $Nu/\lambda$. Thus the decreasing
rearrangement of $h$ at $Nu/\lambda$ covers
$\alpha_k-c(2+\Delta u^{1/n})$. Integrate. One may restrict destinations
to a compact union of balls of radius $2+\Delta$ throughout. Apply
minimax to pass from the optimum for every cost to a single plan for
all costs. Also aim for first-order equality in every convex increasing
cost by a ball at nearly maximal density.

Consequently among all sets of size $N$ the worst cost of distinct cubes
satisfies
\[
    \sup_X(-\log p_\sigma(X))
      =\frac{n N\Delta^2}{2(n+2)\sigma^2}+O(N^{1+1/n}).
\]
Use Proposition 5 for one direction. For the other use nearly optimal
periodic sets, a random translation into a ball, the second moment in
that ball and a chi-square tail for the movement needed to occupy
different cubes. This goes beyond arrays already close to uniform.
The formula holds at each fixed width, with no limit in $\sigma$.
