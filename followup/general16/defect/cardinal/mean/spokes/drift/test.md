# Application to a finite test with positive tolerance

December 30, 01:36 UTC. Write $U=U_a$ and $B=U*U/16$ for one fixed positive parameter, $W=U*P$ for any packing of minimum distance two. The [local comparison plan](local-plan.md) should give
$$
   \sum_{q\in P} B(p-q)-1
      \le C e^{-\theta d(p,F)}-cD(p).
$$
Here $F$ denotes sites failing a test on 4319 neighbors, and $D$ measures missing contacts and strain. The constants are fixed. The same upper bound works for the per-site mean of $\phi_t(W)$ under the probability measure $U(x-p)dx/16$, where $\phi_t(w)=(w^t-1)/t$ for $-1<t\le1$ with logarithm at zero parameter. Indeed $\phi_t(w)\le w-1$.

There is a strictly positive reserve at every failed test. Use the intermediate exponent $s=(t-1)/2$ between $-1$ and $t$. Then $\phi_t-\phi_s$ is positive except at 1. Its mean at any failed site is bounded below by a uniform constant, by compactness, strict positivity of $U$, and exact recognition by the signed cardinal function. The mean of $\phi_s$ still pays for density since $W\phi_s(W)\ge W-1$. Boundary costs are controlled by exponential tails since $s>-1$.

Charge all sites farther than $L$ from the failures to the nearest failure, costing only a small fraction of its reserve by exponential summability. Within $L$ charge a fixed positive tolerance per site to the remaining reserve. Thus avoiding violations of a fixed **positive** size should suffice for exact density. Uniform truncation gives a finite-radius test with positive tolerance even for these weights, with no loss in the desired density. A uniform margin for the tests remains to be proved. The constants in this reduction are existential.
