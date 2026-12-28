# Can different lattice pieces share space at the sharp density?

28 December 2026, 12:15 UTC. [The contact theorem](../contacts/README.md) puts every connected component of marked sites in a model lattice. For this application call a site marked if it has all 4320 model contacts, without a requirement on the status of its neighbors. The question is whether the marked sites alone have density at most $1/16$ in number, even with arbitrarily many different orientations.

There are two separate problems.

1. For a union of arbitrary subsets of model lattices, how far apart must distinct pieces be for a sharp upper bound? This question makes sense without extra neighbors. The covering radius gives $2\sqrt3$ immediately. Try to prove $\sqrt8$.
2. How close can two marked sites with different models be? The proof for eight deletions rules out distances two. The ordered-sums estimate on one star gives $4/\sqrt3$. The points at closest approach put constraints on **both** orientations. Individual constraints at the second point only consult distances to the 4320 contacts of the first point. Numerical tests in the first frame suggest that additional information is needed to force $\sqrt8$.

## A sufficient interpolation condition

Fix a model lattice $L$. Suppose that at almost every $p$ there is a probability $\mu$ on $L$, supported on sites within squared distance $c$ of $p$, for which the function

$$F_\mu(h)=\sum_{x\in L} \mu(x)(c-|x-h|^2)_+$$

has a global maximum at $p$. Then a union of subsets of isometric copies of $L$, with different pieces separated by at least $\sqrt{2c}$, has density at most the lattice density. We want $c=4$.

Indeed one may assume $\mu$ has mean $p$, by looking at the untruncated quadratic. For a subset $A$ put $\alpha=\mu(A)$, $m=\sum_A\mu(x)(x-p)$ and $\ell=\sum_A\mu(x)(c-|x-p|^2)$. Maximizing the untruncated quadratic on the complement of $A$ gives

$$ |m|^2\le (1-\alpha)\ell . $$

Taking every subset is equivalent to global maximality. For different pieces $i,j$ the separation gives $2m_i\cdot m_j\le-\alpha_i\ell_j-\alpha_j\ell_i$. Squaring the sum of the $m_i$ yields

$$0\le \big|\sum_i m_i\big|^2\le (1-\sum_i\alpha_i)\sum_i\ell_i.$$

At almost every point $p$ this gives $\sum_i\alpha_i\le1$. Use lattice-equivariant choices separately for each model, for example by minimizing the sum of squared masses over the feasible compact polytope on a bounded fundamental domain. The constraints on the polytope are linear in the weights if written as $F_\mu(h)\le F_\mu(p)$ for each $h$. A measurable choice suffices. Integrating gives one covolume per occupied site. For finite sets the volume of the union of balls of radius $\sqrt c$ is at least this much. This argument also allows different lattices satisfying the same condition.

One stronger but convex sufficient condition for the first step is to find probabilities on the transformed sites $u=(x-p)/\sqrt{c-|x-p|^2}$ with mean zero and covariance bounded above by the identity. Then use **these** weights in the cross-piece argument, with $m=\sum_A\mu u$ and $\ell=\alpha$. The projection onto any unit vector is mean zero with variance at most one, so $|m|^2\le\alpha(1-\alpha)$ by Cauchy–Schwarz. Cross products are at most $-1$. This second criterion uses a different choice of masses from the first.

Try optimizing at points near a deep hole, along a contact ray, a shortest dual vector, and points chosen in a fundamental domain. Test a method on actual lattice data before committing to a proof. Neither interpolation nor the compatibility at short separations is assumed.
