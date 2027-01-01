# Short-shell moments and periods on the entire grid

January 1, 21:48 UTC. On the reciprocal grid $G$ of Barnes–Wall we have a local sharp bound if squared distance five is absent, and a contact ceiling of 4320 even without that condition. Try to prove a stronger bound with a strictly positive price for missing periods, using both the contact ceiling and the distance-five exclusion. Seek a contact deficit price which would let us allow a few distance-five pairs at no net cost. A positive trigonometric polynomial can also give stability after a finite sum of squares decomposition, as on the two-layer grid.

On the frequency torus sample the functions with physical coefficient at squared norms 0, 2, 3, 4, 5 respectively
$$
   1-t,\quad (1-8t/9)/32,\quad (1-b)/512,\quad t/4320,\quad b/18432 .
$$
Each has mass one in every phase. With characters trivial on $4G$ a ratio of $1/16$ between the last coefficients worked in the earlier computation. On the continuous torus it fails by about seven ten-thousandths. A preliminary fit with slightly higher ratio passed its sample only.

Direct squared polynomials can use frequencies from any translate of the reciprocal grid. Try several shifted balls of frequencies, exploiting symmetries fixing their center. On the dual side, consider a real autocorrelation normalized to one at the origin with zero coefficients at 2, 3 and 5, at most 4320 total at 4 and nonnegative everywhere. Subtract the density (as an occupation fraction of $G$) and test positive definiteness on indicator vectors of finite cells permuted by the group fixing a chosen exponent. Average over whole-grid isometries to use the same correlations everywhere. This should clarify whether the method has room and when an exact sum of squares is worth trying.

Independently, if every short-shell test is saturated without distance five, the ordinary signed-axis decomposition appears to force enough contacts around each inner site to force 4320 at arbitrary occupation. The remaining difficulty in that route is the exceptional pair of eight-dimensional blocks.

## First successful numerical fit and exact projection

The center-zero exponent ball through five appears sufficient. For the same program truncated at squared norms three and four the best calculated no-five ratios were 1.00602 and 1.00038, allowing the other shifts at four. The order-five variant returned the target within the solver tolerance. Impose all zeros needed by copies of Barnes–Wall with permuted coordinates. To normalize, give physical coefficients at norm four total weight 1 on $B$ and 120 off $B$. The required density ratio now follows from the mass at the origin and a nonnegative difference at $2p$ for $p$ a Barnes–Wall contact.

Using only two stabilizers, the rational fit gives positive definite Gram matrices of orders 40 and 29. The full coefficients at five are less than 0.088 of the coefficient at four, and the proposed difference term has weight greater than 1/6000. The coefficient at seven has helpful sign as well. This is still a candidate awaiting replay of the orbit sums and exact signs separately. The sharp upper bound with five absent itself was already obtained by local counting. The new target is an explicit transfer and period cost without a phase-count assumption.

## Verification

The exact projection passed. See the [proof and reproducible tests](README.md) for all constants and the local divergence argument. Primary and alternate enumeration, sanitizer and clean primary export passed. The first challenge is now the averaged comparison of five counts to seven counts and contact deficits.
