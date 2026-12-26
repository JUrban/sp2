# Solo 16D search, 26 December

Start at commit 3933e9c with the verified upper bound 0.022860998147921 on occupied volume fraction. Keep the two original replay paths for comparisons. The known Barnes–Wall construction has density about 0.01470816. Any bound above it leaves an optimality gap.

## Questions in order of leverage

1. What does the dual radial measure price? Recover the mass at contact and at each jump, and use it to predict which cap, angle, power or variance terms are worth an expensive solve. Compare predictions with full radial refits.
2. How much does increasing the projected Gram degree from 18 to 20 or 22 help? First try the supplied search with the existing three cutoffs and two nearby ones. Track the gap between the exchange objective and certified count. Improve the search if it spends most of its effort on repeated constraints or ill-conditioned Gram blocks.
3. How much can the proof retain from each neighbor? Test full root variance, non-power weights, joint pricing of missing edges and conditional moments. A replacement needs a proof of the local inequality, the passage to arbitrary packings and replayable sign checks.
4. Is there a stronger restriction coming from other centers or other shells? Test constraints against the apparent extremal distance distribution before building a general verifier. Keep lower-density constructions and restricted hypotheses distinct from unrestricted upper bounds.

## Promotion

Use a fresh local worktree, no external pushes. Record exact witnesses and clean-room replays. A floating-point optimizer value alone is not a bound. C11 and integer subdivision sign tests plus two radial implementations are available for the base method. For new inequalities record any common dependencies explicitly. Only quote relative reductions with a named comparison value. No proof assistant is required.

## First checkpoint

After the first two new certificates the reduction from the start is 0.1099%. See [the common-neighbor proof](common-neighbors.md). The common-center step uses negative radial slack in regions the dual mass misses. The shorter step and 0.004 tolerance made a measurable difference. The next steps are to integrate the extra angular room into the semidefinite program and price the resulting kernels together.

The older exporter adds a diagonal guard in a shifted Chebyshev basis. Its contribution to the count involves the sum of squared basis values at one. With guard 2e-14 it adds 75.85 at degree 20 and cosine 0.625, or 2268.87 at degree 22 and cosine 0.630. Use the basis in which all but the first coordinate vanish exactly at one. Reconstruct the tiny last coefficient of each column by rational interpolation and add the guard there before final rounding. Require positive definiteness on the stored coefficients.

Search questions after the kernel trials include using separate weight functions for positive-degree harmonics, testing whether mixed-cap cancellation helps on complete triangles, and strengthening the common-center bound by projecting perpendicular to the long edge.
