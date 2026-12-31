# Integer squared distances without a sign rule

December 31, 19:45 UTC. Run a direct test of the mixing problem in the reader's note. If all squared distances are integers, translation to a site puts the packing on $U/\sqrt2$ for an even integral lattice $U$ (work in the span). Conversely the only forbidden nonzero differences on this grid are squared norms one, two and three in packing units. We allow both odd residues, with no restriction on periodicity in the main problem. The [parity paper](../defect/color/README.md) already handles ordinary integral lattices in packing units.

## First decision

Test $U=E_8^2$ then $D_{16}^+$ with periods $4U$ in unscaled coordinates. The distance function for the finite quotient uses the least squared norm in a coset of $4U$. On both grids the target occupied fraction is $1/4096$. First run the pair LP by automorphism orbits. This is a Delsarte LP on the group, where the Fourier constraint is a finite transform. If the bound is sharp, test lifting the certificate to the full character torus without imposing periods. If weak, identify the missing values using an actual equality configuration and try a marked argument. The earlier finite [reciprocal grid](../sparsegrid/README.md) has much lower ambient density.

This test is independent of the current quarter-denominator problem **with** a sign rule. Approximation by rational periodic packings alone gives no such sign rule on unrestricted packings.
