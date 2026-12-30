# Exact cancellations for the 288-point moment test

December 30, 00:20 UTC. Use centered positions $p$ scaled so $\sum |p|^2=288$ and assume squared distances at least $3/2$. Suppose $p=c_i\pm v_i$ in pairs. Set $Z=|p|^2-1$, $A_i=1/4+d_i/2$ where $d_i=|c_i|^2+|v_i|^2-1$, $H_i=c_i\cdot v_i$. For a third point $p$ the product in the design proof, divided by four, becomes
$$
   \big[(A_i+Z/2-c_i\cdot p)^2-(H_i-v_i\cdot p)^2\big](H_i-v_i\cdot p)^2 .
$$
Keep the signed contributions of $p$ in its own pair. The moments at degrees 2 to 4, with unnormalized sums, differ from uniform spherical moments by tensors $E_j$. For one pair, bounding the errors linearly is enough to find a near antipode. After pairing, that estimate would be much too costly. Sum the errors with their signs instead.

* In the quartic terms, $\sum v_i^{\otimes 4}$ is half the actual fourth moment up to terms with at least two factors $c_i$. Thus the largest term is $-\|E_4\|^2/2$ and an extra negative multiple of $\sum Z^2$.
* The same calculation in degree three puts $-\|E_3\|^2/12$ on the right, since the term is $-2A_i E_3(c_i,v_i,v_i)$.
* The second degree terms contribute $\|E_2\|^2/32$ and $\langle E_2,\sum Z pp^t\rangle/8$ up to errors. The last tensor is $\operatorname{tr} E_4-E_2$. With the quartic loss this leaves a negative multiple of $\|E_2\|^2$, by symmetry and trace-freeness of $E_2$.

The target is $\sum |c_i|^2\le300\sum Z^2$ once the low moments yield a pairing. It would be interesting to sum against a more general distribution of pairs in place of a perfect matching.

## Related paper

[YouJun Cheng, A one-sided quartic bound for spherical codes and the optimality of Kerdock codes](https://doi.org/10.5281/zenodo.24087876) already treats unrestricted spherical codes in high dimensions. Cheng's quartic on the two scalar products with a third point has zero derivative at $-s$ and zero. At $s=1/4$ the loss on a nearly antipodal pair and the main quadratic cost on third points balance at $27/8$. The proof here considers the two signed constraints together and retains an absolute value in the movement of the two midpoints. It allows unequal radii. Neither result applies to a whole infinite packing without additional work.
