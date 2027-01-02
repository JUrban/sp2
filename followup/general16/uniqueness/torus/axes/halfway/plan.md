# Can the full quadratic midpoint test detect the ten-label example?

Use the law at $n=10$ in the [tenth harmonic paper](../tenth/README.md). Every nontrivial translation character block of the label moment table is PSD. The only possible negative contribution is on the block at label character zero, corresponding to all spatial frequencies $\xi\in B$. Within this block remove the mean of the 120 difference counts, using the fixed total. On coefficients $w_v$ of $Z_v(0)$ the covariance divided by $256p_2$ is
$$
 K=-10\Pi_+/7+50\Pi_-/21=(10/9)I+(10/63)\mathsf W_D-(5/252)J.
$$

A midpoint test at $\xi$ on odd squared shell $m$ has coefficients $\sum_{y\in v,|y|^2=m}(-1)^{\xi\cdot y} H(y)$ for polynomial $H$ in displacement. Scalar midpoint tests cannot see the problem. For $\xi=2g,\ g\in G$, the vector is a multiple of $\chi_g$ and its covariance is nonnegative (zero if $g$ has nonsingular label). Otherwise every scalar vector vanishes. Indeed the extraspecial sign changes and translations $S_aT_b$ act trivially on both $G/B$ and $B/2G$. At fixed nonsingular label $v$ they send a lift to every one of its 256 residues modulo $2G$, since a length-three representative cannot be fixed modulo $2G$ by a nontrivial operation. The half-sum and half-difference then belong to $G$, so one is zero by length. No nonidentity permutation by a translation can preserve the unique unit coordinate, and a nontrivial sign cannot be constant on the nine nonzero positions. Thus twisting by a nontrivial character vanishes at every odd shell.

The same argument restricts degree two, where $H$ is a traceless symmetric matrix. At $\xi\in2G$ all these coefficients vanish. At other frequencies the covariance character of $S_aT_b$ singles out only one line in the space of traceless symmetric matrices, or zero. Reduce by automorphisms of $B$ to $\xi=2e_0+2g$. The needed transitivity on nonzero singular elements of $B/2G$ follows by looking at the 4320 minimal vectors in $B$ (32 per class). In these coordinates the line is diagonal. For label $v=(l,s)$, $l\cdot s=1$, the coefficient takes the form
$$
 \chi_g(v) F_l,\qquad F_l=\tfrac14\sum_i (-1)^{l\cdot i}D_i ,
$$
up to a scalar depending on $m$ only, where $D_i$ is the diagonal of $H$. This follows from affine plane sign changes, the translation permutation and $\mathrm{GL}(4,2)$ transitivity on the labels. For $m=3$ the scalar is nonzero. The eigenline has character $(a,b)\mapsto(-1)^{l\cdot b}$. If $g$ has constant half-mask the covariance is positive semidefinite. Otherwise $g$ has label $(k,t)$ with $k\ne0$, $\sigma=(-1)^{k\cdot t}$. Restrict $K$ to these coefficients. After multiplication by $63/80$, one gets
$$
 7\sum D_i^2 + 7 F_k^2 + 8\sigma\sum_i (-1)^{k\cdot i}D_i^2 .
$$
Check scaling. The bad eight coordinates with coefficient $-1$ are even in $\xi$ if $|\xi|^2/4$ is even, odd if it is odd. The good eight have coefficient 15. There are genuine negative directions at fixed orientation. An arbitrary midpoint degree-two test therefore detects the ten-label law if it has a chosen orientation. A mixture over uniform rotations may hide them all.

Average over orientation. For each squared frequency condition on the frequency direction $u=\xi/|\xi|$. Then average over $\mathrm O(15)$ in the perpendicular. The quadratic response splits into the scalar on $uu^T-I/16$, the vector $uv^T+vu^T$ for $v\perp u$, and traceless transverse matrices. The last is positive from the total trace. Write $A,B$ for the sums of squared coordinates of $\xi$ on bad/good indices and $X,Y$ for corresponding sums of fourth powers, $M=A+B$. The first two traces up to positive factors have signs
$$
 S=15Y-X-M(15B-A)/8+(14 M^2+14(A-B)^2)/32,\qquad
 V=M(15B-A)-(15Y-X)+7AB/4.
$$
After summing over frequencies above the chosen singular residue at $|\xi|^2=4j$ it suffices to sum over $(2\mathbb Z)^8\times(1+2\mathbb Z)^8$. Exactly half the odd sign choices satisfy the lattice parity, with identical moments. A preliminary check on all $2\le j\le500$ gives positive sums. Aim for a uniform proof of this using theta functions or elementary moment bounds. A proof gives a strict obstruction through all ranges to the precise kind of degree-two midpoint test in the joint numerical run, with the full marked tests through six. Do not mix in higher endpoint degrees without revisiting the covariance.
