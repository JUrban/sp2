# Can we include the moving shared sites?

December 29, 19:16 UTC. In the [common-grid theorem](../common.pdf) the disjointness assumption enters twice. The linear term involving $J$ is no longer small at shared sites. In the nonlinear part a jump into a shared site can change the displacement without directly changing $g=fd$. Test the first issue separately.

## Proposed matrix test

On $M=D_{16}^+$ or $E_8\oplus E_8$ let $\phi_j(t)=\sum_{|v|^2=j}\cos(v\cdot t)$, and put
$$
 K=1+\phi_2/32,\qquad F=480+30\phi_2+\phi_4,\qquad
 G=4800 K-F,\qquad U=1080 K I+\nabla^2 F.
$$
Seek
$$
        (\nabla F)(\nabla F)^T\preceq
          32000 K(U-G I/8).
$$
A positive answer would pay for both the sampled derivatives and the mixed term, by extending the test on $X$ to a convolution on $M$. The cost of the new derivative correction uses $1/3072^2$. The available coefficient from the Hessian is about $0.003724$, with a loss of about $0.000457$ times the scalar contact energy. On retaining only support on $X$, $G$ is exactly the scalar contact Laplacian and $U$ its longitudinal version. Check the tail arithmetic including directions with large longitudinal component.

At $K=0$, $F$ and its first two derivatives vanish by the character calculation. Near the origin of the frequency torus $U$ and $G$ vanish to order two. Direct tests on a few axes and random directions looked favorable in both lattices. For the first case set $u_i=\cos t_i$, $s=\sum u_i$, $b=\sum(1-u_i^2)$, $d=\sum u_i(1-u_i^2)$, $e=\sum(1-u_i^2)^2$. Then $16K=s^2+b$, and the integral part of $F$ is
$$
 \tfrac23s^4+\tfrac43s^2+4bs^2+2b^2-\tfrac{16}3ds-4e.
$$
Add $2^{15}(\prod\cos(t_i/2)+\prod\sin(t_i/2))$ for the remaining part.
## First reduction for $D_{16}^+$, 19:26 UTC

A trace-free root term may be added to the lower block since its frequencies disappear on restriction to $X$. Write $\Psi=-\nabla^2\phi_2$ and add $6(\Psi-\phi_2 I/8)$ to $U-GI/8$. The block matrix with top $32000K$ and coupling $-\nabla F$ should now have a finite polynomial proof. Fold each angle into $[0,\pi]$, allowing either sign on each of the two half-angle products. With $c_i=\cos(t_i/2), h_i=\sin(t_i/2), u_i=\cos t_i, w_i=\sin t_i$ subtract the following positive blocks.

* In the lower block use $16 r r^T$ where $r_i=2(u_i-c_i+h_i)$.
* When the cosine product has sign plus, use the dyadic block on $A=\prod c_i$ and $B_i=(w_i/2)\prod_{j\ne i}c_j$ with constants 100000, 34560, 14336. For a positive sine product use $h_i$ in place of $c_i$ and reverse the sign of the coupling.

Write $\tan(t_i/4)=x_i/(1+x_i)$ with $x_i\ge0$. Clear the denominators $\prod_i(1+2x_i+2x_i^2)^4$. Out of 735471 possible multisets of exponents only 103 needed a correction in a numerical trial. Use a scalar multiple of the identity and the elementary inequality replacing two equal exponents $k,k$ by $k-1,k+1$, averaged over permutations. The remaining matrix coefficients are predicted to be positive semidefinite. The exact test is next.
## Nonlinear issue at 19:31 UTC

The exact test also passed with top coefficient 30000 in the $D_{16}^+$ case (8830f40). This is small enough to use the original curvature inequalities with room to spare. Another check is running on the full polynomial matrices.

Two changes should handle the nonlinear terms with shared sites.

1. In a reference containing a nontrivial exchange, orient contacts by positive component along the common vector of weights times movements. The undirected graph on classes modulo $2M$ is connected by rigidity, and the orientation is balanced by opposites. Hence it is strongly connected. Start and end a directed walk at one **nonshared** site class. The amplitudes $m/f$ may decrease only slightly at any step by separation, and they agree approximately at the ends. This proves the ratio bound at the shared sites too, with no bound on differences of $f$ there.
2. On cells occupied just as in $X$, retain the movements there as a separate field on $X$. Its contact differences cost a bounded multiple of the energy scale by the jump estimates. Use the first-moment lemma of the [earlier argument](../../phase/phase.pdf) to control the nonlinear part within this field by openings weighted by the squared length of $g$. For interactions with other cells, the weighted Korn estimate on the retained field gives the required expansion with cost $\sqrt\epsilon$ times the energy norm when there is a vanishing factor. All cross terms with other cell choices occur at jumps or use the second-difference error of the cell expansion.
