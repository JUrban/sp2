# A possible sharp lattice kissing proof via the contact involution

Working note. The conjectural conclusion of this note is separate from the proved restricted density bound in bridge.tex. Use shortest squared length 4 and $n$ opposite pairs. If two shortest vectors have product two, completing the triangle gives a third shortest vector. For any three distinct lines the squared length of any signed sum of representatives is either zero or at least four. These two observations are the only lattice-specific ingredients in the most encouraging numerical test.

## Sampled primal

Test the distribution of triples of distinct shortest lines, classified by absolute inner products $a,b,c$ and the sign of their product. Require the matrices of projected Gegenbauer kernels, grouped by the first two angles, to be positive semidefinite. For odd degrees omit the zero angle, and for even degrees include it. For degree zero use the covariance inequality. When $x\cdot y=2$ replace $y$ by $x-y$ in the triple. With $z$ outside this contact triangle the operation is an involution, so the two signed types have equal counts. One ordered completion per ordered contact pair belongs to the exceptional type $(2,2,2,-)$.

On grids of mesh $1/d$ up to $2-1/d$, $d=3$ through 12, use these constraints with the first four projected degrees. At 2160 lines the numerical optimum for total distance of entries to integers appears very close to zero in the successful runs. Some instances fail numerically. These are diagnostics, with no certification or implication for the continuum in isolation. Omitting the involution makes the estimates much worse.

## A continuous dual

Normalize representatives to unit vectors for the projected kernels, but keep the variables $a,b,c$ in unscaled inner products. Let
\[
 K(a,b,c)=\sum_{j=0}^4 u_j(a)^\top A_j u_j(b)\,v^{j/2}P_j^{(15)}\left((c/4-ab/16)/\sqrt v\right),
 \quad v=(1-a^2/16)(1-b^2/16),\quad A_j\succeq0.
\]
Use parity $j$ in $u_j$, with separate values at contacts. Summing over centers and ordered pairs of other points, allowing the two other points to agree, is nonnegative. Let $F$ be the symmetrization over the three choices of center. For an even function $g$ with a separate value at two put $C=F-(g(a)+g(b)+g(c))/3$.

* On triples with no contact, ask for $C\le0$. For positive product take the full cube, and for negative product take the part with sum of absolute products at most four.
* For a contact triangle and an outside point, the three absolute products are $a,b,a+b$ for $a,b\ge0$, $a+b\le2$. Ask that the sum of $C(2,a,-b),C(2,a,a+b),C(2,b,a+b)$ divided term by term by the number of contact edges in the respective triple be at most zero. This accounts for each unordered triple having at least one contact edge exactly once, by summing over the distinguished contact edge.
* At the exceptional triangle the excess is $q=C(2,2,-2)$. There is one such ordered third point per ordered contact edge. If $q\ge0$ the bound still applies after averaging over uniformly random subsets of a given cardinality $N\le n$. Every distinct triple has the same chance to survive, and the exceptional triangle count per surviving edge can only decrease.

Add harmonic squares with coefficients $b_i\ge0$ in even degrees $i>0$. The final upper bound on the nonnegative sum per center is $\sum b_i$ plus the per-center sum over ordered distinct pairs of
\[
 K(a,a,4)+(N-2)g(a)+q{\bf1}_{a=2}+\sum_i b_i P_i^{(16)}(a/4).
\]
Aim for a strictly negative result at $N=2161$, or for a sharp one at $N=2160$ with equality only on integral angles. This could settle an unrestricted lattice kissing problem. A density proof without a length gap still requires other steps.
