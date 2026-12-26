# Extending the exact lattice theorem using the contact graph

Use minimum two, squared lengths 4 or at least $6-2\delta$. Trying $\delta=1/200$ initially. For each pair of shortest lines, $t$ is the absolute inner product. Use $G$ at $t=2$, $F$ at $0<t<1-\delta$, $f$ the ordered count in $F$. These are the units and conventions of shortgap.md. Let $Z$ be the upper bound on the weighted sum of squared harmonic moments in that argument.

## Rational reduction and the cost of a noninteger near 1

Work in coordinates on a lattice basis. A counterexample at smaller covolume may be perturbed to a rational Gram matrix while preserving contact equalities and gap inequalities. These cut out a polyhedron locally. At equality, if the Gram matrix is irrational, its minimal face is positive dimensional. Strict concavity of log determinant then gives lower determinant on at least one side. This justifies rationality also for uniqueness.

At $1-\delta\le t\le1+\delta$ the different representations in one class give equiangular lines in dimension 15 of angle $t/(4+t)$. Indeed the two other partitions in a four-vector relation have squared lengths summing to $8+2t$, less than twice the gap, and each is at least 4. One is 4. If there are 16 representations, the matrix with diagonal $(4+t)/t$ and off-diagonal entries $\pm1$ is singular. Its diagonal is an algebraic integer and rational, thus an integer, hence 5 in our range. For $t=1$ the relative bound gives 36. Every other such pair therefore costs $1/30$ of a class per ordered pair. For $F$ it costs $1/2$, for $t=0$ it costs $1/240$, for $t=1$ it costs $1/72$.

## Codegrees and degrees

Any nonedge has at most 56 common neighbors. At $t>0$ the two signs toward a common neighbor must agree. Such a neighbor gives another representation of the shorter output, and a given representation permits at most one common neighbor because the other two partition lengths cannot both be 4. At $t=0$ a neighbor provides another length-8 line in the same class as $x+y,x-y$. There are at most 14 choices besides these two, with two sign choices and two initial orientations.

Use the link polynomial from the one-gap paper with error correction $\alpha'$ as in shortgap.md. For any set of $m$ vertices $A\subseteq B$ write $k_y=|N_G(y)\cap A|$, $S=\sum_{y\in B} k_y$. The triangles on the neighbors of $y$ and the nonedges in $A$ yield
\[
 (1-\alpha')\sum_{y\in B}k_y^2-(1+\beta) S+56\sum_{y\in A} k_y\le56 m(m-1).
\]
When $B=A$ this improves the upper bound $K(m)$ on average internal degree. For larger $B$, complete squares at the vertices in $A$, then apply Cauchy–Schwarz over $B$. If $S\ge mv$, this gives
\[
 |B|\ge\frac{m(1-\alpha')(v+28/(1-\alpha'))^2}{56(m-1)+(1+\beta)v+784/(1-\alpha')},
\]
provided the right side increases in $v$. To bound mean full degree from below replace $Q$ by $Q+\kappa D$ in the one-gap proof. Use $\sum (b_j+\kappa a_j)^2P_j/a_j$ on $A$ to estimate the Cauchy–Schwarz cost. Choices $-4\le\kappa\le-1$ look effective.

## Spreading and rounding

For fixed $z$ let $U_s(z)$ be the set of contacts $x$ with distance of $x\cdot z$ to $\mathbb Z$ larger than $s$. For $A=U_{2s}\subseteq B=U_s$ every $x\in A$ has at least $d_x/2$ neighbors in $B$. Apply the preceding estimate repeatedly from a singleton with error at least $1/3$. For $\delta=1/200$ this should require about 240 members of $U_\delta$. Thus at most 221 vertices have any error this large. These vertices cannot contain a nonempty set $A$ with every $x\in A$ having half its neighbors inside $A$, by the same upper and lower bounds. The other lines generate all shortest lines by completing triangles in $G$.

For a good line with all errors below $1/3$ its rounded products are additive around every contact triangle. Such functions should all be linear. On signed representatives, write $A_{ij}=\operatorname{sign}(x_i\cdot x_j)$ at $G$-edges and zero otherwise. An additive function satisfies $Ah=\mathrm{diag}(d_i/2)h$. If it is orthogonal to the linear functions, compare $A+10I$ to the entrywise polynomial $(t^3-t)/6$ of the signed inner product. Its only remaining term is $80/9$ times the degree-three harmonic kernel at normalized arguments. The norm of that kernel is at most $n/800+\sqrt{1.792 Z}$, by expanding the square of the zonal polynomial. The entrywise error costs a Frobenius norm using $f$ and $\delta$. Conversely triangle additivity gives $\|h\|^2\ge(1+\min d_i/4)\|h\|_\infty^2$, hence the weighted mean degree has a strong lower bound.

The resulting symmetric rounded form on the span is even on the generated lattice. Estimate its distance to the true form by summing squared errors of the good rows, using lower frame bounds for the whole and for the good part separately. Diagonal errors below two must vanish. Perfection and the even-lattice argument then finish the proof. This route should bypass the Voronoi presentation and index loss in shortgap.md.
