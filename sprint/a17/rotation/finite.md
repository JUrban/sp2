# A finite four-column inequality

This is the weighted part of the [three-layer-frame argument](block.md). Use one block profile throughout this section. The edge order on five labels is $01,02,03,04,12,13,14,23,24,34$. The certificate files [profile 0](cert0.txt) and [profile 3](cert3.txt) give one weight $\lambda$ per row in columns 2 through 11. The common-axis bank includes all relabelings, and weights may be divided by their greatest common divisors. The first field of a row and the six fields after the weight will be used below.

## Common columns and first filter

On each common column use the weighted [circle triangulation and two-cut test](../line14.md#5-verification-of-the-rounding-lemma). Its cut vectors $c$ are the indicators of crossings of a two-versus-three partition. All costs use the same grid and denominator as there. The exception test is identical, with the specified threshold in each row. When it holds we can proceed to the next row. Otherwise the test finds a cut satisfying $\lambda\cdot q\le\lambda\cdot c$ for all weights in the bank, where $q_e=f(t_e)$.

The [common checker](orbit.py) reduces the computation by relabeling the five labels. For vertices, choose the largest base-21 encoding of the ten distances under cyclic shifts and reversal, compute the mask of valid cuts once and undo the permutation on the cut indices. These cuts are indexed by the pair forming the smaller class. For simplices unresolved after the one-cut and exception tests, the checker again deduplicates under a single simultaneous relabeling and arbitrary reordering of the five vertices. The tests refer only to the ordered distance arrays and the permutation-invariant bank. Every retained class is verified separately.

Now suppose the ten rounded cut vectors sum to $N$. The [block checker](check_block.py) enumerates all $\binom{19}{9}=92378$ multisets. It tests strict positivity of (1) of the [cost argument](block.md) with the following preliminary bound on $\lambda\cdot b$:
$$
 4\left(\lambda_{34}+\sum_{e\subset A}\lambda_e-
                \min_{e\subset A}\lambda_e\right)
 +2\sum_{i\in A,\,k\in B}\lambda_{ik},
 \qquad A=\{0,1,2\},\quad B=\{3,4\}.
$$
Indeed $F(t)\le t$, so each triangle column costs at most two on the three edges together, with each at most one. For a mixed comparison averaging the two lifts gives at most two in the block. Rows starting with $-1$ participate only in this first filter and the common rounding.

## Capturing odd distances

Let $x_i$ be the four doubled block coordinates of layer $i$ in the axes of $A$, reduced modulo two. In each of the four columns choose a shortest edge of the $A$ triangle, breaking ties arbitrarily. Give that edge mark $c_e=0$ and the other two marks $c_e=1$. Write $H_e$ for the sum of an edge's marks over the four columns. Let
$$
 X_e=H_e\ (e\subset A),\qquad X_{34}=4,\qquad X_{ik}=2\ (i\in A,\ k\in B).
$$
A column is regular if its chosen edge has length at most $1/2$ and the other two at least $1/2$. All other columns are irregular. We permit overlap on the boundaries in upper bounds.

Fix one outside label $k\in B$. For each $i\in A$ and each column, take $t_i$ to be the circular distance from $x_i$ to $x_k$ in that column. Define
$$
 h_i=1-F(t_i)-F(1-t_i),\quad u_i=F(t_i)-F(1-t_i).
$$
The mixed cost satisfies the exact formula
$$
 2(b_{ik}-2)=-\sum h_i-\left|\sum u_i\right|, \tag{2}
$$
where sums are over columns. An odd $H_{ij}$ gives extra information on the absolute values.

**Parity inequality.** For $c\in\{0,1\}$ write
$$
 G_{ij}(c)=1-\tfrac12\left(|u_i+(-1)^c u_j|-|u_i-(-1)^c u_j|\right).
$$
For any choice of four bits $c$ of odd total,
$$
 \left|\sum u_i\right|+\left|\sum u_j\right|\ \ge\ 2-\sum G_{ij}(c). \tag{3}
$$
In fact, for any odd number of terms in $[-2,2]$, the absolute value of their sum is at least two minus the sum of their deficits $2-|t|$ from absolute value two. This follows by rounding each to a signed two. Apply this to $u_i+u_j$ on columns with $c=0$ and subtract the absolute values on the remaining columns to bound $|\sum (u_i+u_j)|$. For the minus sign apply it on $c=1$. Both sets have odd cardinality. Average the two inequalities and use the triangle inequality to obtain (3).

For each $k$ choose nonnegative multipliers $z_{ij,k}$ on triangle edges with $H_{ij}$ odd, zero on the others, with $\sum_{j\ne i}z_{ij,k}\le\lambda_{ik}$ at each $i$. Use (3) with the assigned marks. Combining it with (2) gives
$$
 2\lambda\cdot(b-X)\ \le\ -2\sum_{ij,k} z_{ij,k}+\sum_{\text{columns}} T,
$$
where the single-column expression is
$$
 T=2\sum_{ij\subset A}\lambda_{ij}(F(t_{ij})-c_{ij})
 +\sum_{k\in B}\left(
   -\sum_{i\in A}\lambda_{ik}h_i+
   \sum_{ij\subset A} z_{ij,k} G_{ij}(c_{ij})\right). \tag{4}
$$
Here $h_i,u_i,G$ inside the parentheses use the indicated $k$. The loss on $34$ can be discarded because $b_{34}\le4$.

## Exact single-column maximization

It suffices by relabeling to choose edge $01$ shortest. By a common rotation and reflection put the triangle phases at $0,x_1,x_2$, with $x_1\in[0,1]$, $x_2\in[0,2]$. For fixed triangle phases and one of the outside labels, its part of (4) has period one in its phase $y$. Indeed a shift by one interchanges the lifts, negating all three $u_i$.

Between breakpoints the expression in $y$ is affine. Breakpoints can occur at $y=x_i+j/20$ or $2y=x_i+x_j+\ell$ with integers $j,\ell$ (in the first expression $j$ is a grid index). For the second set, $u(t)=F(t)-F(1-t)$ is strictly increasing with $u(1-t)=-u(t)$. A sign change inside an absolute value thus requires two distances to be equal or to sum to one. For distinct phases modulo one these relations give the indicated midpoints. If phases agree modulo one the relevant equality can hold identically, contributing no new breakpoints. Taking all 60 grid candidates and both midpoint candidates modulo one for each pair therefore suffices. The two outside labels can be maximized separately.

In the $(x_1,x_2)$ plane subdivide at
$$
 x_i-x_j\in\tfrac1{20}\mathbb Z,\qquad
 2x_i-x_j-x_l\in\tfrac1{20}\mathbb Z\qquad (x_0=0)
$$
for distinct triangle indices. These include the shortest-edge and regularity boundaries. On each cell all the candidate functions just described are affine. Indeed substituting a grid or midpoint candidate into either type of breakpoint condition gives exactly lines of the indicated families, or an identity. Hence the maximum is convex on that cell and is bounded by the maximum over its vertices.

The six normal directions can be taken from $x_1,x_2,x_1-x_2,x_1+x_2,2x_1-x_2,x_1-2x_2$. Nonzero pair determinants have absolute value one, two or three. Thus the vertices lie on the union of the $1/40$ and $1/60$ grids. Enumerating points with at least two active directions, edge $01$ shortest, and identifying $x_2=2$ with $x_2=0$, gives 1693 points. The checker uses phase units $1/240$, so midpoint candidates are integral. The cost scale is 120000. It evaluates (4) at these triangle points and takes the maximum separately for regular and irregular columns and each choice of shortest edge.

## Final enumeration

Each $H_e$ is the complement in four of the count of columns choosing that edge shortest. Up to permutation of the triangle, the four possibilities in edge order $01,02,12$ are
$$
 (0,4,4),\quad (2,2,4),\quad (1,3,4),\quad (2,3,3).
$$
These are indexed by the first certificate field $0,1,2,3$ respectively. Writing $d_{e,r}$ for the computed maximum of (4) when the shortest edge is $e$ and the status is $r$, enumerate the regular and irregular counts $n_{e,r}$ totaling $4-H_e$ on each edge. The final six certificate fields are $z_{01,3},z_{02,3},z_{12,3},z_{01,4},z_{02,4},z_{12,4}$. It suffices that one such row or one of its relabelings preserving $X$, $A$ and $B$ has
$$
 2\lambda\cdot(N+X-8\mathbf1)-2\sum z+
 \sum_{e,r}n_{e,r}d_{e,r}\le0. \tag{5}
$$
Indeed this contradicts the strict inequality required for the true costs. In testing relabelings we permute the six maxima according to the induced permutation of the triangle edges. The sum of multipliers is invariant.

There is one additional use of (3). Suppose $H_{ij}$ is even and among the columns choosing $ij$ shortest exactly one is irregular. Use the complete graph on $i,j,3,4$ with unit weights, present in the bank. In (3) change the bit of that one irregular column to one to obtain odd total. Use $z_{ij,3}=z_{ij,4}=1/10$ and zero otherwise. The checker verifies that
$$
 10(F(t_{ij})-c_{ij}-h_i-h_j)+G_{ij}(c_{ij})\le0
$$
in each other column, for each outside label separately. In the exceptional column it verifies the same inequality with $-G_{ij}(0)$ in the last position. Since $G_{ij}(1)=2-G_{ij}(0)$, this permits exactly the constant paid by $-2\sum z$ in (5). The weighted cost of $b-X$ is therefore nonpositive. This is the four-point check.

The final filter leaves no possibilities. All block checks use signed 64-bit integers. Weights and multipliers are at most 1000, magnitudes of cost entries in (4) are at most twice 120000, and there are at most fifteen terms per column. For the circle check the two-cut products, including one midpoint split, are bounded by $(2\cdot10\cdot1000\cdot10000)^2<2^{56}$.
