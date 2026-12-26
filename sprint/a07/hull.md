# The exact convex hull for sorted short D7 triples

Take any three full $D_7$ layers over the plane in 9D at separation $\sqrt2$, including independent rotations. Assume all three projected gaps are strictly below one, and sort their squared gaps as $a\le b\le c$. Write $d_1=1-a$, $d_2=1-b$, $d_3=1-c$. The **closed convex hull** of possible sorted deficit vectors is exactly
$$
 d_1\ge d_2\ge d_3\ge0,\qquad
 2(d_1+d_2+d_3)+3d_3\le1.
$$
Equivalently the last inequality says $2(a+b+c)+3c\ge8$. The equilateral example attains equality. This sharpens the [hand proof](triangle.md), preserving its conclusions on diameter and enclosing radius.

## Reduction to one maximum equal to a half

Apply the [rotation lemma](../a46/rotation.md). In its small-sum alternative $3+\sum d_i<10/3$, enough since $3d_3\le\sum d_i$. In the other alternative take one representative point per layer and put full translates through them in the common frame. The internal distances still meet the required lower bounds. Now use three rows of absolute rounding errors $a_{ij}$ as in the [diameter proof](triangle.md), indexed by gap. Put $m_i=\max_j a_{ij}$, $S_i=\sum_j a_{ij}$, $Q_i=\sum_j a_{ij}^2$. The column sums are at most one. Rounding gives
$$
 0<d_i\le Q_i-2m_i\le m_i(S_i-2).
$$
If $\sum m_i\le1$ then $\sum 1/m_i\ge9$ and
$$
 1\ge\sum_i(S_i-2)\ge\sum_i d_i/m_i\ge2\sum_i d_i+3d_3,
$$
as required.

For $\sum m_i>1$, increase entries up to their row maxima until each column sums to one. This can only increase $Q_i-2m_i$. Now put $B_i=4(Q_i-2m_i)$. A counterexample would require
$$
 B_i>0,\qquad 2\sum_j B_j+3B_i>4\qquad(i=1,2,3). \tag{1}
$$
Replace each entry $a_{ij}$ by $1/3+\lambda(a_{ij}-1/3)$ and increase $\lambda$ from one until a row maximum reaches $1/2$. Such an endpoint exists since some $m_i>1/3$. Column sums stay one, so no entry can become negative while all remain at most a half. Each maximum is affine for $\lambda\ge0$, so each $B_i$ is convex. At $\lambda=0$ all $B_i=4/9$ and the three second inequalities in (1) hold with equality. Thus if strict at one they stay strict throughout $\lambda\ge1$ by convexity. At a first zero of any $B_i$ we would have $B_j\le2(S_j-2)$ for every row, since all $B_j$ are still nonnegative and $m_j>0$ (maxima are positive initially and cannot first vanish without $B_j$ already crossing zero). This gives $\sum B_j\le2$, contradicting the second inequality for the vanishing index. Therefore (1) persists to the endpoint.

## A small product of a rectangle and a triangle

Permute rows to set $m_1=1/2$. Write $u_i=1-2m_i$ and $A=1-\sum u_i=2(\sum m_i-1)>0$. Since positive $B_i$ requires $7m_i^2>2m_i$, we have $u_1=0$ and $0\le u_2,u_3\le3/7$. Express the entries as
$$
 2a_{ij}=1-u_i-A v_{ij}.
$$
Each $v_{ij}$ is nonnegative, and the column sums of $v$ are one. Write each row sum of $v$ as $k_i+f_i$, with $k_i$ an integer and $0\le f_i<1$. Then $m=7-\sum k_i=\sum f_i\in\{0,1,2\}$. By pushing entries in $[0,1]$ to the endpoints, $\sum_j v_{ij}^2\le k_i+f_i^2$. Consequently
$$
 B_i\le C_i=3-10u_i+7u_i^2-2(1-u_i)A(k_i+f_i)+A^2(k_i+f_i^2).
$$

For fixed $k$ check the product of $[0,3/7]^2$ for $u_2,u_3$ and the closed slice $\sum f_i=m$ of the unit cube. The latter is a point or a triangle. Each $C_i$ is convex in the $f$ variables at fixed $u$, and convex in the $u$ variables at fixed $f$. Indeed its quadratic terms in $u$ come from a sum of squares of affine functions, using a row with $k_i$ ones, at most one fractional entry and remaining zeros. For $k_i=7$ only $f_i=0$ occurs. The same convexity holds for the six expressions
$$
 C_i,\qquad 2\sum_j C_j+3C_i-4.
$$
If any one of these expressions is nonpositive at every vertex of a product cell, successive convex interpolation in the two factors makes it nonpositive throughout the cell. This excludes (1) there.

Run `venv/bin/python sprint/a07/moment.py` from the repository root. The standard-library checker uses rational arithmetic. It enumerates $0\le k_i\le7$ subject to the sum condition, assuming $k_2\le k_3$ by symmetry. It splits each nondegenerate triangle from its centroid, then bisects rectangle intervals or triangle edges until the vertex test passes. The check covers 104 initial cells by 217 terminal cells with maximum depth five.

## Sharpness

The region is a tetrahedron, as one sees in nonnegative coordinates $d_1-d_2,d_2-d_3,d_3$. Its four vertices are attainable or approached.

* $(1/9,1/9,1/9)$ is the [equilateral example](README.md). Keeping those shifts and increasing the sides toward one gives the zero vertex as a limit.
* $(1/4,1/4,0)$ is approached by the [sharp disk example](triangle.md).
* For $(1/2,0,0)$ take shifts
$$
 0,\quad (1/2-\epsilon,1/2,1/2,1/2-\epsilon,1/2,1/2,0),\quad
 (1/2,1/2,1/2,-\epsilon,0,0,1/2).
$$
Each difference has a half-integral coordinate allowing either rounding parity. The three required squared planar gaps are $1/2+2\epsilon-2\epsilon^2,1-\epsilon^2,1-\epsilon^2$. For sufficiently small positive $\epsilon$ they are strictly below one and form an acute triangle. This proves sharpness and completes the hull description.
