# The smallest central cell with a prescribed root system of contacts

**Theorem.** Consider any Euclidean packing with a center at 0 and with contacts at every root of $D_5,E_6$ or $E_7$, scaled to the diameter. The minimum possible volume of the central Voronoi cell, even over saturated periodic packings, is as follows.

| Dimension | Contacts | Ratio to standard lattice cell | Volume for balls of radius 1 | Additional sites needed |
|---|---:|---:|---:|---:|
| 5 | 40 | $89/90$ | $356\sqrt2/45$ | 32 |
| 6 | 72 | $59/60$ | $118\sqrt3/15$ | 54 |
| 7 | 126 | $29/30$ | $232/15$ | 56 |

In fact the minimizing cell is smallest by inclusion. All additional sites specified below are forced at equality. Other, redundant centers may be present.

**Consequence.** The pointwise claim that every Voronoi cell of a seven-dimensional unit-ball packing has volume at least 16, as stated in the abstract of [The Sphere Packing Problem in Dimension 7](https://www.preprints.org/manuscript/202606.1534), fails even with all 126 standard contacts. Just one of the additional sites suffices to contradict that claim. This leaves the optimal **average** volume and the global packing problem open. The analogous pointwise bounds at the standard lattice values in dimensions 5 and 6 also fail. No priority claim is intended.

## The forced subset and the additional sites

Normalize separation to $\sqrt2$. Write $R$ for the roots, $C=\operatorname{conv}R$, and $P=C^\circ$ with polarity defined by inner product at most one. The configurations considered all contain $\{0\}\cup R$. The Voronoi cell of 0 from these centers alone is $P$. For **any** additional center $y$,
$$
\|y-r\|^2\ge 2=\|r\|^2\quad(r\in R)
\quad\Longrightarrow\quad
\langle y,r\rangle\le\|y\|^2/2 .
$$
Thus the entire halfspace imposed on the origin's cell by $y$ contains $C$. The cell lies between $C\cap P$ and $P$.

Take the simple root basis $\alpha_i$ with Gram matrix $A$ having diagonal 2 and entries $-1$ on the edges below, zero elsewhere. The highest root has coefficients $m$. Let $\omega_i$ be the dual basis and $v_i=\omega_i/m_i$.

| Type | Edges | $m$ | $\det A$ | $i$ with $\|v_i\|^2>1$ |
|---|---|---|---:|---|
| $D_5$ | 12, 23, 34, 35 | 1,2,2,1,1 | 4 | 4,5 |
| $E_6$ | 13, 34, 24, 45, 56 | 1,2,2,3,2,1 | 3 | 1,6 |
| $E_7$ | 13, 34, 24, 45, 56, 67 | 2,2,3,4,3,2,1 | 2 | 7 |

We use the standard Weyl chamber theorem for finite root systems. The closed dominant chamber is given by $\langle x,\alpha_i\rangle\ge 0$. Its translates tile up to boundaries, and every orbit has exactly one dominant representative. On this chamber the highest root maximizes pairing with $x$ among roots, so $P$ restricts to the simplex $S$ with corners $0,v_1,\ldots,v_n$. Hence $P$ is the convex hull of all Weyl images of these corners. The inequalities defining $C=P^\circ$ in this chamber reduce to $\langle x,v_i\rangle\le1$. Indeed reflecting an orbit element across a wall where its simple pairing is negative only increases its pairing with dominant $x$ weakly. Repeating reaches the dominant element, since the pairing with a strictly dominant vector increases strictly on a finite orbit.

For each distinct Weyl image $v$ of a listed corner of squared norm above one add
$$
y_v=\frac{2v}{\|v\|^2}.
$$
The corresponding Voronoi inequality is exactly $\langle x,v\rangle\le1$. Separation from the roots holds by $v\in P$. All other required distances follow from the finite checks below.

| Type | $\|y_v\|^2$ | $\min_{v\ne w}\|y_v-y_w\|^2$ | Fraction removed per listed index in $S$ |
|---|---:|---:|---:|
| $D_5$ | $16/5$ | $64/25$ | $1/180$ |
| $E_6$ | $3$ | $3$ | $1/120$ |
| $E_7$ | $8/3$ | $32/9$ | $1/30$ |

The Gram matrix of the $v_i$ is $G_{ij}=(A^{-1})_{ij}/(m_i m_j)$. Every off-diagonal entry is at most 1, so every omitted inequality holds throughout $S$ and, after folding to the dominant chamber, throughout $P$. Thus the resulting cell is exactly $C\cap P$.

Each imposed inequality defines a genuine facet. The point $v/\|v\|^2$ lies in the interior of $P$ by strict radial contraction. Every other imposed inequality is strict there by equal norms and Cauchy–Schwarz. Equality of volumes with the lower inclusion forces equality of convex bodies. Only finitely many centers can affect the bounded region $P$, so the relative interior of each such facet forces a coincident bisector and hence the indicated center. Conversely, translate the whole finite packing by a sufficiently large cubic period and then add sites until maximal on that flat torus. This terminates by disjoint ball volume. The lower inclusion prevents any further reduction of the designated cell.

## Computation of volume

Each listed inequality removes from $S$ a simplex at $v_i$. Its edge length ratios along the edges to the other corners are $(G_{ii}-1)/(G_{ii}-G_{ij})$, with $G_{i0}=0$. Multiplying gives the removed volume fraction
$$
\frac{(G_{ii}-1)^n}{G_{ii}\prod_{j\ne i,\,j\ge1}(G_{ii}-G_{ij})}.
$$
For distinct listed indices $i,j$ every column of the sum of rows $i$ and $j$ is at most 2. Hence no point violates both inequalities. Subtract the fractions in the table from 1, counting each listed index once. Weyl symmetry gives the same volume ratio globally.

Finally $P$ is the Voronoi region of the root lattice. Express a lattice vector as a sum of the fewest roots. No pair has negative inner product, since opposite roots cancel and a pair of inner product $-1$ sums to another root by reflection. Thus half its squared norm is at least the number of terms, implying its Voronoi inequality on $P$. Therefore $\operatorname{vol}(P)=\sqrt{\det A}$. To return to unit balls multiply by $2^{n/2}$. This proves the table.

## Reproduction

Run **python geometry/check_cells.py** with SymPy. The script constructs the roots and added sites by closing the indicated vectors under the simple reflections. In dual coordinates $b$ these are $b\mapsto b-b_i A_{\cdot i}$ and squared length is $b^T A^{-1}b$. It verifies the highest-root comparisons, all distinct pairs of added sites, the Gram matrix inequalities and all volume fractions with exact arithmetic. The text output is in [cells.log](cells.log).
