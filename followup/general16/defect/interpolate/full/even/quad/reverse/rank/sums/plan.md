# Can we control contact charges using many orthogonal projections?

11:17 UTC. The [first test](../../experiments/eight/README.md) with eight long chords at every contact of a star was still feasible at 4510. I tried adding the joint distribution of projected profiles at two contacts joined by a long chord relative to the frame at a third point. The relaxed objective was still about 4553.68 when seven was the only possible odd squared chord. More precisely, for a center $u$ with a full cap let $e_i=u+v_i$ be the eight axes, each of squared length two. For $z$ in the star write $w_i=e_i\cdot z$. If $z,z'$ are joined then
\[
  \sum_i (w_i+w'_i)^2\le4,\qquad
  \left(3+\frac{w\cdot w'}2\right)^2
    \le(4-|w|^2/2)(4-|w'|^2/2).
\]
Matching incidence counts after permuting two ordered edges and adding the projection identities for the axis sums at $z$ makes little difference. The configurations in the numerical relaxation may still have very high binary rank.

Return to the [rectangle proof](../rectangles/README.md). Write $w^2$ for the size of the symplectic label space, $B$ for the full graph of nonzero labels, $k_i$ for multiplicities and $b_i$ for degrees counting multiplicity. We need to control $m=\sum k_i b_i$. In particular $m< (1024/7)(n-p)$ suffices, with $p$ the number of antipodally paired points. At rank six, the previous line graph argument no longer covers the labels. Try this instead.

For each label use the projection $P_i$ onto the affine direction space of dimension $d_i$. Use the zero matrix for empty labels. On every edge $P_iP_j=0$. The adjacency matrix $B$ has least eigenvalue $-w/2$, and degree $w^2/2$. Apply this to the matrices as vectors, with the constant term separated. It gives
\[
 \frac{w}{w-1}\frac{(\sum d_i)^2}{16}
 \le\frac{w}{w-1}\big\|\sum P_i\big\|_F^2
 \le w\sum d_i .
\]
Thus $\sum d_i\le16(w-1)$. Each chord with nonintegral product fixes one real projection exactly. The angular bounds on $k_i$ and $b_i$ of the earlier proof act in complementary dimensions. This might bound $m$ even for arbitrary odd graphs at rank six or eight. One can add the projection onto the affine offset with weight $\eta_i$ at each label to improve the bound. Writing $h_i$ for its squared length, $g_i=\eta_i/h_i$ (zero on empty labels), this gives
\[
 \sum (d_i+2\eta_i-\eta_i^2)
      \le16(w-1)+\frac{g^\top B g}{2w}.
\]
Test the exchange of prices between the ends of each edge in this estimate. A key difficulty is allowing many paired points. Those use up the zero label, which does not occur in this bound.
