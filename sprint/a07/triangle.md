# The exact shortest possible longest side

Consider any three full $D_7$ layers over the plane in nine dimensions at separation $\sqrt2$, even with independent orientations. **Some projected pair has distance at least $\sqrt{8/9}$.** The [equilateral example](README.md) attains this with all three sides equal. Thus the local coloring obstruction on a triple is as small as possible in diameter.

## Reduction to three rows

To prove the claim suppose every projected square is below $8/9$. Every squared internal separation exceeds $10/9$. If the frames differ, the number $k$ of common coordinate axes is at most five, since six force the seventh. The [rotated-layer estimate](../../geometry/weak-triples.md) bounds the sum of the three squared internal separations by $k/2+3(7-k)/8\le13/4<10/3$. Thus the frames agree up to signed permutations.

For each of the three shift differences $i$, write the seven absolute coordinate rounding errors as a row $a_{ij}$ with maximum $m_i$. Each column sums to at most one by the circle triangle inequality. Rounding and possibly correcting the parity at a maximum entry gives
$$
 \sum_j a_{ij}^2>2m_i+1/9.
$$
Since $7m_i^2>2m_i+1/9$, each maximum lies in $(1/3,1/2]$.

Write $L=\sum_i m_i-1$ and $z_i=(m_i-1/3)/L$. Thus $L>0$, $\sum_i z_i=1$ and $0\le z_i\le1$. In each column increase some entries, never beyond their row maxima, until its sum is one. The row inequalities remain strict. Write the new entries as $m_i-Lv_{ij}$ with $0\le v_{ij}\le1$ and $\sum_i v_{ij}=1$. Some row therefore has
$$
 \sum_j v_{ij}\ge 1+4z_i,
$$
since the left and right sides both sum to seven over all rows.

## The row estimate

Fix this row, omitting $i$. Decrease the $v_j$ in $[0,1]$ until their sum is $V=1+4z$, increasing the corresponding rounding errors. The row inequality still holds. Put $n=\lfloor V\rfloor$. By convexity $\sum v_j^2\le n+(V-n)^2$, attained by pushing all but at most one entry to zero or one. Expanding the row inequality using $m=1/3+Lz$ gives
$$
 \frac{2}{3L}+2z+z^2 < \sum v_j^2 \le n+(1+4z-n)^2.
$$
But $Lz\le1/6$ and $L(1-z)\le1/3$ by the bounds on the three maxima. Thus
$$
 \frac{2}{3L}+2z+z^2\ge
 2\max(2z,1-z)+2z+z^2\ge n+(1+4z-n)^2.
$$
For the last inequality the difference is continuous and concave on each piece cut at $0,1/4,1/3,1/2,3/4,1$. Its values at these endpoints are $1,1/16,0,1/4,17/16,2$. This contradicts the strict inequality and finishes the proof.
