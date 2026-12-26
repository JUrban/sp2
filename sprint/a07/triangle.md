# The exact shortest possible longest side

The [exact sorted triple hull](hull.md) strengthens the all-short moment below by a finite rational check.

Consider any three full $D_7$ layers over the plane in nine dimensions at separation $\sqrt2$, even with independent orientations. **Some projected pair has distance at least $\sqrt{8/9}$.** The [equilateral example](README.md) attains this with all three sides equal. Thus the local coloring obstruction on a triple is as small as possible in diameter.

## Reduction to three rows

To prove the claim suppose every projected square is below $8/9$. Every squared internal separation exceeds $10/9$. By the [rotation lemma](../a46/rotation.md), either the total internal squared separation is below $10/3$, immediately impossible, or we may work in a common frame with any point of each layer as the shift. Use the latter reduction. It preserves all lower bounds needed for the internal distances.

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

## Equality in the diameter bound

The extremal projected triangle is necessarily equilateral. After the common-frame reduction, every choice of representatives has one of two tables of rounding errors up to row and column permutations. The actual frames need not agree. See the [equality interpretation and rotated example](../a46/rotation.md#the-changed-equality-interpretation).

* All entries are $1/3$. For example take shifts $0,t,2t$ with $t=e_1+(1/3,\ldots,1/3)$. Since $3t\in D_7$, each difference is congruent to $\pm t$ and has squared internal distance $10/9$.
* Six columns have a single zero and two halves, the zero occurring twice in each row. The remaining column consists of thirds. This gives the [first example](README.md).

Indeed if all projected squares are at most $8/9$, use weak inequalities in the row proof. All $m_i\ge1/3$. If $L=0$, all entries must equal $1/3$ by the row sum of squares. Otherwise equality is required throughout the selected row estimate, so $z=1/3$ by the endpoint check and strict concavity on the open pieces. Hence $L=1/2$ and all $m_i=1/2$. Every row sum of the $v_{ij}$ is at most $7/3$, as a larger sum would give strict increase upon reducing it, contradicting the same row estimate. Thus all three equal $7/3$ and the convexity bound on each row is sharp. The entries of each row of $v$ are two ones, one third and four zeros in some order. No original row could have been strictly increased in filling the columns. The unit column sums of $v$ force the three thirds into one column. In both cases each squared internal distance is exactly $10/9$, forcing the projected squares to be $8/9$.

## The sharp disk threshold for three gaps below one

For any triple with **all three projected gaps strictly below one**, write $a\le b\le c$ for their squares and $T=a+b+c$. We have
$$
 T+c\ge7/2,\qquad R_{\rm enc}^2>9/32,
$$
where $R_{\rm enc}$ is the radius of the smallest enclosing disk. Both constants are sharp as limits. In particular a triple in an open disk of radius $3/(4\sqrt2)$ always has a pair of distance at least one. This improves the [sum-of-squares lemma](../../geometry/weak-triples.md) in the all-short case.

Let $d_i$ be one minus the corresponding projected square, and set $d=\min d_i=1-c>0$. We prove $\delta=1-2\sum_i d_i\ge2d$, the first inequality above. In the small-sum alternative of the [rotation lemma](../a46/rotation.md), $\sum d_i<1/3$, so $\delta>1/3>2d$.

Otherwise take common coordinates and use the rows $a_{ij}$ and maxima $m_i$ as above. Write $S_i=\sum_j a_{ij}$ and $Q_i=\sum_j a_{ij}^2$. We have $Q_i\ge2m_i+d_i$, so $m_i>0$ and
$$
 \delta\ \ge\ \sum_i(S_i-2-2d_i)\ \ge\
 \sum_i(1/m_i-2)d_i+\sum_{i,j}a_{ij}(1-a_{ij}/m_i).
$$
All terms on the right are nonnegative. Suppose $\delta<2d$. Then $\delta<1/4$ since $6d\le1-\delta$. Put $B=\sum_i(1/m_i-2)$, so $0\le B<2$ and $\sum_i m_i\ge9/(6+B)$.

Call an entry large if it exceeds half its row maximum. Each row has at least five large entries. Otherwise the large entries contribute at most $4m_i^2\le2m_i$ to $Q_i$, and the small ones at most $m_i\delta$ because $a_{ij}^2\le m_i a_{ij}(1-a_{ij}/m_i)$ for them. This contradicts $Q_i\ge2m_i+d_i$. Thus one of the seven columns has all three entries large. There $m_i-a_{ij}\le2a_{ij}(1-a_{ij}/m_i)$, so
$$
 \delta\ge B d+\frac12\left(\frac{9}{6+B}-1\right)
 \ge \frac{B\delta}{2}+\frac{3-B}{2(6+B)}.
$$
This contradicts $\delta<1/4$, since $(2-B)(6+B)\le4(3-B)$.

The triangle is acute since $T\ge5/2>2c$. Its squared circumradius equals
$$
 R_{\rm enc}^2=\frac{abc}{4ab-(a+b-c)^2}
 \ge\frac{(T-c)^2}{4(2T-3c)},
$$
using $ab\le(a+b)^2/4$. The last quantity exceeds $9/32$ since
$$8(T-c)^2-9(2T-3c)=3(2T+c-6)+8(T-c-3/2)^2>0,$$
where $2T+c\ge7-c>6$.

For sharpness take the same three shifts used in the [equilateral example](README.md), replacing their last coordinates by $0,1/2-\epsilon,-1/2+\epsilon$ respectively. The three required projected squares are twice $3/4+\epsilon-\epsilon^2$ and once $1-4\epsilon^2$. For sufficiently small $\epsilon>0$ they define an acute triangle with all sides below one. The two displayed inequalities tend to equality as $\epsilon\downarrow0$.
