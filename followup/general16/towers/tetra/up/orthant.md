# How much angular information is necessary?

At exact input one may require just a common positive axial frame, with 35 downward displacements $(-v,-1)$ where $v$ is in the positive orthant of $\mathbb R^{15}$. Distances to the forward axial neighbors of the target imply $v_i\le1$. Thus we need to understand
$$
      v\in[0,1]^{15},\quad |v|^2=3,\qquad v\cdot w\le1\quad(v\ne w).
$$
A set of 35 binary vectors is the triple system. In adjacent frames the signs can be synchronized by nonnegative cross products between the two orthonormal bases, since such a matrix is a permutation. A positive lower bound on the product of the distinguished axes then fixes that one too.

## A trace check

Suppose there are 35 vectors. Let $\lambda$ be the top eigenvalue of their second moment matrix. The all-ones vector gives
$$
  \lambda\ge {1\over 15}\sum_v\|v\|_1^2\ge 21.
$$
The inequality $t^2\le t$ off the diagonal and the Gram matrix give
$$
     \lambda^2+\frac{(105-\lambda)^2}{14}
         \le 210+35\lambda.
$$
Consequently $\lambda\le77/3$, $\sum(\|v\|_1^2-9)\le70$ and the total $\sum_{v\ne w}(v\cdot w)(1-v\cdot w)$ is less than six, counting ordered pairs.

A quick consequence uses an extra gap excluding $v_i$ between $1/3$ and one. If $v$ is nonbinary it has at most two ones. The remaining squared norm gives $\|v\|_1\ge5$, so at most four vectors are nonbinary. Any nonbinary vector has at least one unit entry as $15/9<3$. All pairs joining this position to another positive entry must be uncovered by binary triples. At the position there must be at least ten such pairs. Yet at most eight can be missing since the remaining triples are pair disjoint and there are at most twelve uncovered pairs altogether with even degrees. Check this last count carefully before use. Can we remove the gap altogether?
## A sharp count without a gap

At $N=36$ the spectral bound is exact. The top eigenvalue must be 24 and all fourteen others must be six, the all-ones vector a top eigenvector of the Gram matrix and all off-diagonal entries zero or one. Writing $s$ for the sum of the vectors, the coordinate second moment matrix is $M=6I+ss^\top/48$. At a row $v$ we have $Mv=6v+s/2$. Subtract the diagonal term $3v$ and then subtract all neighbors and $v$ from $s$. The sum of the vectors orthogonal to $v$ is $s/2-4v$. By nonnegativity this is zero on the support of $v$. Thus each nonzero coordinate in column $i$ equals $s_i/8$, so there are eight of them and $s_i^2/8=M_{ii}=6+s_i^2/48$. Each squared entry equals $9/10$, impossible since the squared row norm is three. This proves an exact 35 bound in the whole orthant, even without $v_i\le1$. The same trace method classifies equality in dimension 13 and a sequence of dimensions $2r(r-1)+1$.

## Angular gap extension

Suppose now that 35 vectors with entries at most one have every nonunit entry below $1/\sqrt3$. Take $a,b,c$ rows with respectively 2,1,0 unit entries. The $\ell^1$ estimate on each nonbinary row gives
$$
     (4\sqrt3-2)a + (4+4\sqrt3)b+18c\le70.
$$
The remaining binary triples leave $3k$ pairs uncovered where $k=a+b+c$. At each position with a unit in a nonbinary vector, every other positive position in that row uses one of those uncovered pairs. The ordered pairs thus obtained are distinct by the product bound. Hence $10a+7b\le6k$. A short enumeration gives $k\le6$. So if any nonbinary rows occur, some row $v$ has no unit. Each binary triple uses total mass at most one from that row, so at most $1/3+(1-1/\sqrt3)^2$ of its squared norm. There are $7-d_i/2$ binary triples through index $i$ for uncovered degree $d_i$. Thus
$$
 21-k\le\sum_i(7-d_i/2)v_i^2\le(35-k)\big(1/3+(1-1/\sqrt3)^2\big),
$$
which requires $k\ge7$.

A different extension needs only support at most five per row. Mark a coordinate pair when the product of those two components exceeds $1/2$. Different rows have disjoint marks by AM-GM. At least three marks are necessary in each row, and at exactly three they must be a triangle, by elementary norm bounds. Then the marked triples form a Steiner system. Write the entries in descending order $a,b,c,d,e$. One has $ad\le1/2$ and $c\ge1/\sqrt2$. At the row with minimum $c<1$, the marked pair using the positions of $a,d$ in another row forces $c(a+d)\le1$. But $a+d\ge1+\sqrt{(1-c^2)/2}$ gives a contradiction. Still open whether the orthant count at 35 forces binary entries with only the coordinate bound.
