# Thirty as a bound for a weighted count

Work in dimension 16 at separation one. Fix an edge of squared length $d\ge T\ge1.6$ and put $D=d/2-1$. A third center has squared distances $r_i,s_i$ to its endpoints. Write $v_i=r_i+s_i-2$ and
\[
 W=\sum_i(1-v_i/a)_+,\qquad 0<a\le.025 .
\]
Then
\[
 \begin{array}{ll}
 W\le30 & (-.0252\le D\le0),\\
 W\le\max(16,30-KD/a)&(0\le D\le.026),
 \end{array}
\]
where $K=23.3$ for $a\le.016$ and $K=21.8$ otherwise. Both sides give exactly 30 at $D=0$, attained by the vertices of a regular cross-polytope about the midpoint. The content on the negative side includes parameters where applying the [previous trace test](../trace/criterion.md) to all the contributing points would give an upper bound above 30.

## Spectral calculation

For a symmetric entrywise nonnegative matrix $B$ of order $m$ and trace zero, suppose the largest eigenvalue $p\in[1,P]$ is the only one possibly above one. Suppose the largest $m-15$ eigenvalues together have sum $s\ge p+k-u$ for $k=m-16$, with $1+k-u\ge15/2$. Then
\[
  0\le\operatorname{tr} B^3\le p^3+k-(p+k-u)^3/225 .
\]
In fact the last 15 sum to $-s$. Put $h=s/15$. For any $x\le1$ one has $(x+h)^2(x-2h)\le0$, so $x^3\le3h^2 x+2h^3$. This allows positive eigenvalues among the last 15. Summing gives the upper bound $-s^3/225$ on their sum of cubes. Each other eigenvalue except $p$ contributes at most one. For all parameters used below the displayed cubic as a function of $p$ is convex on $[1,P]$ and both endpoint values are negative. The [rational comparisons](check.py) check these signs.

## Negative side

Retain the $m$ centers with $v_i<a$. Take $\beta_i$ to be their signed coordinates relative to the midpoint along the edge, so $|\beta_i|\le v_i/(2\sqrt d)$. Take $q_i$ to be the component perpendicular to the edge multiplied by $\sqrt2$, and $G$ their Gram matrix. As in the previous proof,
\[
 G_{ii}=1-D+v_i-2\beta_i^2,\qquad
 G_{ij}\le(v_i+v_j)/2-D-2\beta_i\beta_j\quad(i\ne j).
\]
With $D\in[-.0252,0]$ this bounds the normalized off-diagonal entries by $(.025+.0252+\epsilon)/(1-\epsilon)<.051$ with $\epsilon=.025^2/(2\cdot1.9496)$ since $d\ge1.9496$. If 35 points contribute, apply the preceding calculation to any 35, with $B=I+(.051J-G')/(1-.051)$ using their normalized Gram matrix $G'$ and the matrix of ones $J$. On $\ker G'$ the form of $B$ is at least the identity. On the orthogonal complement of the ones it is at most the identity. The min-max principle gives $u=0$ and $P=1+35\cdot.051/(1-.051)$. This is impossible by the cubic test.

Suppose now that $W>30$. Then $31\le m\le34$ and $\sum v_i<a(m-30)$. This time use the matrix with diagonal zero and off-diagonal entries equal to the squared distances between the retained centers minus one. Write $\mathbf1$ for the column of ones, $\delta=-D$ and $t=\max(\delta,.01)$. We have
\[
 \begin{split}
 B&=I-G+zz^\top-L,\qquad z=\sqrt t\,\mathbf1+v/(2\sqrt t),\\
 L&=vv^\top/(4t)+2\beta\beta^\top+(t-\delta)J .
 \end{split}
\]
This follows by expanding the distances. In particular $L\succeq0$. The following comparisons use $\sum v_i^2\le.025^2(m-30)$ and $d\ge1.9496$.
\[
 \operatorname{tr} L\le.016(m-30)+m(t-\delta),\qquad
 \|z\|^2\le mt+.041(m-30).
\]
Only the rank-one term can raise an eigenvalue above one. Moreover $p\ge1$ by restriction to the orthogonal complement of the columns of $G$ and $L$. This space has dimension at least $m-18$.

Start with the spectrum of $I-G+zz^\top$ before subtracting $L$. Its largest eigenvalue is at least $p$ and its next $m-16$ eigenvalues are at least one, by the dimension of $\ker G$. On the span of these top eigenvectors subtraction decreases the trace by at most $\operatorname{tr} L$. Thus the top $m-15$ eigenvalues of $B$ have sum at least $p+m-16-\operatorname{tr} L$ by the variational principle.

For $\delta\ge.01$ take $u=.016(m-30)$, $P=1+.0252m+.041(m-30)$. For $\delta\le.01$ take $u=.016(m-30)+.01m$, $P=1+.01m+.041(m-30)$. Each case contradicts the cubic test. This proves the negative side.
## Positive side and the continuous rule

For $0\le D\le.026$ the old argument gives $m\le30$. Consider the case $m>16$. Use the projector $P$ onto affine dependencies among the $q_i$ exactly as in the [previous proof](../trace/criterion.md). With $\delta'=a^2/4$ this gives
\[
 P_{ii}\le\kappa=1-\frac{1-\delta'}{2(1+a)+28(a+\delta')}.
\]
In the projection inequality retain the dependence on the individual cost since
\[
 -2\beta_i\beta_j\le v_iv_j/(2d)\le(a/4)(v_i+v_j)/2 .
\]
Thus every affine dependence $w$ satisfies
$(1+a/4)\sum |w_i|v_i\ge D\sum|w_i|$ by taking the inner product of the two convex combinations from its positive and negative parts. As before, average over the projection of a standard Gaussian. It follows that
\[
 \sum v_i\ge D\frac{m-16}{\kappa(1+a/4)}
     \ge D(m-16)K/14 .
\]
The product in the denominator increases with $a$ and the endpoints are checked in [check.py](check.py). The desired bound follows by maximizing over $16\le m\le30$.

Use the width and all old spherical and integer terms from the second row in the [previous continuous rule](../trace/criterion.md). Replace its cubic trace terms with
\[
 \min\{1/30,6(D+.0252)\},\qquad
 \min\{1/16,(2j-30+KD/a)/j^2\},\quad j=16,18,22,26,30.
\]
Use any smaller positive $K$ with $K/(900a)>7/30$ as well. On $-.0252\le D\le.026$ the width is $a$. The first term is valid by the negative-side bound and the bound of 30 for $D\ge0$. The tangent terms for $D\ge0$ use $(2j-y)/j^2\le1/y$ when $y>0$. When $D<0$ these terms are dominated by the spherical lower option $1/30+7D/30$ by their slopes and intercepts. For $D\ge.026$ the same strictly obtuse projection as before permits $1/16$.
