# Mixed radial weights in the angular argument

[Setup and common-neighbor counts](inversion.md) · [One sphere](shell/proof.md)

Here is a sufficient inequality for a soft kissing bound in the full annulus. We have no certified solution to the inequality yet. The geometric parts below work at varying radii.

## A sharper projection estimate

Take the inverted points $x_i$, with $q_i=|x_i|^2\in[2/3,1]$ and $t_{ij}=x_i\cdot x_j\le1/2$ for distinct indices. Use $d_i=2q_i-1$ in this note. For two fixed indices $i,j$ and real $\alpha,\beta$, put
$$
 v=\alpha x_i+\beta x_j,\quad L=|v|^2/2,\qquad h_k=v\cdot x_k.
$$
Then
$$
 \sum_{k\ne i,j} \frac{((h_k)_+^2-L)_+}{d_k}\le L.
$$
Indeed on $h_k>\sqrt L$ take $A=\sum h_k^2/d_k$. By Cauchy and the product bound,
$$
 A^2\le 2L\left|\sum h_kx_k/d_k\right|^2
       \le L\left(A+\left(\sum h_k/d_k\right)^2\right)
       \le LA\left(1+\sum 1/d_k\right).
$$
If $A>0$ divide by $A$, otherwise the claim is immediate. This gives the full improvement for a constant shell. Also the integer bounds of [the shell proof](shell/proof.md) with $L=(q_i+q_j)/2+t_{ij}$ still apply to the unweighted charges since $d_k\le1$.

## Rank at mixed radii

For $t=t_{ij}\le 0$ keep the same $L$ for the positive sum. Then
$$
 \sum_{k\ne i,j} ((s_k)_+^2-L)_+\le15(1-L),\qquad
 s_k=t_{ik}+t_{jk}.
$$
The sum here does not include $1/d_k$. Only $L>15/16$ needs checking. The contributors have $s_k>\sqrt L$ and project to strictly obtuse pairs away from $x_i+x_j$, so there are at most sixteen. If sixteen contribute, put
$$
 E=(q_i-q_j)/2,\quad D=(q_i+q_j)/2-t-E^2/L,\qquad a=\sqrt L.
$$
Here $|E|\le 1-L$ and $D\ge L-(1-L)^2/L>9/10$. The vector $x_i-x_j-(E/L)(x_i+x_j)$ has squared norm $2D$ and is perpendicular to $x_i+x_j$. Its product $u_k$ with a contributor satisfies
$$
 |u_k|\le1-s_k+|E|s_k/L\le(1-a)(2+1/a).
$$
For the last inequality maximize at $s_k=a$. The residuals after removing these two directions have dimension at most fourteen, so some two have nonnegative product. Thus
$$
 a(s_k+s_l-2a)\le s_k s_l-L\le L(1-a)^2(2+1/a)^2/D.
$$
These two charges together are at most $1-L$, since $a(1-a)(2+1/a)^2<D$ by $a>24/25$. Each of the remaining fourteen is at most $1-L$. This completes the proof.

## Coupling at a prescribed total weight

Use a nonnegative continuous weight on squared radii from four to six, vanishing at six and extended by zero beyond. To show that the sum of weights is less than $N>2$, it suffices to exclude a finite star of total weight exactly $N$. Otherwise retain the contributing points, dilate from the center and use continuity. Dilation preserves separation. Discard zero weights. Write $w_i$ for the remaining positive weights and suppose each is at most one.

Let $B_{ij}$ be a positive semidefinite kernel on the neighbors, and $A_{i;jk}$ a positive semidefinite kernel on the other neighbors for each root $i$. Use $D_{ij}=A_{i;jj}$. Let $J_{ij;k}$ be any of the nonnegative charges with sum at most $K_{ij}$ over $k\ne i,j$, and $p_{ij}$ any nonnegative price, with multiple charges allowed. Write $a=(N-2)/(N-1)$. For ordered distinct indices set
$$
 F_{ijk}=a A_{i;jk}+
  \frac{a}{N-w_i-w_j}
  \left(w_jD_{ij}+(N-1)\left(B_{ij}+\frac{w_i B_{ii}}{N-w_i}\right)\right)
 +(N-2)\sum p_{ij}\left(\frac{K_{ij}}{N-w_i-w_j}-\frac{J_{ij;k}}{w_k}\right).
$$
Its mean with weights $w_iw_jw_k$ over all ordered triples of distinct sites is nonnegative. Indeed the $D$ term restores exactly the missing diagonal in each rooted sum. The $B_{ii}$ term restores the pair diagonal. In the last term the sum over $k$ first gives the price times the slack in the charge bound. Thus strict negativity after averaging the six orders of each triple suffices to exclude the total. The $1/w_k$ factor on each charge can be important even with only one noncontact.

Any candidate using angular harmonics for $A,B$ must use actual normalized products at varying radii or supply a separate proof of positivity. The geometric tests do not justify substituting shortened vectors directly into spherical harmonics.
