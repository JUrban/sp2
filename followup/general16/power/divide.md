# Two separate tests on three real variables each

Let $p(x)$ be a continuous weight in $[0,1]$ with $p(0)=1$, positive on $[0,h)$, zero on $[h,\infty)$, where $h<4$. The main trial is $p(x)=(1-x/2)_+^4$. At squared radius $4+x$ write $p_x=p(x)$. We aim to bound the sum $M$ of the weights at a packing site by $N>2$.

## Kernels

Use $B_{xy}(t)$ giving a positive semidefinite matrix on the directions with labels $x,y$. The value on the diagonal of label $x$ is $B_{xx}(1)$. For instance take a sum of normalized zonal functions on the unit sphere in dimension sixteen with positive semidefinite coefficients on the labels, including degree zero if desired.

Condition on a unit vector of label $x$. Use a positive semidefinite kernel $W_x(t;u,v)$ on the remaining unit vectors, with $u,v$ their products with the root and $t$ their product with one another. We allow a constant vector in this Gram system with squared length $c_x$ and inner product $b_x(u)$ with a vector at product $u$. Put $D_x(u)=W_x(1;u,u)$. The entire choice of projected kernels is allowed to vary with the **root label**, and the two other labels do not enter. This includes nonnegative interpolation of projected Gram systems.

## The directional price

For each marked pair with product $t$ take any collection of directions $e=\alpha u_i+\beta u_j$ of unit length, with nonnegative multipliers depending on $t$ alone. Symmetrize in the order of the pair. For each such choice define
$$
 H_x(v)=\frac{(2(v_+)^2-1-x/4)_+}{1-x/4},\quad
 \Phi_x(t;u,v)=H_x(\alpha u+\beta v)/p_x,\quad
 K_{yz}(t)=1-H_y(\alpha+\beta t)-H_z(\alpha t+\beta).
$$
Use the same linear combination for $\Phi$ and $K$. These yield
$$
 \sum_{k\ne i,j}p_{x_k}\Phi_{x_k}(t;t_{ik},t_{jk})\le K_{x_i x_j}(t)
$$
by the [directional estimate](plan.md). More generally use any charges with this property. If a direction degenerates at $t=-1$, omit it there.

## Two sign tests

Take real functions $A_x(t)$, with no sign constraint, and put $r_x=(c_x+p_x B_{xx}(1))/(N-p_x)$. The first test uses just the two radii and their product $t$.

$$
\begin{aligned}
0>&B_{xy}(t)+K_{xy}(t)+\tfrac12(r_x+r_y)+b_x(t)+b_y(t)\\
  &+\tfrac12[p_yD_x(t)+p_xD_y(t)]
 +\tfrac12(N-p_x-p_y)[A_x(t)+A_y(t)] .
\end{aligned}
$$

Require this for $0\le x,y<h$ and $-1\le t\le T(x,y)=(4+x+y)/(2\sqrt{(4+x)(4+y)})$.

The second test uses just the three angular products of a triangle, with a maximization in **one label at a time**. Put
$$
 G(t;u,v)=\sup_{\substack{0\le x<h\\ \max(u,v)\le T(x,h)}}
 \left[W_x(t;u,v)-\Phi_x(t;u,v)-\tfrac12(A_x(u)+A_x(v))\right].
$$
Require
$$
 G(t;u,v)+G(u;v,t)+G(v;t,u)\le0
$$
on the feasible angular triples $-1\le t,u,v\le T(h,h)$ with $1+2tuv\ge t^2+u^2+v^2$. Supremum here may be replaced by any upper bound.

## Consequence

Then $M<N$ for every packing star. Indeed if $M\ge N$, dilate the packing to attain $N$, possible by continuity and the bounded radial range. Use just the finitely many positive weights. Sum the positive kernel $B$ with coefficients $p_i=p_{x_i}$. Add the squared norm at each marked neighbour $i$ of the vector giving $c_{x_i}$ plus the other kernel vectors with coefficients $p_j$, multiplied by $p_i$. Distinct triples have total at most
$$
 \sum_{i\ne j}p_i p_j\left[K_{x_i x_j}(t_{ij})+
                       (N-p_i-p_j)A_{x_i}(t_{ij})\right].
$$
This follows by cyclic summation and the directional price. The angular restriction on each label holds by separation since $T$ increases in each radius in this range. The terms supported at one neighbour alone give $\sum_i p_i (N-p_i)r_{x_i}$. The other two-neighbour terms are exactly accounted for in the first test, including the cost $p_jD_{x_i}(t_{ij})$ from the repeated leaf. Summing that test with coefficients $p_i p_j$ over ordered distinct pairs gives a strict contradiction.

A strict sign in the angular test and weak sign in the pair test also suffice. When using the triple test alone for strictness take $N>2$ and $p\le1$ so at least three neighbours occur. Throughout we assume weights at most one, as for the main trial.
