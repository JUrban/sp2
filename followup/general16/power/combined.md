# A single test that keeps all three radii

[Weighted direction estimate](plan.md) · [Separate sign tests](divide.md) · [Finite tests](tests/README.md)

Use the notation of the separate tests. In a packing star the neighbours $y_i=\sqrt{4+x_i}u_i$ have weights $p_i=p(x_i)$ at excess squared distances $x_i\in[0,h)$, $h<4$, with $p$ continuous after extension by zero and $0<p_i\le1$. Write $t_i=u_j\cdot u_k$ at the position of $i$ in a triple of distinct indices $i,j,k$, so $t_i\le T(x_j,x_k)$. In each cyclic term use
$$
 B_{jk}=B_{x_j x_k}(t_i),\quad b_j=B_{x_j x_j}(1),\quad
 W_i=W_{x_i}(t_i;t_j,t_k),\quad D_j(t)=W_{x_j}(1;t,t).
$$
The pair kernel $B$ and each projected kernel $W_{x_i}$ are positive semidefinite as in the separate tests. The additional constant vector there can be taken to be zero. At fixed total weight $N$ we can add that vector divided by $N-p_i$ to each projected vector at root $i$.

Use any symmetric prices $\Phi_i=\Phi_{x_i}(t_i;t_j,t_k)$ and $K_{jk}=K_{x_j x_k}(t_i)$ with
$\sum_{i\ne j,k}p_i\Phi_i\le K_{jk}$ for each ordered pair. We will apply the weighted direction estimate for this.

## Sufficient condition

For $N>2$ put $m=N-1$, $\alpha=(N-2)/m$ and $\gamma_{jk}=(N-2)/(N-p_j-p_k)$. Suppose every feasible triple satisfies
$$
 \sum_{\mathrm{cyc}}
 \left\{
 \alpha W_i+\gamma_{jk}\left[
 B_{jk}
 +\tfrac12\left(\frac{p_j b_j}{N-p_j}+\frac{p_k b_k}{N-p_k}\right)
 +\frac{p_jD_k(t_i)+p_kD_j(t_i)}{2m}
 +3K_{jk}\right]
 -3(N-2)\Phi_i
 \right\}<0 .
$$
Then the star has weight less than $N$.

To check this, suppose we reach $N$, dilating first if necessary. Sum the displayed inequality over distinct ordered triples with product weights and divide by three. We can keep one cyclic term. For fixed $j,k$ summing over $i$ in the bracket terms cancels the denominator of $\gamma_{jk}$. Thus the $B,b$ terms become $N-2$ times the squared norm for $B$ with weights $p_j$, including its diagonal. The price terms total at least zero. The $D$ terms give
$$
 \alpha\sum_{j\ne k}p_j p_k^2 D_j(u_j\cdot u_k).
$$
These are exactly the missing diagonals when combining the $W$ terms into $\alpha$ times the sum over roots of $p_i$ times a squared norm with weights $p_j$ on the other neighbours. This contradicts strict negativity since at least three neighbours have positive weights.

## Choices in the search

For direction coefficients $a,b$ use $e=a u_j+b u_k$ and $L=(a^2+b^2)/2+ab t_i$. Write
$$
 H_x(v)=\frac{((v_+)^2-L(1+x/4))_+}{1-x/4}.
$$
By homogeneity $\sum_i H_{x_i}(e\cdot u_i)\le L$, including the two endpoints. This holds also for $e=0$. Hence take
$$
 K_{jk}=L-H_{x_j}(a+b t_i)-H_{x_k}(b+a t_i),\qquad
 \Phi_i=\frac{H_{x_i}(a t_k+b t_j)}{\max(p_i,\epsilon)}
$$
for any fixed $\epsilon>0$. Average over both endpoint orders. Nonnegative linear combinations with coefficients depending on $t_i$ are allowed. The search uses piecewise linear tents in $t_i$.

One option for the central kernel uses sums of normalized Gegenbauer polynomials in dimension sixteen times $(1+s r(x_j))(1+s r(x_k))$ with nonnegative coefficients. Here $r$ is a fixed function of the label and $s$ ranges over a small set. For the projected kernels use
$$
 W_x(t;u,v)=\sum_\ell
 \langle F_\ell(u;x),F_\ell(v;x)\rangle R^\ell
 P_\ell^{(15)}((t-uv)/R),\qquad R^2=(1-u^2)(1-v^2).
$$
Use polynomial continuation at $R=0$. Taking $F_\ell$ affine in $r(x)$ reduces evaluation of each projected term to a quadratic in one variable. For a fixed angular triple the remaining radial maximization uses three such functions, three prices at individual vertices and three functions of pairs of labels. The coupled test needs no estimate that replaces the incident angle constraints by a worst-case radius at the other end.

Finding coefficients for this test on a finite mesh would still leave the continuous sign problem.
## Retaining both end labels

More generally use a projected positive semidefinite kernel on **labelled** directions at each fixed root. In the display above use
$$
 \langle F_\ell(u;x,y),F_\ell(v;x,z)\rangle
$$
for a root with label $x$, leaves with labels $y,z$ and root products $u,v$ respectively. In the sufficient condition take $W_i$ with these labels, and take $D_j(t_i)$ with labels $x_j$ at the root and $x_k$ at both leaves. The same proof works. The last sum in that proof now uses the diagonal for the actual repeated leaf $k$ at root $j$.

The [search](search/README.md) takes
$$
 F_\ell(t;x,y)=A_\ell(t)+r(x)B_\ell(t)+r(y)C_\ell(t)+r(x)r(y)D_\ell(t),
$$
with vector-valued functions in this formula. At a fixed root the resulting product is quadratic in the root parameter and affine in each of the others. Thus a precomputation of twelve coefficients per pair of incident angles and degree suffices. The two coefficients with the first power of the root label and an individual leaf label include contributions from $A_\ell,D_\ell$ as well as $B_\ell,C_\ell$. Keeping the order of the two incident edges consistent matters in this expansion.
