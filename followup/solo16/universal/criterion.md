# A projected three-neighbor term with a free vector at the projection site

This is a sufficient criterion for a density bound in dimension 16. The numerical search by itself does not prove that the criterion holds. All squared distance parameters are $r=|x|^2/4$, with minimum one. Write $N=65535$ for a fixed choice of scale.

## The base argument

It suffices to bound periodic packings, by taking a large finite patch in a cube and repeating with a boundary allowance of two. To see the reduction for upper density in balls, partition a ball into cubes with side tending to infinity and small compared to its radius. Cubes intersecting the boundary have negligible total volume fraction and contain only a negligible fraction of the centers by separation. A full cube of at least the average asymptotic density therefore exists along a suitable sequence. Write $\lambda$ for the number of centers per unit volume of the periodic packing and use averages over centers in a fundamental domain.

Use the classical Laguerre polynomials
\[
 P(v)=\sum_j z_j\frac{L_j^7(v)}{\binom{7+j}{7}},\qquad
 Q(v)=\sum_j(-1)^j z_j\frac{L_j^7(v)}{\binom{7+j}{7}} .
\]
The generating function $(1-u)^{-8}\exp(-vu/(1-u))$ shows, by Fourier transformation of the resulting Gaussian with the $e^{-2\pi i x\cdot y}$ convention, that $L_j^7(2\pi |x|^2)e^{-\pi |x|^2}$ has eigenvalue $(-1)^j$. Rescale $x$ by $\sqrt{\sigma/(8\pi)}$ and put $H(s)=Ne^{-\sigma s/2}P(\sigma s)$ for $\sigma>0$. Require $Q\ge0$ on $[0,\infty)$ and $Q(0)>0$. The usual periodic Poisson bound, obtained by summing squared absolute values of the structure factors at dual lattice vectors, gives
\[
  NP(0)+\operatorname{av}_x\sum_{y\ne x} H(s_{y-x})
  \ \ge\ \lambda N(8\pi/\sigma)^8 Q(0).
\]
Here and below sums at a center include all translates of each site, excluding only the center itself.

Fix $1<T<2$. The short neighbors of a center are those with parameters $r<T$. Use all the directions separately. Write $x=(r-1)/(T-1)$ for a normalized parameter, $v(x)$ for the column of the first $k$ Chebyshev polynomials evaluated at $2x-1$, and $w(x)=(1-x)^h$ with integer $h\ge1$. For the angles use $U_j(t)=C_j^7(t)/C_j^7(1)$. Choose positive semidefinite matrices
\[
 \begin{pmatrix}g&c^\top\\c&G_0\end{pmatrix},\quad G_1,\ldots,G_{2p}.
\]
Define
\[
 L(x,y,t)=\sum_j (rs)^{(j\bmod2)/2}v(x)^\top G_j v(y)U_j(t),
 \qquad D(x)=w(x)c^\top v(x)+w(x)^2L(x,x,1)/2.
\]
Use $s=1+(T-1)y$ and cosine $t$. At each center, by the addition theorem, $g/2$ plus the sum of $D$ over short neighbors and of $w(x)w(y)L(x,y,t)$ over unordered pairs of different short neighbors is nonnegative.

## Projecting through a third neighbor

One may add any number of the following corrections. Each uses a projected kernel $F$ of [the spherical three-point bound](../../../sprint/a09/strong/README.md), a number $b\ge0$ and a cosine cutoff $c_*$. Require
\[
  F(u,v,t)+F(v,t,u)+F(t,u,v)\le -3b
\]
for three directions with pairwise cosines $u,v,t\le c_*$. Specifically use the stored positive semidefinite matrices $M_j$, with $F$ their sum of projected Gram kernels as in that proof, and $b=b_{11}$. Explicitly, with $P_j^{15}$ the normalized dimension-15 Gegenbauer polynomial and $Y_j(u)$ the column of $C_i^{7+j}(u)$ through $i=D-j$, take
\[
 F(u,v,t)=\sum_{j=0}^D ((1-u^2)(1-v^2))^{j/2}
 P_j^{15}\left(\frac{t-uv}{\sqrt{(1-u^2)(1-v^2)}}\right)
 Y_j(u)^\top M_j Y_j(v)
\]
by polynomial continuation. The projection onto the orthogonal complement of a direction annihilates all positive harmonic degrees at the projection direction.

Use a nonnegative weight $q(x)=w(x)l(x)$ with $l(x)=(1-fx)_+^m$ for $f>0$ and integer $m\ge2$. Require $1-1/(2B)\le c_*$, $B=1+(T-1)/\max(1,f)$. Two neighbors of positive weight have cosine at most $c_*$ by the law of cosines. Set
\[
 J(t)=F(t,t,1)+b,\quad B_0=M_0\oplus (b),\quad
 \phi(t)=(Y_0(t)^\top,1)^\top ,
\]
where $Y_0$ is the unnormalized Gegenbauer column of the projected degree-zero block. Choose a real matrix $W$, $\rho>0$, and symmetric $C$ with
$\rho C-W B_0 W^\top\succeq 0$.
Let $a(x)$ be the column of the first $\ell$ Chebyshev polynomials at $2x-1$, with $\ell$ the number of rows of $W$. Make the following additions to the functions in the base argument.
\[
 \begin{split}
 D(x)&\mathrel{+}=q(x)a(x)^\top C a(x),\\
 L(x,y,t)&\mathrel{+}=l(x)l(y)
 \left[\rho(q(x)+q(y))J(t)+2(a(x)+a(y))^\top W B_0\phi(t)\right].
 \end{split}
\]

**Proof of the correction.** Fix a center and short neighbors indexed by $i$. Use $q_i=q(x_i)$ and project through neighbor $i$. For the other neighbors $j$ use coefficients $q_j$ in the projected kernels. In the zero block add the vector given by the first coordinates of $B_0^{1/2}W^\top a(x_i)/\rho$. The other blocks have no extra vector. Sum the nonnegative squared norms with weights $\rho q_i$. The terms with $i,j,k$ distinct have sum at most $-\rho b\sum_{i,j,k\ {\rm distinct}}q_iq_jq_k$ by cyclic symmetry. The terms with $j=k\ne i$ give $\rho\sum_{i\ne j}q_iq_j^2 F(t_{ij},t_{ij},1)$.

Also add the nonnegative scalar squares
\[
 \rho \sum_i q_i b\left(\sum_{j\ne i}q_j+
       (W^\top a(x_i))_{\rm last}/\rho\right)^2 .
\]
This cancels the bound on the distinct terms, adds $b$ to the repeated-index function and completes the cross term involving $B_0\phi$. The remaining cost for neighbor $i$ is $q_i a(x_i)^\top W B_0 W^\top a(x_i)/\rho$, at most $q_i a(x_i)^\top C a(x_i)$. Thus the specified additions have nonnegative total. This derivation allows the vector at the projection site to vary with its distance to the center.

## Paying for pairs with a long opposite edge

Fix $e>0$ with $e^2<T$. Put
\[
 g(d)=\frac{2+e-d/2}{1-e^2/T},\qquad
 A(g)=\min\left(1,\max\left(0,1-g,\tfrac12-\tfrac7{15}g,
 \max_b\frac{1/15+b^2-g((1-2b)/15+b^2)}{(1+b)^2}\right)\right)
\]
where the inner maximum uses $b=0.25,0.33,0.4,0.5,0.75,1,2,4$. For an edge of parameter $d\ge T$, use
\[
  B(r,s,d)=A(g(d))\left(1-((r+s-2)/e)^2\right)_+.
\]
Then the sum of $B$ over common short neighbors of the endpoints is at most one.

Indeed scale to minimum distance one. For contributing centers the squared radius about the midpoint is at most $1+e/2-d/4$, and the absolute coordinate along the line is at most $e/(2\sqrt d)$. Orthogonal projection to dimension 15 followed by scaling by $(1-e^2/T)^{-1/2}$ leaves separation at least one, in a ball of squared radius $g/2$. For $g<1/2$ there is at most one point. For $g\ge 2$ all candidates in the maximum are nonpositive or zero. Otherwise the cosines are at most $t=1-1/g$ by monotonicity in the radii, with the case of one point immediate. Apply the spherical linear programming bound with
\[
 z-t,\qquad (z-t)(z+1),\qquad (z-t)(z+b)^2 .
\]
Only polynomials giving strictly positive constant Gegenbauer coefficient are used. The ratios of that coefficient to the value at one are the terms in the maximum. All higher coefficients are nonnegative for a positive ratio. For the cubic the signs to check reduce to $2b-t\ge0$ and $b^2-2bt+3/17\ge0$. Indeed a positive constant requires $t<2b/(1+15b^2)\le1/\sqrt{15}$, with $2b>t$ and $b^2-2bt\ge-t^2$ when $t\ge0$. The dimension-15 spherical linear programming argument follows by summing the polynomial over ordered pairs including the diagonal and using the addition theorem. It bounds the count times each positive ratio by one.

## A midpoint refinement and integer counts

Files with `shares` equal to `integer` require $e\le1/100$ and replace $A(g(d))$ by
\[
  \min\left(1,\max\left\{ A(g(d)),\ D-6e^2,\
     \max_{1\le n\le9}\min\left(\frac1n,32(D-e)-\frac{31}{n+1}\right)\right\}\right),
  \qquad D=d/2-1 .
\]
Each candidate depends only on the edge. Thus, for each fixed edge, it suffices to prove the sum bound for any candidate which can attain the maximum. All use the same taper $(1-(v/e)^2)_+$ with $v=r+s-2$.

Let $p_i$ be the displacement of center $i$ from the midpoint of the edge, still at minimum separation one, and write $v_i$ for its value of $v$. Then $2|p_i|^2=1-D+v_i$. For **any** nonempty subset of $m$ such centers we have
\[
 \binom m2\le\sum_{i<j}|p_i-p_j|^2
  =m\sum_i |p_i|^2-\left|\sum_i p_i\right|^2,
 \qquad\text{hence}\qquad \sum_i(D-v_i)\le1 .
\]
In particular $(D-v_i)_+$ can be charged to each center by choosing the subset where it is positive.

Write $a=D-6e^2$. If $a\ge1/24$, then
\[
       D-v-a(1-v^2/e^2)=6e^2-v+av^2/e^2\ge0
\]
by the discriminant. This proves the sum bound in that case. Below $1/24$ the new candidate is already covered by $A(g)$. Indeed at $D=1/24+6e^2$ we have $g<0.97$, so $1/2-7g/15>1/24$. Its slope in $D$ is less than one, giving the comparison for all lower $D$.

For the integer term let $m$ now count all centers with positive taper. If $D-e\le1/(n+1)$, the affine term is at most $D-e$, so it is bounded by $D-v_i$ whenever $v_i<e$. Otherwise the sum bound gives $m(D-e)<1$ when $m>0$. Hence $m\le n$ by integrality, and the cap $1/n$ suffices. The slopes 32 give continuous transitions, to simplify interval verification. No distributional or generic-position assumption enters this step.

## A weighted projection with the individual radii retained

For the additional version with `shares` equal to `weighted`, require $T\ge8/5$ and $0<e\le1/100$. Keep all the candidates of the integer version and add the following to the maximum before clipping at one. Use $g_0=1-D=2-d/2$, and write
\[
  A_b(u)=\frac{1/15+b^2-u((1-2b)/15+b^2)}{(1+b)^2},\qquad
  a_b=A_b(g_0)-h_b e^2.
\]
Use $b=0.33,0.4,0.5,0.6,0.75,1,1.25,1.5$ and $h_b=1$ below one, $h_b=2$ otherwise. We prove that the share using $a_b$ is valid whenever it maximizes the candidates.

Here $g_0\le6/5$. For $g_0\le9/10$ the candidate $D-6e^2$ dominates each $a_b$, by comparing slopes and substituting $g_0=9/10$. In the remaining interval take the centers with $v_i<e$, and put $w_i=1-v_i^2/e^2$, $W=\sum w_i$. If there is at most one center the clip at one suffices. Otherwise project their displacements $p_i$ onto the perpendicular space of dimension 15. For a pair put $s=(v_i+v_j)/2$. The axial coordinates have magnitudes at most $v_i/(2\sqrt d)$ and $v_j/(2\sqrt d)$. Thus the projected squared separation is at least $1-s^2/d$. Each projected squared radius is bounded above by $(g_0+v_i)/2$ or $(g_0+v_j)/2$, hence at most $0.605$. Neither projection can be zero. The cosine of their directions satisfies
\[
 t_{ij}\le\frac{g_0-1+s+s^2/d}{\sqrt{(g_0+v_i)(g_0+v_j)}}
 \le t_0+\frac{9s}{8g_0}<\frac9{50},
 \qquad t_0=1-1/g_0 .
\]
The first bound uses monotonicity in the radii, since either squared radius is less than the squared separation. For the second the denominator lies between $g_0$ and $g_0+s$. The increase over $t_0$ is at most $(s/g_0)(1+s/d+(1-g_0)_+/g_0)$, and $10/9+1/160<9/8$.

Apply the spherical addition formula on the projected directions with
\[
  F(t)=g_0(t-t_0)(t+b)^2/(1+b)^2 .
\]
It has $F(1)=1$, constant coefficient $A_b(g_0)$ and nonnegative higher coefficients. Indeed $t_0\le1/6$, $2b-t_0\ge0$ and $3/17+b^2-2bt_0>0$. Put $c_b=(9/8)((b+9/50)/(1+b))^2$. Off the diagonal $F(t_{ij})\le c_b(v_i+v_j)/2$, since one need only consider $t_{ij}>t_0\ge-1/9$. Hence
\[
 A_b(g_0) W^2\le\sum_i w_i^2+c_b W\sum_i w_i v_i .
\]
For $\mu=\sum_i w_i v_i/W$, Cauchy gives $\sum_i w_i^2\le W(1-\mu^2/e^2)$.

When $a_b$ maximizes the candidates it satisfies $a_b>c_b^2/(4h_b)$. To see this, compare $A_b(g_0)$ with the preceding $A_{b'}(g_0)$ in the list. The costs $h_b$ are nondecreasing. Thus $g_0$ cannot exceed the crossing of the two affine functions, using $6/5$ at the first index. The eight upper endpoints are
\[
 6/5,\quad435/373,\quad83/75,\quad16/15,\quad304/293,\quad
 90/89,\quad134/135,\quad53/54 .
\]
At each endpoint $u$ direct substitution gives $A_b(u)-h_b/10000>c_b^2/(4h_b)$, as checked in [weights.py](weights.py) with [exact comparisons](weights.log).

If $a_b W>1$, divide the addition-formula estimate by $W^2$ to get
\[
 A_b(g_0)<a_b(1-\mu^2/e^2)+c_b\mu
 \le a_b+c_b^2e^2/(4a_b)\le A_b(g_0),
\]
a contradiction. This proves the share bound.

## Required signs

1. Require $H(r)+D(x)\le0$ on $1\le r\le T$ and $H(d)\le0$ on $d\ge T$.
2. On any triangle with $1\le r,s,d\le T$, require the sum of the three contributions $w(x)w(y)L(x,y,t)$ to be nonpositive, one for each vertex. Here $t=(r+s-d)/(2\sqrt{rs})$.
3. For $1\le r,s\le T$ and $T\le d\le(\sqrt r+\sqrt s)^2$, require $L(x,y,t)+2B(r,s,d)H(d)\le0$.

For the second test, sort the normalized parameters as $x\le y\le z$. Parametrize $1-x=u$, $1-y=uv$, $1-z=uvw$ on the cube. Divide by $(u^2v)^h$ in the interior, leaving multipliers $1,w^h,(vw)^h$ on the respective $xy,xz,yz$ terms. For the third test, put $t=-1+(1+(r+s-T)/(2\sqrt{rs}))z$ on the cube.

Add the nonnegative local expressions to the left side of the Poisson estimate. The short single terms are paid for by the first test. Every complete short triangle is counted at its three vertices and satisfies the second test. For a pair of short neighbors with a long opposite edge, the third test suffices because $0\le w(x)w(y)\le1$ and that edge supplies $2H(d)$ from the two orientations. The sum of the shares is at most one as proved above. Periodic counting is valid by translation of the selected representatives, or by first counting the bounded-range terms in large boxes and passing to the limit. The remaining Gaussian sums are absolutely convergent. Consequently
\[
 \lambda\frac{\pi^8}{8!}\le
 \frac{(\sigma/8)^8}{8!\,Q(0)}
       \left(P(0)+\frac{g}{2N}\right).
\]
The $g$ in the final display is the first matrix entry.

## Affine lower bound used in the primary verifier

On a box in the variables $\sqrt r,\sqrt s,t$, where $t$ is the cosine,
the primary verifier stores lower bounds on the tensor Bernstein coefficients
of the negative kernel. The scalar credit from the opposite edge can vary
rapidly where this kernel is nearly tight. The additional test in
[long.cc](long.cc) incorporates the slope of the credit.

Extend the credit $C$ over the whole box by taking the positive part of
the negative radial factor, using the same continuous share and clipping
the taper below at zero. This agrees on $d\ge T$ by the radial test.
Let $z$ denote the box center, $h_i$ the half-widths, and $D_i$ interval
enclosures of the partial derivatives on each smooth piece. For any
chosen slopes $v_i$,
\[
 C(x)\ \ge\ C(z)+\sum_i v_i(x_i-z_i)
               -\sum_i h_i\max_{u\in D_i}|u-v_i|.
\]
Integrate along the line segment from $z$ to $x$. At a maximum or
minimum the derivative enclosure includes the active branches. A segment
contained in a tie has the same tangential derivative from either branch.
All functions are piecewise smooth with finitely many pieces along the
segment. The coefficient at multi-index $j$ of this affine lower bound
in tensor degrees $n_i$ is given by setting $x_i-z_i=h_i(2j_i/n_i-1)$.
The constant and each of the three increments are independently rounded
down after scaling. Their magnitudes are bounded by $2^{59}$ before
addition to a kernel coefficient of magnitude at most $2^{60}$.
Nonnegativity of every resulting sum certifies the box.
