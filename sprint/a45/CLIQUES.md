# Fourth-order correction at 79 near neighbors

This specializes [a31's clique method](../a31/CLIQUES.md) and [overcount estimate](../a31/PLUS.md) to dimension six. We use a refinement suggested by a44, retaining the exact radial factor in the four-cap integral. The [verifier](clique.py) checks the polynomial and numerical inequalities below.

Use the notation of [the main proof](README.md) with $n=79$. In the graph on the near neighbors join $i,j$ when $u_{ij}\ge0.48$. Write $e_i=d_i-2,\ \mathcal E=\sum e_i$, and $\eta_{ij}=(u_{ij}-0.5)_+,\ g_{ij}=(0.5-u_{ij})_+$. Let $E,G$ sum $\eta,g$ respectively over unordered edges. We have $u_{ij}\le 0.5+(e_i+e_j)/4\le0.51$ by [the pair calculation](PAIRS.md). We will show
$$
 10^6J_x+\sum_{i<j} W_*(u_{ij})+6000\mathcal E>490 .
$$

## Degrees and projections

The degree of a vertex is at most 28. Indeed, project its neighbors on the orthogonal complement of its direction and normalize. A pair with cosine $u$ and incident cosines $r,s$ to the anchor has projected cosine
$$
 t_1=(u-rs)/\sqrt{(1-r^2)(1-s^2)}\le0.37 .
$$
This is increasing in $u$, decreasing in each of $r,s$ since $ru-s,su-r<0$, so use $u=0.51,\ r=s=0.48$.

Any two vertices have at most 14 common neighbors. Opposite anchors have none. Otherwise the coordinates $\rho,\xi$ of each common neighbor along the normalized sum and difference of the anchors satisfy
$$
 \rho\ge m=0.48\sqrt{2/1.51},\qquad |\xi|\le v=0.03/\sqrt{0.98}.
$$
If one residual projection vanishes there cannot be another common neighbor, since their cosine would be at least $m\sqrt{1-v^2}-v^2>0.51$. Otherwise the projected cosine
$$
 t_2=\frac{u-\rho\rho'-\xi\xi'}
 {\sqrt{(1-\rho^2-\xi^2)(1-\rho'^2-\xi'^2)}}\le0.30 .
$$
When the numerator is positive, increase it to $0.51+v^2-\rho\rho'$. We then have $\rho,\rho'<(0.51+v^2)/m<1-v^2$, so we can replace both squared difference coordinates in the denominator by $v^2$. This last quotient decreases with each of $\rho,\rho'$ by $0.51+v^2<m(1-v^2)$. Evaluate it at $m,m$.

The two size bounds use the spherical linear programming test. For a polynomial $p$ with nonnegative Gegenbauer coefficients in the projected dimension and nonpositive values on the allowed off-diagonal interval, a set of $N>0$ points satisfies $cN^2\le\sum_{ij}p(t_{ij})\le Np(1)$, where $c$ is the degree-zero coefficient. The verifier gives such polynomials in dimensions five and four with $p(1)/c<29,15$ respectively. The degree bound also gives $E\le7\mathcal E$.

## Counting cliques

Use the three polynomials $f_j$ in **coefs** in [clique.py](clique.py), with nonnegative normalized Gegenbauer coefficients in dimension $6-j$ in units $10^{-7}$. Here the notation $f_j$ is local to this section. Put $c_j$ equal to the degree-zero coefficient and $h_j=f_j(1)$. Define $y_j(u)=f_j((2(j+1)u-j)/(j+2))$. The argument is the projected cosine at $j$ anchors when all incident and inter-anchor angles have cosine $0.5$. For nonedges define $H_j$ as the sum of $(y_j(u))_+$ over unordered pairs with $0.20\le u<0.48$, giving zero contribution below $0.20$.

For each row of the next table, $f_j\le0$ on $[-1,a]$, $f_j\le1$ on $[a,b]$, and $0\le f'_j\le D$ on $[a,c]$. Also $y_j$ is increasing on $[0.20,0.48]$.

| $j$ | $a$ | $b$ | $c$ | $D$ |
|---|---|---|---|---|
|0|0.20|1/2|0.51|10|
|1|−1/15|1/3|0.37|7|
|2|−0.20|1/4|0.30|5|

Fix an ordered $j$-clique of anchors and project the common neighbors. Bound $f_j$ for two distinct common neighbors $i,k$ by their edge indicator plus their nonedge contribution to $H_j$ and the following corrections.

* With no anchor, add $10\eta_{ik}$.
* For anchor $a$, add $10\eta_{ik}+7(g_{ai}+g_{ak})$.
* For anchors $a,b$, add $8\eta_{ik}+5(g_{ai}+g_{ak}+g_{bi}+g_{bk}+g_{ab}+\eta_{ab})$.

To verify, first increase the ideal $u$ from $0.5$ by $\eta$ when applicable. The argument slopes are $1,4/3,3/2$. For changes to the other coordinates integrate the derivative of $\max(0,f_j(\max(a,t)))$ with $a$ the table threshold and $t$ the varying projected argument. This function majorizes the polynomial throughout the actual range, has slope between zero and $D$ above the threshold and is zero below it. In particular ideal arguments below $-1$ require no polynomial sign there. The coordinate bounds below allow us to ignore any changes that decrease $t$.

For one anchor, whenever $t_1\ge-1/15$ we have $u>0$ and $|\partial_r t_1|,|\partial_s t_1|\le0.51/(1-0.51^2)^2<1$. Both derivatives are negative. For two adjacent anchors of cosine $s$ write
$$
 M=\begin{pmatrix}1&s\\s&1\end{pmatrix}^{-1},\quad
 p=(u_{ai},u_{bi})^\top,\quad z=Mp,\quad r^2=1-p^\top Mp,
$$
with primes for $k$. Then $t_2=(u-p^\top Mp')/(rr')$. Throughout the interpolation of the five coordinates from $0.5$ to their actual values,
$$
 0.28\le z_j,z'_j\le0.38,\qquad
 r^2,r'^2\ge 1-\frac{1.02^2}{2(1+0.48)}-\frac{0.03^2}{2(1-0.51)}>0.647.
$$
The bound $t_2\le0.30$ above uses just the coordinate ranges and still applies. On $t_2\ge-0.20$ we have
$$
 \partial_{p_j}t_2=\frac{-z_j'+t_2z_j r'/r}{rr'}\in[-1,0],
 \qquad
 \partial_s t_2=\frac{z_1z'_2+z_2z'_1}{rr'}
      -t_2\left(\frac{z_1z_2}{r^2}+\frac{z'_1z'_2}{r'^2}\right)\in[-1,1].
$$
This proves the correction bounds.

Let $K_j$ count ordered $j$-cliques. Put $z_1=22.56,z_2=10.15$, $b_j=2c_j z_j-h_j$. The harmonic lower bound for the ordered off-diagonal sum over $N$ common neighbors is $c_jN^2-h_jN$, at least $b_jN-c_jz_j^2$ for $j=1,2$. Summing over the anchors gives
$$
\begin{aligned}
 K_2&\ge79(79c_0-h_0)-2H_0-20E,\\
 K_3&\ge b_1K_2-79c_1z_1^2-28H_1-280E-756G,\\
 K_4&\ge b_2K_3-c_2z_2^2K_2-364H_2-4732E-9100G .
\end{aligned}
$$
In the second line an unordered pair has at most $2\cdot14$ orders with anchor, and the two incident gap terms use each edge at most $4\cdot27$ times. In the last line each fixed unordered pair, whether the anchors or the two projected vertices, leaves at most $2\cdot14\cdot13=364$ choices because the remaining two vertices are common neighbors. For an incident edge such as $(a,i)$, choose $b$ among their at most 14 common neighbors. Then $k$ is a common neighbor of $(a,b)$ distinct from $i$, giving at most 13 choices. With either order of the incident pair the same bound of 364 applies.

Set $B=b_1 b_2-c_2z_2^2$. The verifier checks $0<B\le390$, $0<b_2\le16$. Substituting the first two inequalities in the third gives
$$
 K_4\ge K-780H_0-448H_1-364H_2-17012E-21196G,\qquad
 K=B\cdot79(79c_0-h_0)-79 b_2 c_1 z_1^2 .
$$

## Overlap of four caps

For four vertices of a clique let $a=\sum_i e_i+\sum_{i<j}g_{ij}$ within the clique. We show that the common volume measured in millionths is at least $v(1-36a)$, $v=0.1673$. Assume $a\le1/36$, since otherwise the bound is trivial.

Let $F$ be the Gram matrix of their directions, $h_i=d_i/2$, $F_0=(I+\mathbf1\mathbf1^\top)/2,\ Z=F-F_0$. Since $\sum\eta_{ij}\le 3\sum e_i/4$, the absolute sum of entries of $Z$ above the diagonal is at most $a$. Hence $F\succeq (1-2a)F_0$. For $\lambda=F^{-1}h$, use $F_0^{-1}=2I-0.4\mathbf1\mathbf1^\top$. The maximum norm of $h-0.4F\mathbf1$ is at most $a/2$, by separating the positive and negative terms. The Neumann series in the maximum row-sum norm gives
$$
 |\lambda_i-0.4|\le1.4a/(1-2.8a)\le1.52a,
 \qquad 0.357<\lambda_i<0.443 .
$$
These estimates hold along the line from $F_0,\mathbf1$ to $F,h$. There the derivative of $h^\top F^{-1}h$ with respect to the interpolation parameter is
$\sum_i\lambda_i e_i-2\sum_{i<j}\lambda_i\lambda_j Z_{ij}$, between 0 and $0.443a$ since $0.357>2(0.443)^2(3/4)$. Thus $\delta=1.67-h^\top F^{-1}h$ belongs to $[0.07-0.443a,0.07]$.

Use nonnegative slacks $s_i$ in the cap inequalities and integrate the two-dimensional fiber perpendicular to the directions. The common volume, in unscaled units, is
$$
 \frac{\pi}{\sqrt{\det F}}\int_{s\ge0}(\delta-2\lambda^\top s-s^\top F^{-1}s)_+\,ds.
$$
Indeed the projection coordinates $h+s$ have minimum inverse-image squared norm $(h+s)^\top F^{-1}(h+s)$, and the change to projection coordinates gives the determinant factor. Substitute $s_i=\delta r X_i/(2\lambda_i)$ with $r\ge0,\ \sum_iX_i=1,\ X_i\ge0$. Write $D=\operatorname{diag}(\lambda)$, $q=X^\top D^{-1} F^{-1}D^{-1}X$, using uniform expectation on this simplex. With $z(c)=2/(1+\sqrt{1+c})$, the result is
$$
 \frac{\pi\delta^5}{1920\sqrt{\det F}\prod\lambda_i}
   \mathbb E\Big[z(\delta q)^4\big(1+\tfrac23(1-z(\delta q))\big)\Big].
$$
The Jacobian contributes $r^3$ and the simplex has volume $1/6$ in three coordinates. The normalized radial factor is the ratio of $\int r^3(1-r-cr^2/4)_+\,dr$ to $\int_0^1 r^3(1-r)\,dr=1/20$. Substituting $r=z(c)t$ gives the displayed factor. It is decreasing convex in $c$ by the original integral.

For $w_i=1/\lambda_i$ we have $2.5-9.5a\le w_i\le2.5+10.65a$. The simplex second moments and $F^{-1}\preceq F_0^{-1}/(1-2a)$ imply
$$
 \mathbb E q\le \frac{1.6\sum_i w_i^2 + w^\top F_0^{-1} w}{20(1-2a)}
 \le\frac{8(2.5+10.65a)^2+8(10.08a)^2}{20(1-2a)}
 \le2.5+35a .
$$
The second inequality uses $w^\top F_0^{-1}w=1.6\bar w^2+8\operatorname{Var}(w)$ and bounds the variance by one quarter of the squared range. After clearing the positive denominator the last check reduces to $a=1/36$ by convexity and equality at zero. Apply Jensen at $c=0.07(2.5+35a)$. Since $z(0.175)>0.9597$ and $|z'|\le1/4$, the radial factor is at least
$$
 0.9597^4\big(1+\tfrac23(1-0.9597)\big)(1-0.07\cdot35a/0.9597).
$$
Here the polynomial of $z$ is increasing, and after replacing $z$ by its linear lower bound only its fourth power loses a factor.

The determinant tangent gives $\det F\le(5/16)\exp(\operatorname{tr}(F_0^{-1}Z))\le(5/16)e^{0.8a}$. Also $\sum_i\lambda_i=0.4\mathbf1^\top(h-Z\lambda)\le1.6+0.4\cdot0.886a$. Using the arithmetic mean for their product, the reciprocal product loses at most $0.886a$ relative to its regular value. The reciprocal square root determinant loses at most $0.4a$, and $\delta^5$ loses at most $5\cdot0.443a/0.07$, all by tangents. The sum of the relative losses, including the radial factor, is below $36a$. The verifier checks that the constant in millionths exceeds $v$, proving the claim.

## Multiplicity and summation

At most five caps can cover a point. Otherwise at least seven centers, counting the central site, lie in a ball of squared radius $1.67$, impossible since the mean squared distance to their centroid is at least $12/7$ by the pair distances. The third-order Bonferroni excess is 1 at multiplicity four and 4 at multiplicity five. Thus all four-clique overlaps can be credited, subtracting one for every five-clique overlap. Indeed, at multiplicity five the correction is needed only if all five four-subsets were cliques. Any four-clique has at most 12 extensions to a five-clique by the common-neighbor bound, giving at most $12/5$ times as many five-cliques.

For a nonempty common cap intersection of five vertices of a clique the six sites have minimum enclosing ball of squared radius $q\le1.67$. Its center is in the convex hull of its boundary sites, since otherwise moving slightly toward that convex hull reduces the maximum distance. All site displacements have pairwise negative inner products, so no site can be omitted from this convex combination, by taking the inner product with an omitted displacement. For each center weight $\beta_i$, the weighted mean squared distance from site $i$ to the sites is $2q\ge4(1-\beta_i)$, so $\beta_i\ge0.165$. Also $q\ge5/3$ by the centroid bound. With $F$ now the Gram matrix of five directions, the circumcenter has projections $h$ and $\lambda_i=(F^{-1}h)_i=d_i\beta_i\ge0.33$ for the five neighbors. Since $\lambda_{\min}(F)\ge0.5-4(0.02)=0.42$, we have $\sqrt{\det F}>0.11$. In the slack variables the region lies in $2\lambda^\top s\le 1/300$, by dropping the positive quadratic. The perpendicular fiber has length at most $2\sqrt{1/300}$, so the volume in millionths is bounded by
$$
 \frac{10^6\cdot 2\sqrt{1/300}\,(1/300)^5}{32\cdot120\cdot0.33^5\cdot0.11}<10^{-6}.
$$
Thus we can use $h_*=0.1672\le v-(12/5)10^{-6}$.

Each vertex lies in at most $28\cdot14\cdot13/6<850$ four-cliques and each edge in at most $\binom{14}2=91$. Therefore
$$
 10^6J_x\ge h_* K_4/24-36v(850\mathcal E+91G).
$$
After substituting the clique count, $h_*K/24>490$. Use $E\le7\mathcal E$. The verifier shows that the total coefficients charged against $\mathcal E,G$ are less than 6000 and 700. For each nonedge with $u\ge0.20$, the cost is bounded by $5.44(y_0(u))_++3.13(y_1(u))_++2.54(y_2(u))_+$. Comparing the right endpoints $0.25,0.26,0.30,0.48$ by monotonicity shows this fits in [the assigned charge](PAIRS.md). For an edge that charge is $700g_{ij}$, giving the claim.
