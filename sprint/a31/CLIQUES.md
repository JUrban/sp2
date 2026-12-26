# Four-cap correction at 45 neighbors

Use the notation of [(5)](README.md#accounting). Among the $45$ near neighbors form a graph by taking an edge when $u_{ij}\ge0.46$. Write $\eta_{ij}=(u_{ij}-1/2)_+$ and $g_{ij}=(1/2-u_{ij})_+$. Write $G$ for the sum of $g$ on unordered edges and $E$ for the sum of $\eta$ on unordered pairs. All near pair cosines satisfy
$$
 u_{ij}\le\alpha(d_i,d_j)\le \tfrac12+(e_i+e_j)/4\le0.505 .
$$
For the middle bound multiply by $4d_i d_j$ and use $(d_i-2)(d_j-2)(d_i+d_j+2)\ge0$.

## Degree caps and projected cosines

The maximum degree is at most 17, and any pair has at most nine common neighbors. For the first statement project the neighbors orthogonally to the complement of the anchor and normalize. If their mutual cosine was $u$ and their cosines with the anchor were $r,s\in[0.46,0.505]$, it becomes
$$
 t_1=(u-rs)/\sqrt{(1-r^2)(1-s^2)}\le0.373.
$$
Indeed $t_1$ decreases in $r,s$ since $ru-s<0$ and $su-r<0$. Evaluate at $r=s=0.46,u=0.505$.

For a pair of anchors of cosine $s$, write $\rho,\xi$ for the coordinates of a common neighbor along their unit sum and unit difference directions. Opposite anchors have no common neighbor. Otherwise
$$
 \rho\ge m=0.46\sqrt{2/1.505},\qquad
 |\xi|\le v=0.045/\sqrt{2(1-0.505)} .
$$
For two such neighbors of mutual cosine $u$, the cosine after projecting off both anchors and normalizing is
$$
 t_2=\frac{u-\rho\rho'-\xi\xi'}
 {\sqrt{(1-\rho^2-\xi^2)(1-\rho'^2-\xi'^2)}}\le0.318 .
$$
If the numerator is nonpositive the bound holds. Otherwise replace the numerator by $0.505+v^2-\rho\rho'$. Positivity implies $\rho,\rho'<(0.505+v^2)/m<0.96$, so the denominator may be lowered by replacing both squared difference coordinates by $v^2$. The new quotient decreases in $\rho,\rho'$ because $0.505+v^2<m(1-v^2)$ and $\rho,\rho'\le1$. Evaluating at $m,m$ gives the bound. If a residual projection vanishes, there cannot be another common neighbor, since its cosine with the first would be at least $\sqrt{1-v^2}\,m-v^2>0.505$.

The two size bounds now use the ordinary spherical linear programming argument. [graph.py](graph.py) gives nonnegative Gegenbauer coefficients for two polynomials $f$, in dimensions four and three, with $f\le0$ on $[-1,0.373]$ and $[-1,0.318]$ respectively. For a nonempty projected set of size $N$, one has $cN^2\le\sum_{ij}f(u_{ij})\le Nf(1)$ by positivity of the normalized harmonics. The degree-zero coefficients $c$ give $f(1)/c<18,10$ respectively.

## Three clique comparisons

The lists in **coeffs** in [graph.py](graph.py), in units of $10^{-7}$, are nonnegative Gegenbauer coefficients of three polynomials $f_j$ in dimensions $5-j$, $j=0,1,2$. Write $c_j$ for their degree-zero coefficients and $h_j=f_j(1)$. Put
$$
 y_j(u)=f_j((2(j+1)u-j)/(j+2)),\qquad
 H_j=\sum_{\{i,k\}\ \mathrm{nonedge}}(y_j(u_{ik}))_+ .
$$
The sum is over unordered pairs. The argument in $y_j$ is the projected cosine when the $j$ anchors have mutual cosines $1/2$ and both other vectors have cosines $1/2$ with the anchors. Define
$$
 W(u)=
 \begin{cases}
 (208(y_0(u))_++126(y_1(u))_++144(y_2(u))_+)/15000000,&u<0.46,\\
 0.00225(1/2-u)_+,&u\ge0.46.
 \end{cases}
$$

The checker verifies $f_j\le0$ from $-1$ to the first threshold in each row, $f_j\le1$ from there to the second, and $f_j'$ bounded above by the last column between the first and third thresholds.

| $j$ | first | second | third | derivative |
|---|---:|---:|---:|---:|
|0|0.22|1/2|0.505|11|
|1|−0.04|1/3|0.373|6|
|2|−0.17|1/4|0.318|4|

We use the following upper bounds for distinct $i,k$ adjacent to all $j$ anchors. Start with $\mathbf1_{\rm edge}+\mathbf1_{\rm nonedge}(y_j(u_{ik}))_+$. To bound $f_j$ at the actual projected cosine, add

* $11\eta_{ik}$ for $j=0$,
* $8\eta_{ik}+6(g_{ai}+g_{ak})$ for anchor $a$,
* $6\eta_{ik}+4(g_{ai}+g_{ak}+g_{bi}+g_{bk}+g_{ab}+\eta_{ab})$ for adjacent anchors $a,b$.

For verification, raising $u$ beyond $1/2$ at the ideal projection costs at most $11,8,6$ times the excess by the derivative bounds. If the ideal projected argument is below the first threshold, one only needs the part of any increase above that threshold. This observation also handles ideal arguments below $-1$, where the positive part is merely a nonnegative allowance. For one anchor, $t_1\ge-0.04$ implies $u\ge 0.46^2-0.04>0.17$. The magnitude of $\partial_r t_1$ is at most $0.505/(1-0.505^2)^2<1$, and likewise for $s$. Both derivatives are negative.

For two adjacent anchors, write $M=\left(\begin{smallmatrix}1&s\\s&1\end{smallmatrix}\right)^{-1}$, $s=u_{ab}$. Put $p=(u_{ai},u_{bi})^T$, $p'=(u_{ak},u_{bk})^T$, $z=Mp,z'=Mp'$ and $r^2=1-p^TMp$, with $r'$ defined similarly. Throughout the box $[0.46,0.505]^5$,
$$
 0.25\le z_j,z_j'\le0.395,\qquad
 1\ge r^2,r'^2\ge 1-\frac{1.01^2}{2(1+0.46)}
                         -\frac{0.045^2}{2(1-0.505)}>0.648.
$$
Here $t_2=(u-p^TMp')/(rr')$. Its derivatives are
$$
 \partial_{p_j}t_2=\frac{-z_j'+t_2 z_j r'/r}{rr'},\qquad
 \partial_s t_2=\frac{z_1z'_2+z_2z'_1}{rr'}
      -t_2\left(\frac{z_1z_2}{r^2}+\frac{z'_1z'_2}{r'^2}\right).
$$
On $-0.17\le t_2\le0.318$ the first derivatives and their primed versions lie in $[-1,0]$, the last in $[-1,1]$. Along the segment from ideal to actual parameters, $t_2\le0.318$ throughout by the same coordinate estimate, which only uses the parameter bounds. The stated costs follow by applying these derivative estimates to the projected argument clipped below at the first threshold. For nonedges whose ideal argument is between the first and second thresholds and the actual argument is smaller, one also uses that $f_j$ is increasing there. This is checked by the signs of $y_j'$ on $[0.22,0.46]$ in the pair verifier.

Write $K_j$ for the number of ordered $j$-cliques. Put $z_1=14.17,z_2=5.97$ and $b_j=2c_jz_j-h_j$ for $j=1,2$. We obtain
$$
\begin{aligned}
 K_2&\ge45(45c_0-h_0)-2H_0-22E,\\
 K_3&\ge b_1 K_2-45c_1 z_1^2-18(H_1+8E)-384G,\\
 K_4&\ge b_2 K_3-c_2z_2^2 K_2-144(H_2+6E)-2880G-576E .
\end{aligned}
$$
In each case fix ordered anchors and apply harmonic positivity to the $N$ common neighbors. Their ordered off-diagonal sum is at least $c_j N^2-h_jN$, bounded below for $j>0$ by $b_j N-c_j z_j^2$. Now sum over anchors. In the second line an unordered pair has at most nine choices of anchor and two orders. Each anchored edge occurs in at most $2\cdot 2\cdot16$ positions for the two gap terms. In the last line there are at most $9\cdot8$ ordered common anchors for each ordered pair. For each of the five gap terms, fixing an unordered edge in that position leaves at most $2\cdot9\cdot8$ choices. Only the anchor pair contributes to the last excess term.

The verifier substitutes these inequalities, using $0<b_2<7$ and $0<b_1 b_2-c_2 z_2^2<104$. It gives
$$
 K_4\ge4800-208H_0-126H_1-144H_2-4800 E-5600G.
\tag{6}
$$

## Lower bound on a four-cap intersection

For the four neighbors of a clique let $a=\sum_i e_i+\sum_{i<j}g_{ij}$ within the clique. We show that the common cap volume is at least
$$
 2\cdot10^{-6}(1-32a).
\tag{7}
$$
Assume $a\le1/32$, since otherwise the right side is negative. Write the Gram matrix of their unit directions as $F=F_0+Z$, $F_0=(I+\mathbf1\mathbf1^T)/2$, and the plane heights as $h=\mathbf1+e/2$. Then $\sum_{i<j}|Z_{ij}|\le a$ since $\sum\eta_{ij}\le3\sum e_i/4$. We have $F\succeq(1-2a)F_0$. With $\lambda=F^{-1}h$, the maximum norm of $h-F(0.4\mathbf1)$ is at most $a/2$ by separating positive and negative terms. Since $F_0^{-1}=2I-0.4\mathbf1\mathbf1^T$ has maximum absolute row sum $2.8$, the Neumann series gives
$$
 |\lambda_i-0.4|\le\frac{2.8a}{2(1-2.8a)}<0.05 .
$$
These bounds hold along the whole straight interpolation from $F_0,\mathbf1$ to $F,h$. There the derivative of $h^TF^{-1}h$ with respect to the interpolation parameter is
$\sum_i\lambda_i e_i-2\sum_{i<j}\lambda_i\lambda_j Z_{ij}$.
It lies in $[0,0.45a]$ since $0.35>2(0.45)^2(3/4)$. Thus $\delta=1.69-h^TF^{-1}h$ belongs to $[0.09-0.45a,0.09]$.

Write $D_\lambda=\mathrm{diag}(\lambda)$. As in Li's triple calculation, decompose along the span of the four directions and its orthogonal complement. With nonnegative slacks $s_i$ in the four plane inequalities, the common volume equals
$$
 \frac{2}{\sqrt{\det F}}\int_{s\ge0}
       \big(\delta-2\lambda^Ts-s^TF^{-1}s\big)_+^{1/2}\,ds .
$$
The Gram determinant accounts for the linear change from coordinates in the span to projections. Substitute $s_i=\delta r X_i/(2\lambda_i)$ on $\sum_i X_i=1$, $X_i\ge0$. Put $q=X^TD_\lambda^{-1}F^{-1}D_\lambda^{-1}X$. Using uniform expectation on the simplex, the expression is
$$
 \frac{2\delta^{9/2}}{945\sqrt{\det F}\prod\lambda_i}
 \,\mathbb E\left[\frac{\int_0^\infty r^3(1-r-\delta q r^2/4)_+^{1/2}\,dr}
 {\int_0^1 r^3(1-r)^{1/2}\,dr}\right].
$$
Here the radial Jacobian contributes $r^3$, the simplex has volume $1/6$ in its first three coordinates, and $945=16(3/2)(5/2)(7/2)(9/2)$. With $z(c)=2/(1+\sqrt{1+c})$ and $r=z(c)t$, $c=\delta q$, the radicand becomes $(1-t)(1+(1-z(c))t)$. The ratio is at least $z(c)^4$, a convex decreasing function of $c$.

To bound the expectation, let $Q=D_\lambda^{-1}F^{-1}D_\lambda^{-1}$. The simplex moments give $\mathbb E q=(\mathrm{tr}Q+\mathbf1^TQ\mathbf1)/20$. Replace $F^{-1}$ by its upper bound $F_0^{-1}/(1-2a)$. For the trace use $1.6\sum_i\lambda_i^{-2}$ before the factor $1/(1-2a)$. For the second term with $w_i=\lambda_i^{-1}$ use
$2\sum w_i^2-0.4(\sum w_i)^2=1.6\bar w^2+8\operatorname{Var}(w)$, with variance at most one quarter of the squared range. This gives $\mathbb E q<3.6$ and the expected ratio is at least $z(0.09\cdot3.6)^4>0.929^4$.

Finally $\sqrt{\det F}\le0.57$ by the tangent bound
$\det F\le(5/16)\exp(\mathrm{tr}(F_0^{-1}Z))\le(5/16)/(1-0.8a)$.
Use the arithmetic mean for $\prod\lambda_i$ since
$\sum\lambda_i=0.4\mathbf1^T(h-Z\lambda)\le1.6+0.4(2\cdot0.45)a$.
The verifier checks that the prefactor with the ratio bound and $\delta=0.09$ exceeds $2\cdot10^{-6}$. The power $(\delta/0.09)^{9/2}$ is at least $1-22.5a$ by convexity. This proves (7).

## Returning to the volume

At most five caps can cover a point of the crop. Six caps and the central site would give seven points of mutual distance at least two in a radius-$1.3$ ball, impossible since the mean squared distance to their centroid is at least $12/7>1.69$. At multiplicities four and five the third-order Bonferroni excess is respectively one and four, hence at least $4/5$ times the number of four-subsets. Integrating and retaining just cliques, (7) gives
$$
 J_x\ge K_4/15000000
  -1.6\cdot10^{-6}\,32(204\mathcal E+36G).
$$
Indeed each vertex lies in at most $17\cdot9\cdot8/6=204$ cliques and each edge in at most $\binom92=36$. Apply (6) and the definition of $W$. The $G$ coefficient charged is below $0.00225$ and $E\le(17/4)\mathcal E$ by the degree bound. The last arithmetic checks of [graph.py](graph.py) now give (5).
