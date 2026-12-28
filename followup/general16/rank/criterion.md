# A weighted bound from the affine dependencies

This strengthens the [obtuse angle test](../obtuse/criterion.md) for the [unrestricted density criterion](../../solo16/universal/criterion.md). Work at minimum separation one in the calculation. Fix a pair at squared distance $d\ge T\ge8/5$ and put $D=d/2-1$. Write $v_i=r_i+s_i-2$ for the excess in squared lengths from a common neighbor to the two endpoints. Keep those with $v_i<e$, where $0<e\le.01$. The weight is $w_i=1-v_i^2/e^2$.

The following new candidate for the reciprocal bound satisfies $A\sum_i w_i\le1$ for every such pair.
\[
                 A=\min\{1/16,16D-.0595\}.
\]
In particular a **weighted** count of sixteen is valid already at $d=2.01525$. The unweighted argument for $e=.01$ required $d>2.0202$.

## Affine dependencies with variable costs

Here is a general lemma. Let $u_1,\ldots,u_m$ be vectors in $\mathbb R^p$ with squared norms between $l>0$ and $h$. Suppose that for $i\ne j$
\[
 u_i\cdot u_j\le\min\{\eta,(v_i+v_j)/2-b\},
 \qquad \eta\ge0,\quad b>0.
\]
Then, with $\kappa=1-l/(2h+2(m-1)\eta)$,
\[
                 \kappa\sum_i v_i^2\ \ge\ (m-p-1)b^2.             \tag{1}
\]

To prove it, let $G$ be the Gram matrix and $P$ the orthogonal projector onto the space of affine dependencies, of dimension $k\ge m-p-1$. Assume $k>0$. For a unit vector $x$, writing $|x|$ coordinatewise,
\[
 x^\top Gx \le x^\top Gx+|x|^\top G|x|
        \le 2h+2(m-1)\eta.
\]
The last step uses $(\sum_i|x_i|)^2\le m$ and the nonnegative multipliers of the off-diagonal entries. Since $GP=0$, the same upper bound times $I-P$ dominates $G$ in positive semidefinite order. Comparison of the diagonal gives $P_{ii}\le\kappa$.

For any nonzero vector $c$ of affine dependence, its positive and negative parts $a,a'$ have the same sum $s>0$ and give identical weighted sums of the $u_i$. Thus
\[
  0\le \left|\sum_i a_i u_i\right|^2
   =a^\top G a'\le\frac{s}{2}\sum_i |c_i|v_i-bs^2 .
\]
Equivalently $\sum_i |c_i|v_i\ge b\sum_i|c_i|$. Take $c=PZ$ for a standard Gaussian vector $Z$. Since $\mathbb E|c_i|=\sqrt{2P_{ii}/\pi}$,
\[
  \sqrt{k\sum_i v_i^2}\ \ge\ \sum_i\sqrt{P_{ii}}v_i
   \ \ge\ b\sum_i\sqrt{P_{ii}}\ \ge\ bk/\sqrt{\kappa}.
\]
This proves (1).

## Application in dimension sixteen

If $D\le.0055$, the claim is automatic when $A\le0$. For $A>0$ we have $D>.0037$. The old quadratic candidate
\[
 \frac12-\frac7{15}\frac{1-D+e}{1-e^2/T}
\]
is then greater than $.0285\ge A$. At $D>.0101$ use the [strict obtuse angle argument](../obtuse/criterion.md) to get at most sixteen neighbors. It remains to treat $.0055\le D\le.0101$.

Let $m$ be the number of retained neighbors. Project their displacements from the midpoint perpendicular to the pair, multiplying the projections by $\sqrt2$, and denote the results by $u_i$. Before scaling, the axial coordinate has magnitude at most $e/(2\sqrt d)$. By separation,
\[
  1-D+v_i-\frac{e^2}{2d}\le |u_i|^2\le1-D+v_i,
  \qquad
  u_i\cdot u_j\le(v_i+v_j)/2-D+\frac{e^2}{2d}\quad(i\ne j).
\]
Use $p=15$, $l=.989875$, $h=1.0045$, $\eta=.004525$ and $b=D-.00005$ in (1). Normalized pairwise products are at most $c=\eta/l$. The polynomial $(t+1)(t-c)$ bounds $m$ by $30(1-c)/(1-15c)<33$ by the spherical linear programming bound. Indeed its constant coefficient is $1/15-c>0$, both higher coefficients are positive and each off-diagonal value is nonpositive.

Thus $\kappa\le 1-l/(2h+62\eta)<.57$. For $m\ge16$ we get
\[
  \sum_i w_i\le m-(m-16)X,\qquad X=(D-.00005)^2/.000057 .
\]
In all cases the sum is at most $\max\{16,32-16X\}$. At $D\ge.007625$ we have $X>1$. On $[.0055,.007625]$ the cubic
\[
   F(D)=1-(16D-.0595)(32-16X)
\]
is convex by differentiation. At $.0075$ its value is greater than $.006$ and its derivative is between $-10$ and zero. The tangent line is therefore strictly positive on this interval, proving the claim.

## Additional slopes at fixed counts

For the other integer transitions, include the candidates
\[
  \min\{1/n,\ 1/(n+1)+q(D-1/(n+1))-(n+1)q^2e^2/4\}
\]
for $(n,q)=(3,3),(4,4),(4,8),(4,15),(15,3/4),(15,2),(15,3)$. For $D\le.0101$ all but the $3/4$ case give negative values. In that case the expression without the cap is at most $1/64+3D/4$, smaller than the old quadratic candidate at $.0101$ and hence for all smaller $D$ by comparison of slopes.

Otherwise $m\le16$. When $m>n$, the [earlier estimate at count $m$](../obtuse/criterion.md) gives
\[
  1/\sum_i w_i\ \ge\ qD+(1-q)/m-mq^2e^2/4.
\]
The right side increases for $m\le16$ by $4(q-1)\ge256q^2/10000$ when $q\ge2$ in the list. When $q=3/4$ the only possible $m$ is sixteen. This verifies all the additional candidates. The maximum over candidates is valid because they depend only on $d$ and the same taper multiplies each.

[Constants checked with fractions](check.py) · [Search modifications](rank.patch)
