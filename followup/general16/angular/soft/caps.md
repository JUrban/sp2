# Common neighbors at mixed radii, with no change of ramp

[Inversion](inversion.md) · [Weighted sum](weighted.md) · [Exact constants](caps.py) · [Log](caps.log)

**Proposition.** The 159 common-neighbor inequalities of the [contact problem](../record/kr/upper_bounds/common.py) hold unchanged for the inverted points in any star of squared radii $4\le s\le4.055$, with their actual products. Of the 159 upper bounds, 60 decrease. All have a valid bound at most 304, even those previously given the trivial ceiling 6998. On the contact sphere 76 decrease.

Fix a pair $x,y$ of inverted points, $t=x\cdot y\in[(i-1)/64,b]$ where $b=(i+1)/64$, $-30\le i\le22$. For any other inverted point $z$ put $u=x\cdot z$, $v=y\cdot z$ and $s_z=u+v$. The charge is
$$
 J_z=(1+e(s_z-1))_+,\qquad e\in\{16,64,256\}.
$$
We bound the **number** of positive charges, hence their sum since $u,v\le1/2$. Take $q_*\in[2/3,1]$ a lower bound for all squared norms of inverted points. Write
$$
 c=1-1/e,\quad P=c^2/(2+2b),\quad D=(1-c)^2/(2-2b),\quad
 M=1/2-P+D,\qquad L=q_*-P-D.
$$
The obtuse case $M<0$ has the bound $\min(15,\lfloor1-(1-P)/M\rfloor)$ by [the earlier proof](inversion.md).

**Projection lemma.** Suppose $M\ge0$, $L>0$, $Q=M/L\le3/10$. The positive contributors, projected away from $x,y$ and normalized, have products at most $Q$, with the case of at most one contributor automatic.

Take the product columns $h=(u,v)^\top,h'$ of two positive contributors $z,z'$ and let $B$ be the Gram matrix of $x,y$. Put $A=h^\top B^{-1}h'$, $l=|z|^2-h^\top B^{-1}h$, and similarly $l'$. The columns have entries in $[7/16,1/2]$. As in the [inversion argument](inversion.md), $B$ is positive definite, $B^{-1}h$ and $B^{-1}h'$ have positive entries, and the ratios of corresponding entries in either order are at most $8/5$. These facts persist as the two diagonal entries of $B$ increase to one.

If $A\le1/2$, comparison of $h,h'$ gives $h^\top B^{-1}h\le(8/7)A\le4/7$. Thus both $l,l'\ge2/21$. In particular zero residuals are impossible for two contributors, since a zero residual implies $A=z\cdot z'\le1/2$. If $A>1/2$ the residual product is negative. Otherwise raise the diagonals. Then $A$ decreases and
$$
               1/2-A-Q\sqrt{ll'}
$$
increases. Indeed its derivative in the $j$th diagonal entry divided by $\sqrt{ll'}$ is
$\alpha\beta-Q(\alpha^2+\beta^2)/2$ for $\alpha=(B^{-1}h)_j/\sqrt l$, $\beta=(B^{-1}h')_j/\sqrt{l'}$. Their ratio lies in $[1/6,6]$, and $2/(6+1/6)>3/10$.

Now the anchor diagonals are one. Set $a=1/(2+2t)$ and
$$
 \lambda=a s_z^2-P,\qquad \lambda'=a s_{z'}^2-P,\qquad
 \eta=a s_z s_{z'}-P .
$$
All three are nonnegative. The projection formula in the sum and difference directions and $|u-v|\le1-c$ give
$$
 A\ge P+\eta-D,\qquad l\ge L-\lambda,\qquad l'\ge L-\lambda'.
$$
The losses in these three estimates are linked. Indeed
$\lambda+\lambda'=2\eta+a(s_z-s_{z'})^2\le3\eta$,
since $(s_z-s_{z'})^2\le s_zs_{z'}-c^2$ by $c\le s_z,s_{z'}\le1$ and $1-c<c$. Hence
$$
 1/2-A\le M-\eta\le Q(L-3\eta)
       \le Q(L-\lambda-\lambda')\le Q\sqrt{ll'} .
$$
For the last inequality, if $L-\lambda-\lambda'$ is positive then it is at most both residual squared norms. This proves the lemma.

**Computing the count.** Test the following polynomials, with the second used only for $Q>1/8$.
$$
 (X-Q)(X+p)^2,\quad p=\frac{1+Q}{1+14Q},
 \qquad
 (X-Q)(X+r)^2(X+1),\quad r=\frac1{16Q}.
$$
Both are nonpositive on $[-1,Q]$. Keep only those with nonnegative expansion in normalized dimension-fourteen zonal polynomials and positive constant coefficient. Sum over ordered pairs of projected directions including the diagonal to bound the number of contributors by the floor of the value at one divided by the constant coefficient. The standard library check below uses the three-term recurrence and compares each bound with the original integer. In the widest case $q_*=800/811$ it uses 79 obtuse, 56 cubic and 24 quartic bounds.

~~~sh
python3 -ISB caps.py | diff -u caps.log -
~~~

This estimate concerns the geometry of the charges. A weighted kissing bound still requires positive kernels and a sign test on triples.
