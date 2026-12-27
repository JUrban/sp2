# Combining contacts, long partners and errors in rounding

Work in the normalization of angle.tex. The current target is all nonzero squared lengths in $\{4\}\cup(16/3,\infty)$. This is a working note. Numerical estimates below need certified inequalities.

## A dual test

For $4$ or $\ge g$ with $g>16/3$, all multiplicity and balance statements in the proof of the angle theorem hold with $\delta=1/3$. Indeed at $t>0$ the two remaining output lengths in the four-vector identity sum to $8+2t<2g$. At a noninteger $t$ in the middle band $2/3<t<4/3$, 16 representations would give $1+4/t$ an integer strictly between four and seven, using a rational Gram matrix. An even integer is excluded too. A principal 16 by 16 submatrix modulo two has all off-diagonal entries one and diagonal zero, hence is invertible. Thus only five is possible, forcing $t=1$. The density hypothesis $\operatorname{cov}(L)\le16$ allows the rational reduction. If the determinant inequality is tight at an irrational form, vary along the face of contact equalities. Strict concavity of log determinant lowers it on at least one side. Alternatively prove the result for rational forms and use this observation to handle the equality case.

Let $T(t)$ be an off-diagonal target, $D(\ell)$ an explicit correction to the total. Use a radial function $f$ with nonnegative Fourier transform. Write $H(a)=2f(\sqrt a)$ and $c=f(0)-\hat f(0)/16$. Require $H(a)\le0$ on $[8,\infty)$ and $H(a)\le\rho$ on $[g,8]$, where $\rho\ge0$. Use nonnegative coefficients $u_j$ of even normalized Gegenbauer polynomials of positive degree. Let $p$ be any odd polynomial. Set
\[
 V(t)=T(t)+\sum u_j P_j(t/4).
\]
Require the following quantities to be at most $\lambda$.
* For $t=2$, use $V(2)+H(12)/2$.
* For $t=0$, use $V(0)+H(8)/15-\rho/240$.
* For every $0<t<2$ of multiplicity $m$ use
\[
 V(t)+\tfrac12 H(8+2t)+\tfrac1{2m}(H(8-2t)-\rho)+(m-1)p(t-1).
\]
For $t=1$ the maximum is at $m=36$. For $t<2/3$ take $m=1$. For the rest test $1$ through $15$.

Then
\[
 D(\ell)+\sum T(t)\le
 D(\ell)+c+(65535-\ell)\rho+
 \ell(H(4)+\sum u_j)+\lambda\ell(\ell-1).
\]
Indeed add the nonnegative Poisson and harmonic slacks and use the exact balance. Charge each class its short line and all the long partners forced by contact pairs. The long partners are distinct, since the endpoints recover the original pair by half-sums. At $t=0$ a class with $k$ lines of squared length eight gives $k(k-1)$ ordered pairs. Each pair of outputs gives a contact pair by the minimum length, so the per-pair contribution is $(kH(8)-\rho)/(k(k-1))$, largest at $k=16$. The zero class has only nonpositive extra contributions.

The initial grid for $g=5.34$ suggests $\ell\ge2151$, weighted harmonic energy $Z<6$, cubic error sum below 220 and sum of distances to integers below 10100. Compare with $Z<33$ in the 5.95 proof. At $\ell$ close to 2160 a useful new target is the joint upper bound for a convex penalty on the rounding errors plus a multiple of $Z$.

## A path improvement

In summing the link polynomial $J$ from angle.tex one can retain the original $\alpha=243/1190$, $\beta=1188/35$ throughout. A negative value of $J$ in the extended central interval corresponds to a nonintegral inner product near one. That nonedge has at most 14 common neighbors. The total cost of such a pair in the path sum is at most $14(1-\min J)$, still below 56.

## A row with a defect

Choose odd nearest-integer rounding, including at ties. A bad row $z$ is one whose values fail additivity on a contact triangle $x+y+w=0$. Let $e(v)$ be the distance of $v\cdot z$ to an integer. The three errors on the triangle sum to one in absolute values. For each of its vertices $x$ every pair $a,x-a$ in the link satisfies $e(a)+e(x-a)\ge e(x)$. Each vertex outside the triangle is in at most two of the three links. Thus the sum of errors in the whole row is at least $\sum d_x e(x)/4$. Since the three weights sum to one and each is at most one half, the weighted degree is bounded below by the least mean full degree of any pair of adjacent vertices.

There is a stronger count. The shared link vertices occur in triples $a,b,c$ with successive differences $x,y,w$ up to orientations. Indeed orient a common neighbor $a$ so $x\cdot a=2$ and $w\cdot a=-2$. Then $b=a-x$ and $c=a+w$ complete the triple. Its members use one pair in each link. The rounded errors at $a,b,c$ have spread at least $1-\max(e(x),e(y),e(w))$, since in taking the three cyclic differences at least one integer correction must be nonzero. Moreover some pair of their absolute errors sums to at least $\max(e(x),e(y),e(w))$. For $0\le r\le1/2$ the contribution of the triple to $\sum(e+(e-r)_+)$ is at least $1-2r$. A disjoint link pair contributes at least the corresponding triangle error. It follows that
\[
 \sum_v(e(v)+(e(v)-r)_+) \ \ge\ (1-2r)\sum_{x\text{ in triangle}}d_x e(x)/2 .
\]
This makes it reasonable to seek an upper bound on the number of bad rows below 290 using a single joint test. For a large putative set of bad rows surviving triangle closure, bound mean full degree using the degree polynomial for $\delta=0$, subtracting the total positive excess at $1<t<4/3$ via another dual test.
