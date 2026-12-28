# An overlap inequality in dimension sixteen

**[Bound 0.022442370495276 and verification](verification.md)**

This is a local four-point inequality for arbitrary packings. Use minimum separation one in this proof and put $\epsilon=9/2000$. Unlike the parameter $e$ in the [long-edge criterion](../obtuse/criterion.md), $\epsilon$ applies to every one of five of the six squared distances in a set of four centers.

## Statement

Fix a center at zero. Write $r_i=|x_i|^2$ for the squared lengths to the other centers and $d_{ij}=|x_i-x_j|^2$. Choose any function $h$ with values in $[0,1]$ supported on $1\le r<1+\epsilon$ in the sense that it vanishes outside that interval. Let $K$ interpolate the [table](table.json) linearly. Entry $j$, numbered from zero, gives $10^5K(1+j/1000)$. Set $K(d)=0$ for $d\ge 2.510$. For all $C\in\mathbb R$,
\[
 C^2\sum_i h(r_i) + \sum_{i\ne j} h(r_i)h(r_j)
    \left(K(d_{ij})-(2C-243.05)h(d_{ij})\right)\ \ge\ 0 .
 \tag{1}
\]
The second sum is ordered. The statement only uses information at a single center. Its effective use requires a distribution of opposite distances, since the nonzero values of $K$ can be quite large.

## The projection sum

Let $U_j$ denote the normalized zonal polynomials of dimension fifteen and take
\[
 F=1+18.844U_2+38.306U_3+32.065U_4+152.835U_5 .
\]
Then $F(1)=243.05$. Write $h_i=h(r_i)$ and $h_{ik}=h(d_{ik})$. For every $k$ with $h_k>0$, project the other neighbors $x_i$ with $h_i h_{ik}>0$ perpendicular to $x_k$ and normalize to unit vectors $u_{ik}$. Denote their total weight $\sum_{i\ne k}h_i h_{ik}$ by $M_k$. By positivity of the zonal kernels,
\[
 \sum_{i,j\ne k}h_i h_{ik} h_j h_{jk} F(u_{ik}\cdot u_{jk})
   \ge M_k^2\ge 2C M_k-C^2.
\]
Only terms of nonzero weight need be evaluated. The diagonal on the left costs at most $243.05 M_k$. Multiply by $h_k$, sum over $k$, and interchange the sums. It suffices to show
\[
   \sum_{k\ne i,j}h_k h_{ik} h_{jk} F(u_{ik}\cdot u_{jk})
       \le K(d_{ij}) \qquad (h_i h_j>0,\ i\ne j).
 \tag{2}
\]

## Bounding the angle

Fix $i,j$, write $d=d_{ij}$ and $R=1+\epsilon$. For any contributing $k$ the squared length of the projection of $x_i$ is
\[
 \lambda_i=\frac{r_i+d_{ik}}2-\frac{r_k}4-\frac{(r_i-d_{ik})^2}{4r_k}.
\]
It lies in $[1-r_k/4,R-r_k/4]$ by monotonicity in the first two distances. The difference of the axial components of $x_i,x_j$ has magnitude at most $\epsilon$. In the cosine formula using $\lambda_i,\lambda_j$ and the squared distance between the projections, the cosine increases with either squared radius, since the squared distance exceeds $|\lambda_i-\lambda_j|$. Hence
\[
  1-\frac{2d}{3-\epsilon}\ \le\ u_{ik}\cdot u_{jk}\ \le\
  1-\frac{2(d-\epsilon^2)}{3+4\epsilon}.
\tag{3}
\]

## Counting the projections

Let $a\le d\le a+.001$ for a grid point $a$ and assume $a<2.510$. The following bounds count the $k$ contributing to (2).

* If $D=a/2-1>2\epsilon+4\epsilon^2$, apply the [obtuse projection bound](../obtuse/criterion.md) on the edge from $x_i$ to $x_j$ using $e=2\epsilon$. The origin also contributes, so the count is at most 15. Moreover $m$ contributors including the origin satisfy $m(D-2\epsilon)<1$ by the sum of squared distances about the midpoint. The count excluding the origin is thus at most $\lceil1/(D-2\epsilon)\rceil-2$.

* Otherwise $d<2.020$. Project $x_k$ perpendicular to $\operatorname{span}(x_i,x_j)$. The Gram matrix of $x_i,x_j$ has diagonal entries at least 1 and off-diagonal entry of absolute value at most .5045. Its least eigenvalue exceeds .49, so this projection is to dimension fourteen. For two contributing points $x_k,x_l$, the two products of $x_k-x_l$ with $x_i,x_j$ have magnitude at most $\epsilon$ by polarization. Thus at most $2\epsilon^2/.49$ of the squared distance is lost. Projected squared distances are at least $1-5\epsilon^2$.

  Set $z=1/(4-a)$ if $a\le2$, and $z=a/4$ otherwise. Squared projected radii are at most $R-z$. Indeed, take the convex combination of $0,x_i,x_j$ with weights $1-2w,w,w$, where $w=1/(4-a)$ in the first case and $w=1/2$ in the second. The weighted mean squared distance from $x_k$ to these three points is at most $R$. Subtraction of the variance, at least $2w(1-2w)+aw^2=z$, bounds the squared distance to the combination.

  If there are two or more points their normalized projections have cosines at most
  \[
       c=1-\frac{1-5\epsilon^2}{2(R-z)}.
  \]
  Here the squared radius bound is less than the squared separation bound, so the same monotonicity applies and all projections are nonzero. Use the spherical polynomial $(t-c)(t+b)^2$ in dimension fourteen. The constant coefficient divided by the value at one is
  \[
      A=\frac{2b/14-c(1/14+b^2)}{(1-c)(1+b)^2}.
  \]
  Whenever $A>0$, $2b\ge c$ and $b^2-2bc+3/16\ge0$, all the higher zonal coefficients are nonnegative. Summation over ordered pairs gives the integer bound $\lfloor1/A\rfloor$. It is at least one, so also covers the single point case.

## Exact arithmetic

[The table generator](table.py) maximizes $A$ over a fixed list and checks the signs for the selected value. For each bin it replaces $d$ on the left of (3) by the upper endpoint and on the right by the lower endpoint. It takes the largest of the degree-five Bernstein coefficients of $F$ on that interval as upper bound. For $d\ge2.510$ the same test from $-1$ to the upper bound in (3) at $d=2.510$ gives a nonpositive result. A negative upper bound can be replaced by zero. Multiply by the count bound and round up to a multiple of $10^{-5}$. Each knot takes the larger of the two neighboring answers, so linear interpolation bounds both the interior and ends of every bin. This proves (2) and hence (1).

Run the following from this directory, with Python assertions enabled.

~~~sh
python -B table.py /tmp/diamond.json
cmp table.json /tmp/diamond.json
~~~

## Use with short neighbors

For the [unrestricted criterion](../../solo16/universal/criterion.md) take $h(r)=w(x)f(r)$ on short edges, where $x=(r-1)/(T-1)$ and $0\le f\le1$ vanishes for $r\ge R$. For any $\gamma\ge0$ the additions to the diagonal and pair kernel may be taken to be
\[
   \gamma C^2h(r),\qquad
   2\gamma f(r) f(s) [K(d)-(2C-243.05)h(d)] .
\]
These terms have nonnegative total at each center by (1). The factor two accounts for the unordered pair convention of the criterion.
[Another test](check.py) uses python-flint. Run `python -B check.py`. It builds the zonal polynomials by the explicit Gegenbauer series. It optimizes $b$ as $(1+c)/(1+14c)$, takes the smaller of the two supplied endpoint values and checks the resulting inequalities after the substitution $t=(l+ru)/(1+u)$, $u\ge0$. Every coefficient after multiplication by $(1+u)^5$ has the required sign. Both tests passed on all 1510 bins and the unbounded tail.
