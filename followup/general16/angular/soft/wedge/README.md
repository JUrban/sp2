# Two weighted bounds below 576 on common neighbors

## Update

[The ten-page paper](joint/links.pdf) gives the projection arguments, the averaged application and the instructions for verification. The bound of 533 extends to maximum product .3333335 and allows the two legs to stretch with the base. The [weighted version](joint/discount.md) counts several noncontact configurations at full weight.

The [projection charges](joint/contacts.md) give at most **533 common contacts** for any pair. The [weighted version](joint/split.md) improves the square with width $3/5$ to **strictly below 573** and gives **strictly below 570** with width $2/5$. See the [transfer to an average](../mean/README.md).

## Claim

In a packing in dimension sixteen with separation at least two, fix **any** two distinct sites $p,q$. For each other site $r$ put
$$
 v_r=\frac{|p-r|^2+|q-r|^2-8}{2}.
$$
Then
$$
 \sum_r (1-20v_r/7)_+<576,\qquad
 \sum_r (1-5v_r/3)_+^2<576.
$$
Both estimates recover the strict bound at exact common contacts. The second keeps positive weight all the way up to a sum of squared distances of 9.2. The first is stronger for $0<v_r<6/35$. In particular for any $n\ge576$ other sites the sum of $|p-r|^2+|q-r|^2-8$ over these sites exceeds $7(n-576)/10$. We do not claim a best bound for exact contacts.

## Geometry

Use $H=7/20$ and exponent $p_0=1$, or $H=3/5$ and $p_0=2$. Keep only sites with $v_r<H$ and use the label $x=v_r/H$. The weight is $(1-x)^{p_0}$. For this paragraph divide coordinates by two. Project onto the fifteen-dimensional hyperplane bisecting the fixed segment. If its length is $b\ge1$, the axial offset of a site is at most $v_r/(4b)$ in absolute value by the difference of the squared lengths. Its projected squared radius about the midpoint is at most
$$
 1+v_r/4-b^2/4\le 3/4+v_r/4.
$$
For two projected sites labeled $x,y$ put $s=H(x+y)$. Their squared separation is at least $1-s^2/16\ge0.91$. This is more than either squared radius, as each is at most 0.9. Thus if two or more sites contribute all projections are nonzero and the cosine of their directions increases with either radius for fixed separation. We may assume at least two sites in the proof.

Write $q=(1+Hx/3)(1+Hy/3)$. Let $z$ be that cosine multiplied by $\sqrt q$. By the cosine formula, the radius bounds and the arithmetic-geometric mean inequality,
$$
 -1-s/6\le z\le(1+s/2+s^2/8)/3.
$$
The lower endpoint may extend farther than necessary.

## Proof by a spherical kernel

Let $V$ be the vector of all normalized Bernstein polynomials of degree $d$ on $[0,1]$. Form the kernel
$$
 F(x,y,z)=1+\sum_{k=1}^m
   V(x)^\top M_k V(y)\ q^{k/2}P_k^{(15)}(z/\sqrt q).
$$
Here $P$ denotes the normalized Gegenbauer polynomials in the displayed dimension. Use $(d,m)=(2,7)$ for [the linear weight](linear.txt) and $(4,9)$ for [the square](square.txt). The top integer in the file is a common denominator. Each later line is one symmetric matrix of order $d+1$ in upper-triangular row order.

The exact checks below establish
* every $M_k$ is positive semidefinite,
* $(1-x)^{p_0} F(x,x,1+Hx/3)\le576$ strictly for $x>0$,
* $F(x,y,z)\le0$ on the displayed interval for distinct sites.

Apply the same [weighted summation argument](../whole/proof.md) with weight $(1-x)^{p_0}$. The square of the weighted population is at most 576 times that population, strictly if any positive weight comes from $x>0$.

For equality there would be 576 sites all at $x=0$. On that sphere the polynomial is
$$
 F(0,0,t)=(3t-1)(119t^2+68t+5)^2/128.
$$
It has positive zonal coefficients in degrees zero through five. All off-diagonal products must be roots, and the degree one and two harmonic moments vanish. Indeed the corresponding squared norms of sums in the addition formula must be zero. For any one of the directions, summing $119t^2+68t+5$ against the products with all 576 directions therefore gives $576(119/15+5)$. Subtract the diagonal value 192 and divide by the value at $1/3$. The count of other directions at product $1/3$ would have to be $20412/115$, impossible.

## Exact checks

Use NumPy and python-flint for both runs together. Retain the sibling [whole](../whole/README.md) directory.

~~~sh
set -eo pipefail
python -B edge.py | diff -u edge.log -
python -B second.py | diff -u second.log -
~~~

* [Polynomial check](edge.py) · [Log](edge.log). The zonal recurrence uses 13 in place of 14 in the [first verification](../whole/proof.md) and the bisections use units of $2^{-31}$. Divide the diagonal difference by $x$. For $k>5$ omit an all-zero first row and column before testing the leading principal minors. Substitute linear interpolation between the two displayed bounds on $z$, with parameter $u$.
* [Interpolation check](second.py) · [Log](second.log). This uses the finite Gegenbauer sum for parameter $13/2$ and a separate determinant expansion. Interpolate the diagonal difference before division by $x$, of degree at most $2d+m+p_0$, and the distinct term in degrees $(2m+d,2m+d,m)$. The Lagrange transform is shared with the independent check for the whole annulus. Bisections use integer matrix products with row sums $2^n$ on an axis of degree $n$, rounding up once per split in units of $2^{-34}$. The initial absolute values are below $2^{59}$ and can only decrease in maximum. Switch to arbitrary precision if this maximum times $2^n$ reaches $2^{62}$.
* In the distinct term both procedures retain the face $x=y=0$ throughout subdivision. On a box meeting that face only the line of coefficients at radial indices $(0,0)$ may be exempted from the final sign check. The whole contribution of this line is nonpositive as a function of $u$ by the explicit factorization above, multiplied by two nonnegative Bernstein functions of the radial labels. All other ordinates are checked strictly. No line is altered before splitting. In the second diagonal test the endpoint at zero is treated in the same way.
