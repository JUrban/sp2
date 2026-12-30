# Averaging over the first annulus

In a finite packing $P\subset\mathbb R^{16}$ with separation at least two and at least one site, put $x_{ab}=(|a-b|^2-4)/2$. For $x\in[0,1]$ set
$$
 R(x)=(1+x/2)^5,\quad \phi(x)=(1-x)/R(x),\qquad
 w(x)=\phi(x)\frac{(1-x/2)(1-x^2/3)}{1+x/20+17x^2/50}.
$$
Set $w,\phi$ to zero outside this interval. Write $T_a=\sum_{b\ne a}w(x_{ab})$. Then
$$
 \frac1{|P|}\sum_a T_a<8049.
$$
This holds for arbitrary mixtures of radii. By [the kernel comparison](../whole/proof.md) it also holds with the positive part of $G_c$ through squared distance six, for every $c\ge24576/5$. For an infinite packing in growing balls, count only the centers in each ball but include all their neighbors. The same strict inequality holds with an additive boundary error $O(r^{15})$ on the unnormalized sum, uniformly in the position of a ball of radius $r\ge1$. This follows by separation in a boundary layer of fixed width. For periodic packings average over a period, using repetitions to remove boundary terms. Control of the signed tail of $G_c$ would still be needed to apply this directly to density.

## Proof with a stronger conclusion

Take $\lambda=8315$. Use the [data file](data.txt) with all entries divided by its first line. Read a vector $l$ of length four, coefficients $p_6,p_9$ of $p(x)=p_6(1-x)^6+p_9(1-x)^9$, and fourteen symmetric order-four matrices $M_k$ by upper triangles in row order, starting at $k=0$. Define $V$ to be the vector of the four normalized Bernstein polynomials of degree three and $L(x)=l^\top V(x)$. Write
$$
 B=(1+x/2)(1+y/2),\quad t=(2+x+y-z)/4,\qquad
 F(x,y,z)=\sum_{k=0}^{13}
   V(x)^\top M_k V(y)B^{k/2}P_k^{(16)}(t/\sqrt B),
$$
using the normalized Gegenbauer polynomials in dimension sixteen. With $A(v)=(1-5v/3)_+^2$, the [exact check](test.py) verifies the following statements.

1. Both prices are positive. Each matrix is positive definite, including the enlargement of $M_0$ with new leading row $(1,l^\top)$ and corresponding column.
2. On $0\le x\le1$,
$$
 2\lambda L(x)-\phi(x)F(x,x,-2)-576p(x)>
 \frac{\lambda^2}{8049}\frac{(1-x/2)(1-x^2/3)}{1+x/20+17x^2/50}.
$$
3. If $0\le x,y\le1$ and $1\le z\le6+2x+2y$ then $F(x,y,z)<0$.
4. On the unit cube,
$$
 \sum_{\mathrm{cyc}} \phi(x)\phi(y)F(x,y,z)
 \le \sum_{\mathrm{cyc}} \phi(x)p(x)A(y+z).
$$

For a fixed $a$, sum over ordered pairs $b,c$ of its neighbors through squared distance six, allowing $b=c$. Put $x=x_{ab},y=x_{ac},z=x_{bc}$. Then $t=(b-a)\cdot(c-a)/4$ and $z\le6+2x+2y$ by the triangle inequality and $(u+v)^2\le2u^2+2v^2$. The addition formula, tensor product and Schur complement give
$$
 U_a^2\le\sum_{b,c}\phi(x)\phi(y)F(x,y,z),\qquad
 U_a=\sum_b\phi(x_{ab})L(x_{ab}).
$$
Sum over $a$. Keep the diagonal $b=c$ apart. Discard triples with $z>1$ by the third test. For each unordered triangle of three distinct sites with all labels at most one, the six orders contribute twice the cyclic sum. By the fourth test, the off-diagonal total is at most
$$
 \sum_{a,b}\phi(x_{ab})p(x_{ab})\sum_{c\ne a,b}A(x_{ac}+x_{bc})
 \le576\sum_{a,b}\phi(x_{ab})p(x_{ab})
$$
by the [common-neighbor estimate](../wedge/README.md), summing over ordered distinct sites. The diagonal is $\sum_{a,b}\phi(x_{ab})^2 F(x_{ab},x_{ab},-2)$ over the contributing pairs. Subtract the total from $2\lambda\sum_a U_a$ and apply the second test to find
$$
 \frac1{|P|}\sum_a\left[T_a+\frac{8049}{\lambda^2}(U_a-\lambda)^2\right]\le8049 .
$$
It is strict if any two distinct sites have squared distance less than six, which also gives the claimed strict conclusion for $T$ in all cases. For the strict periodic statement one can use this proof directly by grouping ordered triples modulo the periods. This retains a positive diagonal margin whenever there is a contributing pair.

## Checking the certificate

Keep [whole](../whole/README.md) beside the present directory. Use Python with NumPy and python-flint. Run `python -B test.py | diff -u test.log -` under a shell with pipeline error checking. The test uses [the first Bernstein routine](../whole/check.py) and the polynomial recurrence in [its description](../whole/proof.md). Use units of $2^{-29}$. On the diagonal multiply through by $R(x)(1+x/20+17x^2/50)$, and for the third test interpolate $z$ affinely between its limits.

For the cyclic test multiply through by $R(x)R(y)R(z)$, using three summands on each side. The signed difference has summands
$$
 (1-x)(1-y)R(z) F(x,y,z),\qquad
 -(1-x)R(y)R(z)p(x)A(y+z).
$$
On the right use the full square polynomial only when $5(y+z)\le3$ on the whole current box, omitting the nonpositive term otherwise. Carry the corresponding polynomial coefficients along to the child boxes where needed. Elevate to degree 18 in every coordinate by adding the monomial $(xyz)^{18}$ before conversion and subtracting one from just the far corner coefficient after conversion. All six initial tensors have ordinates below $2^{57}$ in absolute value. Bisections use upward rounding and never increase the maximum absolute value. At most six terms are summed, so the sum and twice the sum plus one fit signed 64-bit arithmetic. The cover uses exact dyadic endpoints and checks a nonpositive sign in the cyclic test, strict negativity on the first two polynomial tests. [Log](test.log).
