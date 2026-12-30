# Averaging over the first annulus

[Eight-page paper](weights.pdf) · [Source](weights.tex) · [One center](../whole/README.md) · [An edge](../wedge/README.md)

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

## Update with the stronger edge estimate

See the [paper with the new constants](../wedge/joint/links.pdf), especially Section 6.

The [wide edge inequality](../wedge/joint/split.md) now gives 573 in place of 576. Put $\lambda=8269$ and replace 8049 throughout the proof below by **8031**. The unchanged matrices, prices and three-point sign tests still work. Only the second test, the one-variable diagonal, depends on these three constants. Run `python -IB joint.py | diff -u joint.log -` to check the substitution by both [direct expansion](test.py) and [interpolation](second.py), with [log](joint.log). In particular
$$
 \frac1{|P|}\sum_a\left[T_a+\frac{8031}{8269^2}(U_a-8269)^2\right]\le 8031 .
$$
This strengthens the mean bound for all mixtures of radii. It supplies no estimate on the signed tail. This update postdates the PDF.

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
The [second check](second.py) uses the explicit Gegenbauer expansion and equally spaced interpolation from [the independent method](../whole/proof.md). Use degree 22 for the diagonal, degrees $(16,16,13)$ for the third test, and $(18,18,18)$ in the cyclic test. These suffice by the formulas above. Here the subdivisions use integer matrix products with row sum $2^d$ on an axis of degree $d$, rounding up once per split in units $2^{-25}$. For each problem, six times the initial maximum absolute value times $2^d$ (using the largest axis degree) is checked to be below $2^{62}$. The charge terms are kept separate to the leaves and recombined at each box using the rational endpoints. The [comparison](match.py) uses the same precision in both calculations and checks all 17,787 ordinates. [Second log](second.log) · [Comparison](match.log).

## A limitation of this form of proof

Already on the contact sphere every such certificate must cost more than **7842.4245**, even with arbitrarily high degrees. Put $D(t)=F(0,0,2-4t)$ and $a=V(0)^\top M_0 V(0)$. Its Gegenbauer coefficients are nonnegative, with constant term $a\ge L(0)^2$. On $[-1,1/4]$ we have $D\le0$, and $D(1/2)\le p(0)$ by the cyclic test. Use [the ten masses](scale.py) on $[-1,1/4]\cup\{1/2\}$, of which the mass at $1/2$ is 576. As in [the elementary comparison](../whole/proof.md), each nonconstant moment after including unit mass at 1 is nonnegative, with all degrees from 24 on covered by the same absolute majorant. Thus for $B=1+\sum b_i>7842.4245$,
$$
 D(1)+576p(0)\ge D(1)+\sum b_iD(t_i)\ge Ba\ge B L(0)^2 .
$$
The diagonal inequality with proposed bound $N$ would imply
$\lambda^2/N<2\lambda L(0)-B L(0)^2\le\lambda^2/B$, so $N>B$.
This also covers replacing the single price by many prices for nonnegative scores equal to one at a common contact, each budget at least 576. A stronger cap, extra angular conditions or other information could evade the test. The masses do not describe an actual packing.

~~~sh
set -eo pipefail
for f in test second match scale; do
    python -B "$f.py" | diff -u "$f.log" -
done
~~~
## Other budgets

The same argument applies after changing the common-neighbor budget. [Exact calculation](prices.py) · [Log](prices.log). Here each allowed nonnegative price function has a score of one at a common contact, with budget at least the one in its row.

| Minimum budget | Necessary upper bound parameter strictly above |
|---:|---:|
| 573 | 7810.10 |
| 533 | 7375.16 |
| 518 | 7210.04 |
| 280 | 4347.30 |

Thus the [new result at exact contact](../wedge/joint/contacts.md) cannot by itself take the method to 7200, even if a supply of weighted edge inequalities at the same budget were available. The mass at $1/2$ exactly equals the listed budget. The remaining support is below or at $1/4$. The obstruction concerns an angular pair kernel plus the stated charges. More information about triples of directions could exclude these formal distributions.

## Numerical comparison

[Script](sensitivity.py) · [Output](sensitivity.log). Run from here with `python sensitivity.py`, using the full checkout or archive with SciPy and mpmath as in [the first diagnostic](../README.md). The columns give the weight, the second count $U$, the penalty computed with Jensen from just the mean of $U$, the extra diagonal margin retained by the actual matrices, and $8049$ minus the weight, penalty and extra margin. They give necessary tests on the averages. A positive final column means this test alone does not exclude the profile. In the sampled profile for the unrestricted bound, charging the square only lowers the allowance by about 61, leaving 675 units. More than 1600 units still remain on each of the two three-point witnesses. The actual variance of $U$ is unknown. All of these figures are numerical.
