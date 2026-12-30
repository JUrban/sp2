# Repeated projection with nonconstant weights

[Input](polynomials.py) · [First proof](proof.py) · [Independent check](audit.py) · [Angular cap](../cap.md)

## Result

Let $11\le d\le16$, $s=1/(18-d)$ and $c=s+(1-s)2/25$.
Consider a nonempty finite list of unit vectors in $\mathbb R^d$
with weights $0<w_i\le1$. Assume that distinct indices have product
$$
 t_{ij}\le s+(c-s)(1-(w_i+w_j)/2).
$$
Write $M=\sum_i w_i$ and $r=\sum_i w_i(1-w_i)/M$.

**Theorem.** In each dimension
$$
 M\le H-(H-T)r .
$$

| $d$ | $s$ | $H$ | $T$ |
|---:|:---:|---:|---:|
| 11 | $1/7$ | $858/19$ | 34 |
| 12 | $1/6$ | $125/2$ | 41 |
| 13 | $1/5$ | 104 | 94 |
| 14 | $1/4$ | 210 | 208 |
| 15 | $1/3$ | 576 | 570 |
| 16 | $1/2$ | 8313.780841 | 6000 |

In a 16-dimensional unit ball packing fix one center and take any
subset of its neighbors through squared distance 4.32. At squared
distance $4+x$ take weight $(1-x/.32)_+$ and omit zeros. The unit
directions satisfy the assumption by the [angular product bound](../cap.md).
This gives the last row, including its penalty for fractional weights.
Fixing a direction in this list, the **total weight of the others
within sixty degrees of it is strictly below 576**. Use $r$ from
this new list for the deduction $6r$. The proof is below. For comparison,
the earlier [full-annulus bound](../../../angular/soft/whole/README.md)
is slightly larger but applies to much more slowly decreasing weights.

## Proof

Use the normalized zonal polynomials $Z_j^{(d)}$ as in
[the degree paper](../../degrees.pdf). Let $f$ be a polynomial with
nonnegative zonal coefficients, constant coefficient one,
$f(1)\le H$, $f\le0$ on $[-1,s]$, and $f$ convex on $[s,c]$. Put
$$
 A=2f((s+c)/2),\qquad B=f(c)-A.
$$
Our choices have $A,B\ge0$. With $a_i=1-w_i$, separate convexity
of $[f(s+(c-s)(a_i+a_j)/2)]_+$ on the square gives by interpolation
at its four corners
$$
 f(t_{ij})\le (A/2)(a_i+a_j)+B a_i a_j .
$$
Only the pairs with $t_{ij}>s$ need to be counted on the right, since
$f\le0$ elsewhere and the positive part of $f$ is nondecreasing on
$[s,c]$. Thus harmonic addition gives
$$
 M^2\le H\sum_i w_i^2+
 \sum_i w_i a_i\sum_{j\ne i,\ t_{ij}>s} w_j(A+B a_j).
$$
The desired conclusion follows if each inner sum is at most $T$.
At $d=11$ first bound this sum by $(A+B)M$ to get
$M\le H(1-r)+(A+B)Mr$. We have $A+B<1$, hence $M\le H$, and
indeed $(A+B)H<34$.

For larger $d$ project the neighbors with product at least $s$ with
a fixed vertex perpendicular to that vertex and renormalize.
Take any subset, in particular the strict neighbors. For two products
$u,v$ with the vertex and a product $t$ between the neighbors, the new
product
$$
 \frac{t-uv}{\sqrt{1-u^2}\sqrt{1-v^2}}\le\frac{t-s^2}{1-s^2}
$$
by $tu-v\le c^2-s<0$ and the analogous derivative in $v$.
The bound at $t=s$ is $s'=s/(1+s)=1/(19-d)$ and the slack in
the product bound is divided by $1-s^2$, just as $1-s$ changes
to $1-s'$. This gives the same hypotheses in dimension $d-1$.

Write $m,z$ for $M,r$ of this projected list when nonempty.
Induction gives $m\le H_{d-1}(1-z)+T_{d-1}z$. In dimension 14 or 15
we also have $m\le n_{d-1}(1-z)$ with $n_{14}=352$, $n_{15}=1154$.
This is Cauchy applied to the weights, using the ordinary size bound
at product $c_{d-1}$ given below. The inner sum is $m(A+Bz)$.
Multiply the smaller available upper bound on $m$ by $A+Bz$.
In all cases this is less than $T_d$ for $0\le z\le1$ by direct
quadratic checks. This proves the theorem.
## Polynomials and checks

Use the following polynomials divided by their constant zonal
coefficients.

* For $11\le d\le13$ take $(t-s)(t+b)^2$, $b=(1+s)/(1+ds)$.
* For $d=14$ take $(t+1)(t-1/4)(t+1/4)^2$.
* For $d=15$ take $(3t-1)(119t^2+68t+5)^2$.
* For $d=16$ use the fourteen integers in the tuple ROOT in
  [the input file](polynomials.py) against $Z_0^{(16)},\ldots,Z_{13}^{(16)}$.

At $d=15$ equality at 576 would require unit weights. The cited
[edge calculation](../../../angular/soft/wedge/README.md) applies.
All distinct products would be roots of the polynomial, and the first
and second harmonic sums vanish by positivity of the coefficients.
Summing $119t^2+68t+5$ against the products with one point, omitting
that point, the number of partners with product $1/3$ would have to be
$$
 \frac{576(119/15+5)-192}{119/9+68/3+5}=\frac{20412}{115},
$$
which is impossible.

For the two support bounds use $g$ given below, with the dimension's
own $c$. The coefficients are zonally nonnegative, the constant term
is positive and $g$ is nonpositive on $[-1,c]$. Thus the number of
points is at most $g(1)/g_0<n_d$ by adding over all pairs.
$$
 g_{14}=(t-c)(t+.561)^2(t+.141)^2,\quad
 g_{15}=(t+1)(t-c)(t+.409)^2(t+.013)^2 .
$$

[First output](proof.log) · [Second output](audit.log)

~~~sh
set -eo pipefail
python -B proof.py | diff -u proof.log -
python -ISB audit.py | diff -u audit.log -
~~~

The first uses SymPy and python-flint, the zonal recurrence, Sturm
counts for the top polynomial, coefficient positivity above $s$, and
the vertex and endpoint tests for quadratics. The second uses only
the standard library, the explicit zonal coefficients, interpolation
and Bernstein subdivision. The sign on $[-1,s]$ below dimension 16
and the sign for the two support bounds follow by factorization.
## How the top polynomial was found

[Optional numerical script](search.py) · [Output](search.log)

Choose degrees 1 through 9 and degrees 12 and 13 as active. Solve
the eleven moment equations for a unit mass at 1, an atom at
$1/2$ and five movable atoms in the open interval. Prescribe simple
vanishing at $1/2$ and double vanishing at the five movable atoms.
This gives a linear system for the eleven nonconstant coefficients.
The script uses mpmath to solve these systems, rounds in units of
$10^{-14}$, decreases the constant by $10^{-12}$ and compares with
the rational input. Neither the support hypothesis for this search
nor the numerical solution is used in the proof.
