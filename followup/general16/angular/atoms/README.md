# Can angular three-point positivity bound the whole annulus?

[**Limits of three-point bounds on a kissing configuration**](ceilings.pdf) · [LaTeX](ceilings.tex) · [Additional charges and cyclic tests](planes/README.md)

**No at 7258.** One can take a single squared radius, impose all
degrees and consistency for fixed cardinalities and keep the three
proved short taper bounds. At the exact contact sphere the ordinary
tests alone admit **7280** points. The
[6999 proof](../record/README.md) uses additional geometry which
rules out the contact example.

[Integer test](integer.py) · [Output](integer.log) · [Integral test](integral.py) · [Output](integral.log) · [Counts and separators](fig.py) · [Output](fig.log)

## Quantitative statements

Take a packing star in dimension sixteen, all neighbors at squared
distance $R$ from the central site and pairwise squared distances
at least four. Relax their unit directions to the spherical moment
tests below. This is the basic three-point method for the directions,
as in [Bachoc and Vallentin, Sections 3 and 4](https://arxiv.org/pdf/math/0608426),
including the [coupled diagonal test](https://github.com/alexlegeartis/KissingNumbers/blob/de3e44d961d94798916849defe1ae330709b1f6d/upper_bounds/COUPLED.md).
Here the actual sphere packing center is an additional point.
These arrays are **formal** and do not assert existence of any such
configuration.

| Squared radius $R$ | Number $N$ | $H$ | Degree at the shortest chord | Local weighted mean |
|---:|---:|---:|---:|---:|
| [4](contact.json) | 7280 | 7280 | 533.033 | 533.033 |
| [4.01](short.json) | 7400 | 7253.106 | 534.608 | 529.125 |
| [4.015](wide.json) | 7480 | 7258.112 | 536.777 | 528.534 |

The last three columns are rounded. Write $p(R)=(1-(R-4)/2)^4$
and $q(R)$ as in the [response paper](../../response/response.pdf).
Here $H=Np(R)$, and the final two columns give the mean number
of other neighbors at mutual distance two and the mean of
$q(R)\sum_{j\ne i}q(|y_i-y_j|^2)$ respectively. In this expression
$y_i$ denotes a neighbor, and the radial term would be the same for
all $i$. These are local statistics at the stated center. We do
not impose compatibility on changing the center.
In both stretched cases the formal counts
$N(1-(R-4)/h)_+$ are strictly below 7040, 7045 and 7070 for the
[three widths](../../mean280/taper/total/README.md) $1/8,3/20,1/5$
respectively. Both have zero exact contacts with the central site.

## All-degree criterion

Let $t_i$ be the finitely many indicated scalar products, all in
$(-1,1-2/R]$. Give each triple in the file its positive integer
mass and add this mass at each of its six permutations, **including**
multiplicities. Call the resulting symmetric array $z_{ijk}$,
$D_i=\sum_{jk}z_{ijk}$ and $S=\sum_i D_i$. The pair distribution for
distinct labels is $D_i/S$. For three distinct labels use $z_{ijk}/S$
with indices giving the three edge types. This prescribes symmetric
distributions also for samples with replacement by assigning every
collision pattern its usual mass for $N$ labels and identifying
equal labels. The equal-label scalar product is one. All pair
marginals agree, including after conditioning on distinctness.

Each triple of positive mass has positive definite Gram matrix.
Write $P_l^d$ for the degree $l$ zonal polynomial on the unit sphere
in $\mathbb R^d$, normalized to one at one. Both tests verify, for
**every** $l\ge0$,
$$
 S+(N-1)\sum_i D_i P_l^{16}(t_i)>0,
$$
$$
 M_l=\operatorname{diag}(D_i)+(N-2)
 \left[\sum_k z_{ijk} P_l^{15}
 \left(\frac{t_k-t_i t_j}{\sqrt{(1-t_i^2)(1-t_j^2)}}\right)
 \right]_{ij}\succ0 .
$$
The second test is the sum over ordered pairs of neighbors of a
marked direction, projected perpendicular to it, with the marked
direction excluded. One may weight the projected vectors by any
functions of their original scalar products with that direction.
Restricting to the finite support leaves exactly the displayed
matrices, up to scale and multiplication on the left and right.
For positive degrees the marked direction itself has zero projected
features in the usual polynomial form. In degree zero it can be
included too. Indeed $M_0{\bf1}=(N-1)D$ and
$\mathbf1^\top M_0{\bf1}=(N-1)S$, so adjoining the row and column
with entries $D$ and diagonal $S/(N-1)$ preserves semidefiniteness.
This gives the collision terms for the marked direction. The
cardinality and pair count match identically.

These conditions allow arbitrary polynomial degrees, basis changes,
and arbitrary functions on the observed radial types. Permutation
averaging has no effect on expectation. The use of a single radius
is why radial labels in a general annular test add no extra conditions
here. Extra inequalities from cap geometry can have a large effect.

## Checks and infinite tails

From this directory run

~~~sh
for f in contact short wide
do
    python3 -ISB integer.py "$f.json"
done
python3 -B integral.py contact.json short.json wide.json
python3 -ISB fig.py contact.json short.json wide.json
~~~

The middle test requires python-flint. Neither verification needs
the optimizer. The two tail arguments also appear in the earlier
[four-center obstruction](../../edge/barrier/barrier.pdf).

For the first test use
$$
 P_{l+1}^d(x)=xP_l^d(x)+\frac{l}{l+d-2}(xP_l^d(x)-P_{l-1}^d(x)).
$$
At $x=h/\sqrt A$, an integer numerator for $P_l^d$ is obtained with
denominator $c_l A^{l/2}$, where $c_0=c_1=1$ and
$c_{l+1}=(l+d-2)c_l$ for $l\ge1$. The tests use $A=C^2$ in the
first matrix and $A=(C^2-a_i^2)(C^2-a_j^2)$ in the second, where
$t_i=a_i/C$. All terms have $h^2<A$. The script rounds each weighted
summand toward zero to an integer, using the integer square root of
its squared magnitude rounded down. It subtracts one from the
corresponding row diagonal per summand. Positive leading minors
after this subtraction suffice by diagonal dominance of the difference.
For the tail,
$$
 E_l^2=P_l^2+(P_{l-1}-xP_l)^2/(1-x^2)
$$
dominates $P_l^2$ and is nonincreasing by the recurrence. The script
bounds absolute row sums of the terms added to the identity after
normalizing by the square roots of the $D_i$. Each row sum using
$E_{32}$ is strictly below one.

The second check uses instead the integral of
$(x+\mathrm i\sqrt{1-x^2}\,U)^l$ for $U$ a coordinate on the unit
sphere of $\mathbb R^{d-1}$. Its value is $P_l^d(x)$, as follows
also by expanding and checking the recurrence. At odd degrees the
square roots cancel by diagonal congruence. The verifier uses
rational elimination through degree 21. The absolute moment of
order 22 bounds every higher degree as the integrand base has
modulus at most one. All normalized row sums so obtained are
strictly below one.

## Two exact ways to distinguish these models from packings

Use indices starting at zero, $s=t_0=1-2/R$. Condition on a pair
of directions with product $t=t_i$. The formal mean number of other
directions meeting each at product $s$ is $(N-2)z_{i00}/D_i$.
Such directions have a common projection on the span of the pair,
of squared length $b=2s^2/(1+t)$.

* For $i=4$ the mean exceeds 22 in all three files. But $b>s$,
  so subtracting that projection leaves vectors with strictly
  negative pair products in dimension 14. There can be at most
  15. Otherwise a nontrivial affine dependence would give equal
  positive combinations on disjoint supports with negative inner
  product.
* For $i=6$, the mean times $2b-1$ exceeds $7/5$. Even after
  multiplication by $1-15(R-4)/4$ it exceeds $13/10$. This
  violates the [directional theorem](../../mean280/taper/direction.pdf)
  along the positive bisector. All omitted terms are nonnegative.

The checks in [fig.py](fig.py) use rational arithmetic before
display rounding. These examples test how to strengthen a method.
The unrestricted packing problem and the sharp kissing problem
both remain open here.
