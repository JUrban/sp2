# How to check the marked mean-degree certificates

[Statement and formulas](README.md) · [First log](check.log) · [Full-degree log](audit.log)

The input for each test is a single JSON file. The actual checks do
not use any numerical linear algebra or floating-point sign decisions.
The matrices are positive semidefinite by construction. The price
knots include the several changes in the formula for the common-neighbor
bound. The [earlier derivation](../link/bands.md) proves the validity
of that bound. The zero-width case uses the same formulas by setting
$a=c=1/2$ and taking the marked interval to be a point.

## Polynomial input

First verify $D\le0$ by clearing the positive denominators on each
piece. The first check uses the [positive-ray substitution](../link/verify_rate.py)
and bisection. The second uses the Bernstein form and midpoint
subdivision, including the endpoints.

Let $F$ be the projected kernel and use $N$ from the statement. For
each number of marked sides from zero through three fix their positions
in the last coordinates of a triple. Permutation symmetry gives all the
other placements. The sign to check is that of a sum of the following
parts, mapped to the unit cube in the three coordinates. An unmarked
interval is $[-1,a]$ and a marked interval is $[a,c]$. We check both
closures.

* The trivariate tensor is $(N-2)\sum_{\rm cyc}F(x;y,z)$. Its degree
  in each variable is at most 13, because the two basis degrees in a
  projected block of order $j$ are at most $13-j$ and the remaining
  factor is of degree at most $j$ in each variable.
* Three edge polynomials $D(x)-U(x)R(x)$ have degree at most 26.
* Three piecewise rational functions are $(U(x)-\ell)R(x)$, with
  $\ell=N-2$ if both other edges are marked and zero otherwise.

All Bernstein coefficients given to the subdivision programs are
upper bounds in units of $2^{-44}$. This is sufficient because all
basis elements are nonnegative. The input also includes the endpoints
$a,c$ and four binary trees of bounds for the piecewise terms.

[The first reader](build.py) uses python-flint polynomials and the
normalized Gegenbauer recurrence. In particular with $T=x-yz$ and
$H=(1-y^2)(1-z^2)$ it evaluates the projected harmonics from
$P_0=1,P_1=T$ by
$$
 (13+j)P_{j+1}=(13+2j)TP_j-jHP_{j-1}.
$$
[The audit](audit.py) works with integer coefficients, expanding
the given factors against the Chebyshev basis before forming the
products. It uses the explicit coefficient of $t^{j-2i}$ in the
normalized dimension-$n$ zonal polynomial,
$$
 \frac{(-1)^i j!\prod_{r=0}^{j-i-1}(n-2+2r)}
 {2^i i!(j-2i)!\prod_{r=0}^{j-1}(n-2+r)} .
$$
For projected harmonics this multiplies $T^{j-2i}H^i$.
The two implementations also differ in interval substitution.
The audit takes the degree-$d$ Bernstein ordinate of $t^j$ on
$[l,r]$ at position $i$ to be
$\sum_k \binom ik\binom{d-i}{j-k} r^k l^{j-k}/\binom dj$.
The first reader instead first substitutes $t=l+(r-l)s$ and
elevates each $s^j$ with $\binom ij/\binom dj$. Neither verifier
needs the floating-point proposals.

## One-dimensional prices

On a piece write the additional price as $P(t)/Q(t)$ with
$\deg P\le3$, $\deg Q\le2$ and $Q>0$. At each node of a dyadic
subdivision we need an affine upper bound. On the intersection of
that node with any one formula piece take the four cubic Bernstein
coefficients of $P,Q,tQ$ to be $u_i,v_i,w_i$. Check $v_i>0$.
Choose any slope $s$ and take an intercept at least
$\max_i(u_i-sw_i)/v_i$, also taking the maximum over pieces.
The result follows by positivity of the Bernstein basis. The
choice of slope improves efficiency at jumps where a coarse estimate
would otherwise force repeated subdivision of two unrelated coordinates.
Store the ordinates at the endpoints rounded up. Both the left and
right subtrees use exactly half the interval. Below a leaf we still
have an affine upper bound which can itself be bisected.

For the audit, check every node against each intersecting formula
piece using cubic Hermite data. With $A$ the proposed line and
$V=AQ-P$, the four coefficients on $[l,r]$ are $V(l)$,
$V(l)+(r-l)V'(l)/3$, $V(r)-(r-l)V'(r)/3$, and $V(r)$.
These must all be nonnegative. This handles point intervals too.
Thus the audit uses the first path's proposed lines only after
verifying them independently.

## Subdivision

[The first program](boxes.cpp) keeps the trivariate part at degree
$d=13$. It bounds each degree-$2d$ edge on a box by a polynomial of
degree $d$. For ordinates $z_0,\ldots,z_{2d}$ put
$C=\max(0,\max_i(2z_i-z_{i-1}-z_{i+1}))$ over the internal indices.
The degree-$d$ upper ordinates are
$$
 z_{2i}+\frac{C i(d-i)}{d-1}.
$$
Indeed $z_j+Cj^2/2$ is a convex sequence. If $X,Y$ are independent
binomials with parameters $d,t$, apply midpoint convexity at
$2X,2Y$ and take expectations. The correction is
$C\mathbb E[(X-Y)^2]/2=Cd t(1-t)$, with the displayed ordinates.
This upper bound is taken afresh on each box. The first implementation
subdivides by midpoint averages with upward rounding at each stage.

[The second program](full.cpp) raises the entire tensor to degree
26 at the beginning and includes the three edge polynomials directly.
Raising degree $d$ to $2d$ uses the convex weights
$\binom dj\binom d{i-j}/\binom{2d}i$ for old index $j$ and new
index $i$. The full program computes binomial sums for each subdivision
with rounding only once per ordinate. Both programs add the upper
lines at the working degree. Nonpositive ordinates prove the desired
sign. In the logs the first program counts boxes cumulatively across the
four cases and the second starts a fresh count for each case.

We may restrict to ordered arguments within each set of equal flags.
Boxes that exclude this order can be discarded. The remaining
restriction is $\Gamma=1-x^2-y^2-z^2+2xyz\ge0$. Both programs
can add a nonnegative multiple of an upper polynomial for $\Gamma$
and then check the signs of the resulting ordinates. Each negative
Gram ordinate with a positive test ordinate gives a lower bound for
the multiplier. A positive Gram ordinate gives an upper bound or
makes the test fail. The multiplier can be the maximum of zero and
the required lower bounds. The comparisons use integer products.
A failed sign check leads to subdivision or rejection.

The first program uses an interval bound to exclude some empty
boxes, then exact Bernstein ordinates of the determinant at endpoints
rounded down in units $1/U$ with $U=2^{35}$. For a square $x^2$ the
ordinate is a convex combination of endpoint products, so changing
each endpoint by at most $1/U$ changes the ordinate by at most $2/U$.
A product of three coordinates changes by at most $3/U$. Thus adding
$12/U$ covers all endpoint errors. The second program uses $U=2^{34}$
and replaces each negative square by its tangent at the rounded
midpoint of the coordinate interval. The result is multi-affine,
so its ordinates are the evaluations on the corresponding grid.
The same $12/U$ allowance applies before taking tangents. Its vertex
values suffice to discard a box with a negative upper bound everywhere.

For the first program the Gram scale before final rounding is
$(d-1)(dU)^3$ and for the second it is $4(26U)^3$. Both include the
endpoint allowance and round up after dividing by $2^{64}$.
The first program checks its inputs below $2^{92}$ in absolute value.
Its univariate corrections involve at most a factor $4d^2$ and its
midpoint averages stay within the original coefficient bounds. The
second uses the same input limit. Elevation weights have denominator
at most $\binom{26}{13}<2^{24}$. Combined coefficients are below
$2^{95}$ before unrounded binomial sums of order at most 26. The
Gram numerators fit below $2^{125}$ in absolute value. For the
multiplier comparison large negative test ordinates can be replaced
by less negative values and overly large positive ordinates cause
that test to fail. The retained cross products fit in signed 128-bit
integers. Both programs have a hard failure if subdivision does not
complete. To include compiler checks for undefined arithmetic use
the environment variable `SANITIZE=1`.
