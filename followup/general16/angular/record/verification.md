# Verifying the angular certificates

[Statement and replay](README.md) · [Second reader](independent.py) · [Second subdivision algorithm](cover.cpp) · [Driver](cover.sh)

These checks concern the 6999, 7026, 7032, 7034, 7037, 7044, 7057, 7091 and 7099 upper bounds for the kissing number. All use the same domain and degree $d=36$. The two verifier implementations use many of the same mathematical ideas. All work here is internal to the project. Outside review is welcome.

## What must be verified

For 6999, mode 2 uses the same sharp positive allowance and appends the [additional directions](../tilt/README.md) to the input. For 7026, 7032, 7034, 7037, 7044 and 7057 the [exact positive allowance](rank.md) applies on both meshes, enabled by rank mode 1. The earlier witnesses use mode 0. The statement and the first implementation are described in the [guide](README.md). In addition to that implementation the script below uses the new reader without importing the upstream library and performs a separate check on the whole domain. Set the environment variable SANITIZE to 1 to request the compiler's undefined behavior checks.

~~~sh
bash cover.sh 6999 8
~~~

First check every Gram matrix and reconstruct the two polynomial parts in the monomial basis. For explicit formulas write $(a)_j=a(a+1)\cdots(a+j-1)$. The coefficient of $X^{k-2i}$ in $P_k^{(n)}(X)$ is
$$
 \frac{(-1)^i k! \prod_{j=0}^{k-i-1}(n-2+2j)}
 {2^i i! (k-2i)! (n-2)_k}.
$$
Multiply this by the matching power of $t-uv$, the $i$th power of $(1-u^2)(1-v^2)$ and the stored bivariate form. The reader does the convolutions before cyclically symmetrizing. The edge part uses a separate product of each diagonal form with $(1-u^2)^k$. Each edge contributes one third of $B+(D+B(1))/m$ and absorbs one third of the strict offset $2^{-30}$.

Map each coordinate from $[0,1]$ to $[-1,1/2]$. In degree $d$, the coefficient of index $j$ for the monomial $x^r$ on $[0,1]$ is $\binom jr/\binom dr$. Use degree $2d$ on the univariate edges. All coefficients are rational. Multiply by $2^{42}$ and round each upwards to an integer. A Bernstein polynomial with larger coefficients is an upper bound since the basis functions are nonnegative. The prices in the input are already integers in these units.

## How the subdivision works

Split cyclically, using midpoint de Casteljau subdivision with each new average rounded upwards. Rotate the first coordinate to the last. The first nine splits create parallel jobs. The check is a conjunction over all jobs. The code only skips a box for ordering if its closed intervals cannot contain a point in the ordered region in the **original** coordinates. This is sufficient since the entire tested function is symmetric. Discard boxes on which endpoint estimates already force the Gram determinant to be negative.

For the full-degree test, reduce each univariate edge of degree $2d$ to a degree-$d$ upper bound by Kravatskiy's convexity estimate. For Bernstein coefficients $r_j$, let $D$ be the maximum of zero and all $2r_j-r_{j-1}-r_{j+1}$. The sequence $r_j+D j^2/2$ is convex. Hence
$$
 r_{i+j}\le(r_{2i}+r_{2j})/2+D(i-j)^2/2.
$$
Average over two independent binomial indices of parameters $d,x$. This gives the coefficients $r_{2i}+Di(d-i)/(d-1)$, rounded up.

A different reduction is optional on smaller boxes. Propose a polynomial of degree seven by matching differences through order three at each end, using integer arithmetic. **The validity of the check does not require the proposal to be accurate.** For any proposal $z_0,\ldots,z_7$ the coefficients after elevation to degree $d$ are
$$
 v_i=\sum_{j=0}^7 z_j \binom ij\binom{d-i}{7-j}/\binom d7.
$$
Compute the largest positive deficit from the input coefficients by this formula and add its ceiling to every proposed coefficient. This gives a certified upper bound. Do so successively along all three tensor axes and on each univariate edge. Use a reduced subtree only if it passes. If it fails, resume with the original coefficients. Setting KEEP_DEGREE disables this acceleration.

## Bounding a price on a box

For a fixed edge, write $t$ for its variable and $s$ for a signed sum of the other two. Each price is an affine hat times a budget minus a multiple of a convex hinge, with the multiplication by the hat applying to both terms. The budget is constant, affine, a minimum of two affine functions, or a positive part of an affine function. A minimum is bounded above by either affine choice. Use a chord where the budget is convex. For a lower bound on a hinge choose zero or its linear branch. For the squared positive part, $(s_+)^2\ge 2ps-p^2$ for every $p\ge0$. The midpoint only guides these choices. Neither correctness nor strictness assumes that the choice gives the best bound.

Split the $t$ interval at all breakpoints of the hat. On each resulting piece, the upper bound has degrees at most two and one in $t,s$. For the product of two affine functions in $t$ the middle ordinate is the average of the two products with the arguments at opposite endpoints. Choose tentative slopes for an affine bound on the full rectangle, subtract them and use the largest remaining ordinate as the intercept. Include the two outer endpoints as well as both ends of each nonzero piece. On any zero piece the residual is affine. The signed sum $s$ varies between its extrema and its normalized coordinate is a convex combination of the other normalized coordinates or their complements. This distributes the resulting affine function among the three axes. All rounding for these upper bounds is outwards.

If the resulting polynomial has only nonpositive coefficients, accept the box. A second test helps at changes of slope. Make another valid upper polynomial by reversing the choice of hinge support on every uncertain term. Write $a_i,b_i$ for the corresponding pair of upper coefficients. Seek a common ratio $r\in[0,\infty]$ with
$$
 (a_i+r b_i)/(1+r)\le 0
$$
for every $i$, with the limiting interpretation at infinity. Intersect the intervals by integer cross products. A successful test proves the desired inequality by convex combination. Using a different ratio on each ordinate would not suffice.

The [optional change](combine.py) in the upstream verifier uses the same principle. Put $S=2^{24}$. For a pair of upper ordinates $u,w$ at the same index, require $q u+(S-q)w\le0$ with one integer $q$ between 0 and $S$ for the whole box. If both are nonpositive the row contributes no restriction. If both are positive the test fails. For $u>0$ impose $q\le\lfloor S(-w)/(u-w)\rfloor$. For $w>0$ impose $q\ge\lceil Sw/(w-u)\rceil$. At every division the check restricts both magnitudes to less than $2^{96}$, so the products and rounding corrections fit in signed 128-bit arithmetic. A failed test only causes more subdivision. The flag changes a temporary copy. No validity depends on detecting all changes of slope.

## Gram constraint

Write $G=1+2uvw-u^2-v^2-w^2$. If needed, add a nonnegative multiple of an upper polynomial for $G$ to the tested polynomial. On the feasible part of the box this only raises the value. In degree $d$ the ordinates of the identity on the interval with endpoints $a,b$ are $((d-j)a+jb)/d$, and those of the square are
$$
 \frac{(d-j)(d-j-1)a^2 + 2j(d-j)ab+j(j-1)b^2}{d(d-1)} .
$$
Use the product of the linear ordinates for the mixed term. Compute all ordinates after a common positive scaling and round upwards. Each positive coefficient of the tested polynomial must correspond to a negative Gram ordinate. Try the largest required ratio of those positive coefficients to the negated Gram ordinates. Verify all positive Gram ordinates against that single multiplier by cross multiplication. A conservative clamp of very negative test coefficients can only increase them.

A box passing none of the tests is subdivided. A surviving terminal box means failure. Diagnostic runs that report coarse surviving cells cannot accept a certificate.

## Arithmetic checks

For these four files the largest initial absolute polynomial ordinate is below $2^{114}$, checked explicitly. Coordinates use units of $2^{-29}$. Subdivision is always at an exact midpoint, including at the finest permitted depth. For a price the hinge or budget in real units before multiplying by its price has magnitude below $2^{23}$, using at most 9998 other points and slopes through 256. The intermediate rounding uses 34 fractional bits, leaving room for the integer price at most $2^{40}$ and a hat numerator at most $2^{29}$ in signed 128-bit arithmetic. Subsequent slope calculations involve an additional interval width only after rescaling. The data are checked against the product bound $(N-2)p\le2^{53}$ as well.

For degree seven reduction a line is considered only with entries of size below $2^{71}$. The proposal has size below $2^{88}$ by the displayed difference construction even for source degree 104. Elevation has total integer weight $\binom d7<2^{36}$ through degree 104. The magnitude test is repeated before each axis. The switch to 64-bit subdivision requires size below $2^{61}$ and only midpoint averages are then performed in this smaller type. Adjustments to test signs still use 128 bits. The two-polynomial test requires each coefficient used in a ratio to have magnitude below $2^{62}$. The Gram test uses ordinates scaled by $(d-1)(d\,2^{29})^3/2^{54}$, of magnitude below $2^{60}$ even at $d=52$, with test coefficients for its ratios of magnitude at most $2^{64}$. All these products fit.
