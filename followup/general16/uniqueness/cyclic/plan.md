# Can one use sums over all three vertices?

28 December, 20:37 UTC. The [pointwise result](../allradii/README.md) leaves a genuine opening when a function at one vertex may have its sign compensated at the other two. The proposal below uses the reader's suggestion to try a product of the pair data at long range. Numerical evidence now favors a uniform gap here too. There is substantial analytic and numerical verification still to do.

## Desired test and transfer

Use $\nu$ for the measure of neighbors and $\tau$ for that of ordered pairs of neighbors of a site at the origin. Require positivity, all distinct sides at least two, symmetry of $\nu$ under negation and invariance of $\tau$ under swapping the two points and under $(x,y)\mapsto(-x,y-x)$. Require $\delta_0+\nu$ to have positive Fourier transform with atom $\rho>1/16$ at zero, plus
\[
  \int u(x)^2\,d\nu + \int u(x)u(y)\,d\tau - (\int u\,d\nu)^2\ \ge 0
\]
for all simple functions with bounded support. The last condition lets us test any positive semidefinite kernel $K$. With $f$ a normalized Fourier-positive pair function, impose $f(x)+2K(0,x)+K(x,x)\le 0$ after averaging over both orientations of a pair and impose $K(x,y)+K(-x,y-x)+K(-y,x-y)\le0$ on all legal triples. Then $f(0)+K(0,0)\ge\rho$. Finite truncations may extend $K$ by zero outside their range if their truncated sums have the required signs.

To let $K$ be arbitrary, first multiply by $|A\cap(A-x)\cap(A-y)|/|A|$ for large cubes $A$. This is a positive kernel and symmetric under changing vertices. On the diagonal and with one point at zero it gives the same even pair weight, which tends to one. To discretize, round the positions $z,z+(1+h)x,z+(1+h)y$ simultaneously to a fine grid and take differences, with $z$ uniform in a grid cell. This leaves relative differences of length at least two when needed, gives finite-image Gram vectors for fixed $z$ after truncation, and commutes with changing vertices in expectation. Only the continuous pair term has to pass to the limit.

## Proposed measures

Write $S=16\pi^8/8!$. Try $\nu$ uniform on a list of seven radii $a_i$ with masses $m_i$, plus $\rho\,dx$ outside $R=3.2$. For the three sides $a,b,c$ of an ordered triangle prescribe
\[
 d\tau=\frac{C(1-t^2)^{13/2}}{\rho S\,ab\,c^{14}}\,d\nu(a)d\nu(b)d\nu(c),\qquad
 t=(a^2+b^2-c^2)/(2ab).
\]
Here measures on lengths are radial pushforwards, $C=1/B(1/2,15/2)$ and orientations are uniform at the prescribed cosine. Use this only for strict triangle inequalities. The expression is symmetric by the area formula. Multiply by a symmetric correction $1+w_{ijk}\ge0$ only when all three radii are on the list. The correction restores positivity on low harmonics in numerical tests. Pure products fail.

## Checking the continuous variable

On the exterior, the operator in the inequality is the compression of the convolution by $\delta_0+\nu-\rho\,dx$. Its lower bound $\gamma$ comes from the same Fourier calculation as the pointwise result. At each harmonic degree the other two blocks are a matrix on seven sites $H$ and seven columns $C$ supported in $[R,2R]$, viewing the exterior radial functions with respect to ordinary $dr$. For a compactly supported matrix of trial functions $X$ and the exterior block $A$, bound
\[
 C^*A^{-1}C\preceq C^*X+X^*C-X^*AX
       +\gamma^{-1}(C-AX)^*(C-AX).
\]
This reduces verification to a fixed bounded range of radii. For high harmonics a Gegenbauer energy estimate should suffice. For low ones, use quadrature with an operator error estimate from the Bessel representation. The part from frequencies through $T$ has polynomial approximations of controlled degree. Above $T$ the symbol is $O(k^{-7})$ and for fixed degrees each Bessel function is $O(k^{-1/2})$. Combine with interval or exact arithmetic at the quadrature nodes. A proof with a modest positive margin has priority over optimizing constants.
