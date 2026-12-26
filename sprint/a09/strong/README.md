# An average near-neighbor bound from BV3 and cyclic pair inequalities

The [verifier](strong_verifier.py) checks strict upper bounds on occupied volume fraction for arbitrary congruent ball packings. Run from the repository root with a C11 compiler and python-flint. The [log](replay.log) shows the results.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 4 venv/bin/python sprint/a09/strong/strong_verifier.py
~~~

## Geometry of the near-neighbor graph

Normalize the minimum allowed separation to 1. Connect distinct sites at squared distance **less than** \(T=1/(2(1-c))\) where \(1<T\le 11/10\). A neighbor of a site yields a unit vector pointing from that site to the neighbor. For adjacent squared sides \(a,b\) and opposite squared side \(d\), the angle cosine
\[
 x(a,b;d)=\frac{a+b-d}{2\sqrt{ab}}
\]
increases in each adjacent side on this domain. Indeed \(a-b+d\) and \(b-a+d\) are both positive. Thus the cosine is at most \(c\). If the two neighbors are not connected, it is at most \(x(T,T;T)=1/2\).

## A BV3 moment inequality

Fix one site and let \(M\) denote its degree. Write \(x_{ij}\) for the cosine between neighbor directions \(i,j\), with \(x_{ii}=1\). Use normalized Gegenbauer polynomials \(P_k^{n}\) with parameter \((n-2)/2\) and value 1 at 1. Put
\[
 H_k(u,v,t)=((1-u^2)(1-v^2))^{k/2}
 P_k^{n-1}\left(\frac{t-uv}{\sqrt{(1-u^2)(1-v^2)}}\right)
\]
using polynomial continuation. Let \(Y_k(u)\) be the column of **unnormalized** Gegenbauer polynomials of parameter \((n-2)/2+k\) through degree \(D-k\), in ascending order. For the positive semidefinite matrices \(G_k\) define
\[
 F(u,v,t)=\sum_{k=0}^D H_k(u,v,t)Y_k(u)^t G_k Y_k(v).
\]
Then the sum of \(F(x_{ij},x_{i\ell},x_{j\ell})\) over all ordered triples of neighbors, allowing repetitions, is nonnegative. For fixed \(i,k\), the kernel \(H_k\) is positive semidefinite by projecting perpendicular to direction \(i\) and using the Gegenbauer addition theorem. The other factor is a Gram kernel. Their entrywise product is positive semidefinite and has nonnegative entry sum. This is the standard Bachoc–Vallentin three-point construction.

Write \(S(u,v,t)=F(u,v,t)+F(v,t,u)+F(t,u,v)\). Use a positive semidefinite two-by-two matrix \(B=(b_{ij})_{0\le i,j\le1}\) and nonnegative numbers \(a_k\) for \(1\le k\le 2D\). The 3D condition is
\[
 S(u,v,t)+3b_{11}\le 0
\]
for \(-1\le u,v,t\le c\) with \(1+2uvt-u^2-v^2-t^2\ge0\). It applies to triples of distinct neighbors. Their contributions to the sum of \(F\) total at most \(-b_{11}M(M-1)(M-2)\) by cyclic symmetry. The contributions with exactly two equal indices total \(\sum_{i\ne j} S(x_{ij},x_{ij},1)\). The remaining contribution is \(M F(1,1,1)\).

Define
\[
 p(x)=1+2b_{01}+b_{11}+\sum_{k=1}^{2D}a_kP_k^n(x)+S(x,x,1),
 \qquad N=1+b_{00}+\sum_{k=1}^{2D}a_k+F(1,1,1).
\]
Since \(\sum_{i\ne j}P_k^n(x_{ij})\ge-M\), we obtain
\[
 \sum_{i\ne j} p(x_{ij})\ \ge\ M(M-N)+M(1,M-1)B(1,M-1)^t\ \ge\ M(M-N).
\]

## Cancellation and the average bound

We require \(p(x)\le0\) only on \([-1,1/2]\). For larger cosines, the graph contains all three edges. Each such triangle contributes twice the sum of the three evaluations of \(p\) at the angles of the triangle, when we add the left hand side over all sites. The verifier checks a sufficient condition for that sum to be nonpositive, including all triangles with three edges.

Divide the three squared sides by the smallest one. The resulting sides squared are \(1,A,B'\) where \(1\le A,B'\le T\). All three cosines lie in \([1-T/2,c]\). The verifier proves \(p'>0\) and \(p''>4p'\) there, and uses separate convexity of the sum in \(A\) and \(B'\). To see this, fix \(B'\). One cosine is affine in \(A\), and the other two have the form
\[
 x=\frac{A+e}{2\sqrt{Ab}},\qquad |e|\le 1/10,\quad 1\le b\le 11/10.
\]
Here \(x'=(A-e)/(4\sqrt b A^{3/2})\) and \(x''=(3e-A)/(8\sqrt b A^{5/2})\). Consequently
\[
 \frac{-x''}{(x')^2}=\frac{2\sqrt{Ab}(A-3e)}{(A-e)^2}
 \le \frac{2(11/10)(14/10)}{(9/10)^2}<4.
\]
Thus \(p(x(A))\) is convex. The same holds in \(B'\) by symmetry. It suffices to check the four corners, giving just three sums
\[
 3p(1/2),\quad
 p(1-T/2)+2p(\sqrt T/2),\quad
 p(c)+2p(1/(2\sqrt T)).
\]
All are strictly negative. Pairs of neighbors whose connecting edge is missing contribute nonpositively on their own. Summation gives \(\sum M^2\le N\sum M\), hence **average degree at most \(N\)**, by Cauchy–Schwarz. This reasoning applies to every finite window, and to periodic packings using one site per translation orbit as the outer sum. For the periodic case one can first enlarge the period to exceed four times the cutoff in every nonzero lattice direction. Then all graph triangles and their contributions are counted consistently modulo translations.

## Proof checks

The proof reads the dyadic witnesses in [certificates](certificates). The C11 verifier of Kremer and Calistra Labs in the pinned [SpherePackings checkout](../../../external/alexlegeartis_SpherePackings/research/nested_counts_37_20261225/calistra) checks nonnegative \(a_k\), the \(G_k\) by exact rational factorization and the 3D sign by Bernstein subdivision on the full Gram domain. That program also imposes a separate 1D test which is unnecessary for our argument. In the copy sent to the C program the script sets \(b_{00}=2^{58}\), \(b_{01}=-2\). These entries are absent from all three checks used here. The C program's numerical bound for this auxiliary input is discarded. The [Python checker](certificate.py) verifies the original \(B\) exactly and computes the true pair polynomial and \(N\) with rational arithmetic. It proves all interval signs by exact Bernstein coefficients on subintervals and uses Arb balls for the square-root endpoints. The average degree bound is rounded up to a multiple of \(10^{-6}\).

For the radial and angular packing step the script calls the [earlier packing verifier](../replay.py) and [radial checks](../../../bounds/verify.py) with these average degree bounds. Every charge \(D\ge0\) contributes \(D/N\) to the allowance within its shell and costs at most \(D\) per site after averaging. Everything else in the [unrestricted density proof](../README.md) applies unchanged. No numerical optimizer is invoked in replay.


## Shared matrices for nested cutoffs

In the compact witness format, the `caps` list supplies the base matrix data. Each entry of `shells` selects a zero-based index into that list, supplies a smaller or equal upper cosine, multiplies all \(G_k\) and \(B\) by a common strictly positive dyadic scalar, and replaces the whole list \((a_k)\) with new nonnegative dyadics. The 3D condition is homogeneous in \(G_k,B\) and the domain shrinks, so a single check per base proves it for every derived shell. Positivity of the matrices is preserved. The checker recomputes the original formula for \(p,N\) in exact rational arithmetic for every derived shell. For witnesses with no `shells` key, each base supplies one full cap directly. The resulting cutoffs are sorted by squared distance before matching the radial cost array.
