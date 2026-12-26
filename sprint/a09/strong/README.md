# An average near-neighbor bound from BV3 and cyclic pair inequalities

The [verifier](strong_verifier.py) checks strict upper bounds on occupied volume fraction for arbitrary congruent ball packings. Run from the repository root with a C11 compiler and python-flint. The [log](replay.log) shows the results.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 4 venv/bin/python -B sprint/a09/strong/strong_verifier.py --table
~~~

| Dimension | Strict upper bound | Earlier a09 upper bound | Relative decrease |
|---:|---:|---:|---:|
| 9 | 0.18762356578111 | 0.19085212172488 | 1.6917% |
| 10 | 0.13895393490596 | 0.14296811131539 | 2.8077% |
| 11 | 0.10378213865248 | 0.10555362154805 | 1.6783% |
| 12 | 0.077002235936812 | 0.078425561850396 | 1.8149% |

The [results with witness hashes](results.csv) use the [earlier a09 endpoints](../results.csv) as the comparison. The four proofs directly check their near-neighbor inputs. In particular the 9D proof does not invoke the published average count of 373. It uses eleven ordinary cutoffs and four weighted cutoffs. The other three proofs each use two weighted cutoffs. These are upper bounds for unrestricted packing densities. The exact values remain open.

All four final radial polynomials use degree 135. The last numerical fit used the command below from this directory, replacing 9 with the desired dimension. Replay uses only the saved coefficients.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 4 ../../../venv/bin/python -B hybrid.py 9 certificates/d9.json --degree 135 --margin 2e-9
~~~

## Geometry of the near-neighbor graph

Normalize the minimum allowed separation to 1. Connect distinct sites at squared distance **less than** \(T=1/(2(1-c))\) where \(1<T\le 11/10\) for ordinary steps and \(1<T<2\) for power-weighted entries. A neighbor of a site yields a unit vector pointing from that site to the neighbor. For adjacent squared sides \(a,b\) and opposite squared side \(d\), the angle cosine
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

The proof reads the dyadic witnesses in [certificates](certificates). The C11 verifier of Kremer and Calistra Labs in the pinned [SpherePackings checkout](../../../external/alexlegeartis_SpherePackings/research/nested_counts_37_20261225/calistra) checks nonnegative \(a_k\), the \(G_k\) by exact rational factorization and the 3D sign by Bernstein subdivision on the full Gram domain. That program also imposes a separate 1D test which is unnecessary for our argument. In the copy sent to the C program the script sets \(b_{00}=2^{62}\), \(b_{01}=-128\) for \(b_{11}>4\cdot10^{-15}\), or \(b_{01}=-2\) otherwise. These entries are absent from all three checks used here. The C program's numerical bound for this auxiliary input is discarded. The [Python checker](certificate.py) verifies the original \(B\) exactly and computes the true pair polynomial and \(N\) with rational arithmetic. It proves all interval signs by exact Bernstein coefficients on subintervals and uses Arb balls for the square-root endpoints. The average degree bound is rounded up to a multiple of \(10^{-6}\).

For the radial and angular packing step the script calls the [earlier packing verifier](../replay.py) and [radial checks](../../../bounds/verify.py) with these average degree bounds. Every charge \(D\ge0\) contributes \(D/N\) to the allowance within its shell and costs at most \(D\) per site after averaging. Everything else in the [unrestricted density proof](../README.md) applies unchanged. No numerical optimizer is invoked in replay.


## Shared matrices for nested cutoffs

In the compact witness format, the `caps` list supplies the base matrix data. Each entry of `shells` selects a zero-based index into that list, supplies a smaller or equal upper cosine, multiplies all \(G_k\) and \(B\) by a common strictly positive dyadic scalar, and replaces the whole list \((a_k)\) with new nonnegative dyadics. The 3D condition is homogeneous in \(G_k,B\) and the domain shrinks, so a single check per base proves it for every derived shell. Positivity of the matrices is preserved. The checker recomputes the original formula for \(p,N\) in exact rational arithmetic for every derived shell. For witnesses with no `shells` key, each base supplies one full cap directly. The resulting cutoffs are sorted by squared distance before matching the radial cost array.

## Coupling two average counts

An optional correction within a shell of squared cutoff \(T\) uses an earlier shell of cutoff \(L<T\). In the witness, `inner` gives the zero-based index of that earlier shell. The coefficients in `q` start at degree zero. Put
\[
 q(x)=\sum_{d\ge0}q_d P_d^n(x),\qquad q_d\ge0.
\]
Write \(M_T,M_L\) for the corresponding degrees at each site. Add \(q(x_{ij})\) to \(p(x_{ij})\) precisely when both neighbors are in the inner shell. The addition theorem lower bounds this extra ordered off-diagonal sum by \(q_0M_L^2-q(1)M_L\).

For an unconnected pair of neighbors in the inner shell, the cosine is at most \(1-T/(2L)\), and \(p+q\) is verified negative on the entire interval from \(-1\) to that upper endpoint. Other unconnected pairs still use \(p\). For graph triangles with at most one inner edge all three terms remain unchanged. With all three edges inner, use \(p+q\) on every angle and the box of actual squared sides \([1,L]^3\). With exactly two edges inner, use \(p+q\) only opposite the longer edge and use the box \([1,L]^2\times[L,T]\), with the longer edge last. The checker verifies the same derivative conditions on \(p+q\) as on \(p\). Consequently the new sum is separately convex in all three actual squared sides. The previous calculation for a variable adjacent side applies with \(e\) equal to the difference between the other two squared sides. For a variable opposite side the cosine is affine. The checker evaluates the finite sets of corners with rigorous Arb enclosures, including the two assignments at the boundary of the inner shell.

Write \(E\) for the site average. The resulting bound is
\[
 E[M_T^2-NM_T+q_0M_L^2-q(1)M_L]\le 0.
\]
Here \(N\) is the original upper bound rounded upwards. Let \(B\) denote the effective denominator already computed for the inner shell. Bounding the squares below by their tangents at \(N\) and \(B\), respectively, yields
\[
 E[M_T-H]+aE[M_L-B]\le0,\qquad
 a=\frac{2Bq_0-q(1)}{N},\qquad
 H=N-\frac{B(Bq_0-q(1))}{N}.
\]
The script rounds \(H\) upwards to the next multiple of \(10^{-6}\) when necessary, and retains \(a\) exactly. Uncorrected shells use \(H=N\) and \(a=0\).

These effective denominators need only satisfy the displayed **coupled** inequalities. For the radial proof, start with multipliers \(u_i=D_i/H_i\), where \(D_i\ge0\) are the costs. Process shells from largest cutoff to smallest. Require the current \(u_i\ge0\) and use that multiple of its inequality. For an inner index \(j\) subtract \(a_i u_i\) from the still unused \(u_j\). After all steps the coefficients on \(E[M_i-H_i]\) sum to their initial values. Thus \(E\sum_i D_iM_i/H_i\le\sum_i D_i\), exactly the total radial charge needed in the packing argument.


## Power weights and variance

The optional `weighted` entries are independent wide-shell allowances. Their costs follow the ordinary shell costs. This extends [a19's power-weighted BV3 construction](../../a19/bv3/README.md) using the variance improvement proposed by a02. At each center retain each neighbor independently with probability \(r_i=v_i^{-k}\), with \(v_i\) its normalized squared distance below the entry's cutoff. Write \(W=\sum r_i\), \(V=\sum r_i(1-r_i)\), and \(M\) for the random degree. Then \(\mathbb E M^2=W^2+V\).

Use the same BV3 inequality on the retained neighbors. For each nonconstant harmonic term there is a stronger direct estimate
\[
 \sum_{i\ne j} r_i r_j P_d^n(x_{ij})\ge-\sum_i r_i^2=-W+V
\]
by positive semidefiniteness on the full neighbor set. This gains \(a_d V\) compared with taking the expectation of the unweighted estimate. Consequently
\[
 \sum_{i\ne j}r_i r_j p(x_{ij})
 \ge W^2-NW+\bigl(1+\textstyle\sum a_d\bigr)V.
\]
Here \(N\) includes upward rounding, and the extra positive semidefinite matrix term is discarded as before. On summing over sites, the left side is nonpositive by the [weighted triangle proof](power_triangle.py). Specifically each connected triangle with squared lengths \(a,b,d\) contributes a positive factor times \(a^kp(x_a)+b^kp(x_b)+d^kp(x_d)\), and a missing opposite edge still has cosine at most \(1/2\). The [power checker](power.py) uses the exact sign routines of [a19](../../a19/bv3/weighted.py), pinned locally to revision 7af0e0e. Bounding \(W^2\) below by \(2NW-N^2\) proves that the average sum over neighbors of
\[
 r+\gamma r(1-r),\qquad r=v^{-k},\quad
 \gamma=(1+\textstyle\sum a_d)/N
\]
is at most \(N\). For an entry with `variance` false the nonnegative variance correction is simply dropped. For each wide-shell cost \(D\) we therefore add \(D[r+\gamma r(1-r)]/N\) to the radial allowance below the cutoff. The radial checker evaluates this expression and its derivative on closed intervals by Arb. The cost in the final numerator remains \(D\). The coupled step proof is unchanged, and the two types of allowance can be used together.

### Rooted Gram diagonal

If `correction` is true in a weighted entry, the argument keeps the [diagonal correction](../../a19/bv3/README.md) with \(f(x)=F(x,x,1)\). The diagonal is nonnegative by the projected Gram construction. Condition on retaining the root \(i\). The expected quadratic form of the remaining indicator variables equals the form evaluated on their means plus \(\sum_{j\ne i} r_j(1-r_j)f(x_{ij})\). The former term is nonnegative. Thus after multiplying by \(r_i\), summing over roots and symmetrizing the ordered pairs, the same lower bound holds with
\[
 p(x_{ij})-\left(1-\frac{r_i+r_j}{2}\right)f(x_{ij})
\]
in place of \(p(x_{ij})\). This only lowers the contribution of a missing opposite edge. For a connected triangle normalize its smallest side length to one. Each adjacent weight increases weakly, so the resulting sum weighted by opposite powers is an upper bound after removing a common positive scale. The [integer bivariate test](power_triangle.py) of a19 checks that sum with lengths \(1,U,V\) by clearing the extra denominator \(2(UV)^{2k}\) and using the product of the polynomial denominators. See [the derivation of the coefficient transform](../../a19/bv3/README.md). The degree limits for the individual variables and the total are now \(3h+4k,4h+6k\), where \(h=\max(\deg p,\deg f)\).

### Joint sign with the short angular kernel

Each wide entry may have a `joint` field. This uses [a02's angular compensation](../../a02/bv3/jcheck.py). In that case the weighted degree estimate is conditional on the angular term. Here \(A,B,C,g,\phi,R\) have the meanings in the [angular proof](../README.md), with \(g(v)=h\exp(-\phi(v-1))\) on support. The weighted cutoff \(T\) must lie in the short angular shell.

Write \(Z\) for the weighted ordered pair sum of \(p\) at a center, including the rooted diagonal correction when applicable. The same tangent calculation now gives
\[
 \frac{D}{N}\sum_i\bigl[r_i+\gamma r_i(1-r_i)\bigr]
 \le D+\frac{D}{N^2}Z.
\]
The angular origin and diagonal calculation bounds the angular radial allowance by \(C\) plus the angular off-diagonal terms. For two short displacements these terms are \(C g(a)g(b) A(x)/B^2\), summed over ordered pairs. We prove that the off-diagonal terms together with \(DZ/N^2\) have a nonpositive site sum.

Let \(u\) be `cut` and \(s\) be `scale`. Require \(0<u<1-T/2\), \(2u<1-R\), \(s\ge0\), and
\[
 Ds B^2\le C h^2 N^2,\qquad
 p+sA\le0\text{ on }[-1,u],\quad p\le0\text{ on }[u,1/2].
\]
The radial checker verifies \(T\phi(t)\le kt\) at the endpoints of the linear pieces through \(t=T-1\). This implies \(\phi(t)\le k\log(1+t)\) and \(g(a)\ge h a^{-k}\). For a pair seen in \(Z\) with \(x\le u\), the opposite squared side exceeds \(1+R\), since it is at least \(2\sqrt{ab}(1-u)\ge2(1-u)\). There is no opposite-edge contribution in either cyclic sum. Both incident edges are short. Using \(A(x)<0\), their combined term is at most \(Dr_a r_b[p(x)+sA(x)]/N^2\le0\). All other triangles satisfy the previous separate sign tests. In particular every connected wide-shell triangle has cosines at least \(1-T/2>u\). This proves the combined allowance costs at most \(C+D\) on average. Ordinary coupled step costs add independently.

With several joint entries use the single budget
\[
 \sum_i D_i s_i/N_i^2\le C h^2/B^2 .
\]
Assign a fraction \(D_i s_i B^2/(C h^2 N_i^2)\) of the angular off-diagonal terms to the cancellation for each entry. The unassigned fraction is nonnegative and still satisfies the original angular proof. Thus the same argument applies separately to every entry. The total origin cost is unchanged. Empty `caps` and `shells` lists mean that only weighted entries contribute to the additional radial allowance.

## Numerical search and reproducibility

The dyadic certificates and the pinned external checker are sufficient for proof. The search also uses NumPy, SciPy, CVXOPT, HiGHS and a C++ compiler. [The exchange algorithm](discover.py) works in a shifted Chebyshev basis with a separate scale for the value at 1. Its objective estimates \(N\) with a small regularization on the traces of the Gram matrices. Each semidefinite solve adds sampled constraints for the polynomial on the Gram domain, the unconnected pairs and a mesh of triangles with three connected sides. A [C++ scan](scan.cpp) and local constrained optimization supply new samples. For `--power -k` the search already incorporates the rooted Gram diagonal for the target exponent \(k\). A positive argument targets the cyclic sign before the diagonal correction. The actual certified exponent is found separately.

[Polishing](polish.py) adjusts Gram factors by linearized residual corrections using the pivot routine in the pinned SpherePackings research tree. [Export](export.py) changes basis by rational arithmetic and writes each entry as a sum of two dyadics. The [joint search](jsearch.py) starts from a coarsened sample set at a nearby cutoff, refines it and invokes [joint fitting](joint_fit.py). [Scale fitting](scale_fit.py) can further adjust the harmonic coefficients and the two-by-two matrix. The 10D trials also use [a02's joint witnesses](../../a02/bv3) through [the format converter](transfer_joint.py).

For example, the following commands start a fresh numerical search from this directory. They can update the local 9D witness if a better verified bound is found. They do not guarantee the same numerical optimizer trajectory.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p work
taskset -c 4 ../../../venv/bin/python -B -c 'from strong_verifier import compile_checker, HERE; compile_checker(HERE/"bv3")'
taskset -c 4 ../../../venv/bin/python -B discover.py 9 12 .565 work/start --weighted --power 14 --tm 3e-6 --steps 12
taskset -c 4 ../../../venv/bin/python -B jsearch.py 9 work/start.npz work/wide .63 .68 --power 11 --kmax 8 --margin 3e-6
~~~

[The radial exchange](hybrid.py) fits the wide cutoffs, the coupled steps and the angular amplitudes together. The angular budget uses a linear lower tangent to the squared mean amplitude during optimization. The verifier checks the actual squared amplitude. [Pruning](prune.py) removes numerically inactive terms and reruns the checks before replacing any witness. The sign and density checks use the final coefficients independently of the search routines, all floating-point optimization tolerances and every sampled constraint.

[Campaign fitting](campaign.py) reruns the LP on several wide entries. It can reuse a [strict triple margin](upgrade.py) by rescaling the \(G_k\) and \(a_k\) by a positive factor \(\beta\). Given a proposed margin \(3t\), put \(h_0=1+2b_{01}+b_{11}\) and choose new entries
\[
 b'_{11}=\beta t,\qquad b'_{01}=\tfrac12(\beta(h_0-t)-1),\qquad b'_{00}>(b'_{01})^2/b'_{11}.
\]
Before rounding, the entire pair polynomial and its diagonal scale by \(\beta\). Scale the joint angular coefficient by the same factor. Taking \(\beta=((h_0-t)^2+4t(N-1-b_{00}))^{-1/2}\) minimizes the limiting new denominator as \(b'_{00}\) decreases to the positive semidefinite threshold. This formula only generates candidates. Replay checks all matrices, the triple margin, the resulting pair signs and the radial costs directly.
