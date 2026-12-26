# Power-weighted near-neighbor bounds from BV3

This extends [a09's average BV3 argument](../../a09/strong/README.md) to dimensions 13 through 16. The target is occupied volume fraction in arbitrary congruent ball packings. Run the independent proof checker from the repository root with assertions enabled, python-flint and a C11 compiler.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 17 venv/bin/python -B sprint/a19/bv3/strong_verifier.py
~~~

The verifier accepts dimensions as optional arguments. It checks every cap, the angular model and all radial and Fourier inequalities. It uses no numerical optimization in replay.

## Certified endpoints

The relative decreases use the [a09 bounds](../../a09/results.csv) in the same dimension. The [comparison table](results.csv) also gives the earlier workspace bounds, individual certificate hashes and the selected certificate parameters. These strict upper bounds leave the exact densities open.

| Dimension | Strict upper bound | Relative decrease | BV3 degree | Power | Root shift |
|---:|---:|---:|---:|---:|---:|
| 13 | [0.057352176301297](certificates/d13.json) | 3.2626% | 14 | 12 | 13/100 |
| 14 | [0.042696740930665](certificates/d14.json) | 4.3587% | 14 | 15 | 17/100 |
| 15 | [0.031660613446898](certificates/d15.json) | 5.5310% | 14 | 15 | 9/100 |
| 16 | [0.023275950043737](certificates/d16.json) | 6.2200% | 14 | 15 | 1/10 |

All four witnesses use squared cutoff \(4/3\), the diagonal correction and unit tangent. The [replay log](replay.log) contains the sign checks and density bounds. Run [test_triangle.py](test_triangle.py) for separate checks of the integer polynomial identities.

## Retaining neighbors with unequal probabilities

Take minimum separation 1 and fix a squared cutoff \(T=1/(2(1-c))\) with \(1<T<2\) for positive powers and \(1<T\le21/20\) for zero power. Connect all pairs at squared distance \(a<T\). Give each edge weight \(q(a)=a^{-k}\) for an integer \(k\ge0\). At each vertex \(v\) retain incident neighbors independently with probability \(q(a)\). Let \(M_v\) be the number retained and \(W_v=\mathbb E M_v\) the sum of incident weights.

Each retained neighbor gives a unit direction. Any two directions have cosine at most \(c\). Apply the [BV3 moment inequality](../../a09/strong/README.md) at each site to every possible retained set. With the polynomial \(p\) and number \(N\) from that proof, this gives
\[
  \sum_{i\ne j\ {\rm retained}} p(x_{ij}) \ge M_v(M_v-N).
\]
Here \(x_{ij}\) denotes the cosine at \(v\). The expectation of each ordered pair term on the left is \(q(a)q(b)p(x_{ij})\), where \(a,b\) are the squared distances to \(i,j\).

The checker proves \(p(x)<0\) on \([-1,1/2]\). A pair whose opposite side is outside the cutoff has cosine at most \(1/2\). For each triangle with all three edges present, write \(a,b,d\) for the squared side lengths and \(x_d=(a+b-d)/(2\sqrt{ab})\) for the cosine opposite \(d\), and similarly for the other two sides. After summing over vertices, the triangle contributes
\[
  2 q(a)q(b)q(d)\big(a^k p(x_a)+b^k p(x_b)+d^k p(x_d)\big).
\]
We prove below that this is nonpositive. Therefore
\[
  \sum_v W_v^2 \le \sum_v \mathbb E M_v^2 \le N\sum_v W_v.
\]
Cauchy–Schwarz bounds the **average weighted degree by \(N\)**. This works on every finite induced subgraph and on one full period after enlarging the period so all nonzero translations exceed \(4\sqrt T\) in length.

## Weighted cancellation

For \(k=0\) we use [a09's corner test](../../a09/strong/README.md). For \(1\le k\le36\), [triangle.py](triangle.py) checks the required sum directly. Divide all side lengths by the smallest, which preserves the sign. By symmetry write the resulting lengths \(1,U,V\), with \(1\le U\le V\le\sqrt T\). Write \(h=\deg p\). Form the bivariate polynomial
\[
 A(U,V)=(2UV)^h\,\operatorname{den}(p)\left[
 p\left(\frac{U^2+V^2-1}{2UV}\right)
 +U^{2k}p\left(\frac{1+V^2-U^2}{2V}\right)
 +V^{2k}p\left(\frac{1+U^2-V^2}{2U}\right)\right].
\]
The common denominator is positive. Each variable has degree at most \(m=3h+2k\), and the total degree is at most \(D=4h+2k\). The verifier expands this expression over the integers and uses binomial translation to compute the matrix \(M\) of coefficients of \(A(1+x,1+y)\).

Choose an outer dyadic endpoint \(1+r>\sqrt T\), with \(r=b/e\). Substitute \(y=rs/(1+s)\) and \(x=yt/(1+t)\) for \(s,t\ge0\). Multiplying by \(e^D(1+s)^D(1+t)^m\) gives the polynomial with coefficient matrix
\[
 Z_D C Z_m^{\mathsf T},\qquad C_{i+j,i}=M_{ij}b^{i+j}e^{D-i-j},
 \qquad (Z_n)_{uv}=\binom{n-v}{u-v}.
\]
Unspecified entries and entries with \(u<v\) are zero. The verifier checks every coefficient is strictly negative. Dividing by the positive factors gives strict negativity for finite \(s,t\). Continuity gives the required nonpositivity at the remaining boundary \(x=y\). This checks all triangles, including equal sides, without relying on numerical maximization.

For \(k>36\), the checker can instead use a cheaper sufficient test. Define the polynomial
\[
 H(x)=\frac{p(x)-p(1/2)}{x-1/2}.
\]
All three cosines lie in \(I=[1-T/2,c]\), by monotonicity in the adjacent squared lengths. On this interval [weighted.py](weighted.py) proves the following signs by exact Bernstein subdivision.
\[
 H>0,\qquad H'>0,\qquad 4kH>(5T-2)H'.
\]

To compare any two sides, put \(L=a+b+d\), \(R=abd\). On the interval between the least and greatest squared side set \(x(y)=(L-2y)\sqrt{y}/(2\sqrt R)\). It agrees with the three cosines at the three side values. Since \(L\le3T<6\), \(L\ge y+2\), and \(R\ge y\), we have
\[
 0<-y x'(y)=\frac{(6y-L)\sqrt y}{4\sqrt R}\le\frac{5T-2}{4}.
\]
Thus \(x(y)\) decreases throughout this interval, stays in \(I\) and \(y^k H(x(y))\) increases. By opposite ordering, the sum of the three products of \(y^k H(x_y)\) with \(x_y-1/2\) is at most the product of their sums divided by three. The latter is nonpositive because all angles are acute and concavity of cosine gives \(x_a+x_b+x_d\le3/2\). Adding \(p(1/2)(a^k+b^k+d^k)<0\) proves the required cancellation.

## Packing and verification

Follow the [unrestricted density proof](../../a09/README.md) with the verified weighted counts. For a nonnegative cost \(D\), allow an extra \(D a^{-k}/N\) on each oriented pair at squared distance \(a<T\). Its sum per site averages at most \(D\). Multiple such allowances add. The [weighted radial checker](weighted.py) uses the interval derivative \(-k D a^{-k-1}/N\) along with the angular profile derivative, splitting at every cutoff and checking both closed pieces. At a cutoff the outer piece applies. The density numerator includes the full sum of costs. The Fourier positivity, distant ray and angular checks are unchanged.

The [replay script](strong_verifier.py) checks that the compiled C11 source has the pinned SHA-256 digest. As in a09, it uses the C checker for nonnegative harmonic coefficients, exact rational positive definiteness of the \(G\) blocks and the three-variable sign only. An auxiliary replacement (b00 = 2^58, b01 = −256 when b11 is at least 2^−41 and −32 otherwise) of two entries of \(B\) makes the unrelated one-dimensional C condition harmless. Neither replaced entry enters those checks. [certificate.py](certificate.py) verifies the original \(B\) and reconstructs the true \(p,N\) exactly. Each \(N\) rounds upward to a multiple of \(10^{-6}\). A certificate's powers correspond to its caps in order. The costs then correspond to the sorted list of triples \((T,N,k)\).

## Optional diagonal correction and variance terms

Entries with top-level flag \(\texttt{correction}=\texttt{true}\) strengthen the power-weighted proof. The harmonic variance improvement was proposed by a02. We also retain a positive diagonal term in the three-point moment sum. Write \(q_i\) for the retention probability, \(A=\sum a_j\) for the sum of harmonic coefficients and \(V=\sum_i q_i(1-q_i)\) at a center. Then \(\mathbb E M^2=W^2+V\). For each normalized positive-degree Gegenbauer kernel, deterministic positivity on the vector of weights \(q_i\) gives the off-diagonal lower bound \(-\sum q_i^2=-W+V\). This improves the expected unweighted lower bound by \(V\) per unit harmonic coefficient.

Let \(f(x)=F(x,x,1)\ge0\), the diagonal of the projected Gram kernel used in the BV3 proof. For each fixed root neighbor \(i\), condition on its retention. In the nonnegative sum of the kernel \(F(x_{ij},x_{i\ell},x_{j\ell})\) over retained \(j,\ell\), the expected quadratic form equals the quadratic form on the mean vector plus the diagonal variances. The mean vector has entry 1 at \(i\) and \(q_j\) at each other \(j\). The latter variances contribute exactly \(\sum_{j\ne i}q_j(1-q_j) f(x_{ij})\). Thus the expected ordered triple sum is at least \(\sum_{i\ne j}q_i q_j(1-q_j) f(x_{ij})\). The three-variable sign test, index coincidences and positive two-by-two block inequality in the original BV3 calculation still apply to each realized set. Combining the strengthened lower bounds gives
\[
 \sum_{i\ne j}q_i q_j\left[p(x_{ij})-\left(1-\frac{q_i+q_j}{2}\right)f(x_{ij})\right]
 \ \ge\ W^2-NW+(1+A)V.
\]
Symmetry of the ordered pair sum permits averaging the two diagonal coefficients here.

For a missing opposite edge the modified pair expression is nonpositive. For three present edges use the direct triangle test with the displayed modified pair expression in place of each \(p(x)\). Rescaling to make the shortest side 1 increases the retention probabilities, increasing each bracket. It also scales the three opposite-side powers by a common positive constant. So a nonpositive normalized sum suffices. To clear denominators the verifier includes the additional factor \(2(UV)^{2k}\) and uses the product of the positive denominators of \(p\) and \(f\). With \(h=\max(\deg p,\deg f)\) the degree limits are \(m=3h+4k\) and \(D=4h+6k\). The same bivariate sign test applies.

After summing over sites we can round \(N\) upward since \(W\ge0\). For any rational tangent parameter \(r>1/2\), use \(W^2\ge 2rNW-r^2N^2\). The result is an average degree bound \(N\) with effective pair weight
\[
 q_*(a)=\frac{(2r-1)q(a)+\gamma q(a)(1-q(a))}{r^2},
 \qquad \gamma=\frac{1+A}{N}.
\]
The verifier reconstructs \(\gamma\) from the exact dyadic harmonics and the rounded count bound. It checks the weighted radial inequality with \(q_*\) and its derivative instead of \(q\). In the corrected case the cutoff triples still determine the order of the costs. Equal triples are ordered by \(\gamma\).

## Optional shift at the root

A corrected witness may also specify a rational parameter \(\lambda\in[0,1]\) in the field **self_shift**. Its default is zero. In the conditional quadratic form at root \(i\), evaluate the positive semidefinite kernel on the deterministic vector with entries \(q_j\) for \(j\ne i\) and entry \(t_i=1-\lambda(1-q_i)\) at \(i\). In the difference between the expectation above and this nonnegative quadratic form, the diagonal \(j=\ell\ne i\) contributes the previous variance term. Pairs with exactly one of \(j,\ell\) equal to \(i\) contribute \(2(1-t_i)\sum_{j\ne i}q_j F(1,x_{ij},x_{ij})\). The root diagonal contributes \((1-t_i^2)F(1,1,1)\). Multiply by \(q_i\) and sum over \(i\). Since
\[
  1-t_i^2=(1-q_i)(2\lambda-\lambda^2(1-q_i))
  \ge (1-q_i)(2\lambda-\lambda^2),
\]
the same argument applies with
\[
 f(x)=F(x,x,1)+2\lambda F(1,x,x),\qquad
 \gamma=\frac{1+A+(2\lambda-\lambda^2)F(1,1,1)}{N}.
\]
For nonzero shifts the checker proves \(f>0\) on \([-1,c]\) by exact Bernstein coefficients. This preserves the missing-edge test and the reduction to shortest side 1. In the formula for \(\gamma\), the numerator uses the exact unrounded \(F(1,1,1)\).

## Finding candidates

The discovery programs adapt [a09's numerical tools](../../a09/strong) for weighted neighbors. Run from this directory. The examples below use the repository environment and a single CPU. The search also needs NumPy, SciPy, CVXOPT, the numerical solver dependencies from a09 and a C++ compiler. Only the exact certificates and proof checker are required to replay the bounds.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
taskset -c 17 ./search_weighted.sh 14 .55 12 32
taskset -c 17 ./widen.sh 15 .605 15
taskset -c 17 ./refine.sh 15 work/w15_.605.npz 14 .605
~~~

The first command starts a direct weighted search. The second uses a narrow unweighted search to supply an initial set of contacts for a wider domain. The third raises the degree using the contacts from the preceding example. Each driver solves on discrete contacts, adds numerically located peaks, projects Gram factors to improve margins, and runs proof checks before promoting a density certificate. A rejected candidate can supply additional contacts for the next step.

For example, to fit the rooted diagonal correction with shift \(1/5\) and unit tangent from the second search, run

~~~sh
taskset -c 17 ../../../venv/bin/python -B weighted_fit.py 15 work/w15_.605_p.json \
    --mode weighted --margin 5e-6 --points .605 --tangent 1 --self-shift 1/5
~~~

The integer power search uses the corners with two equal sides as an initial estimate. Proof still requires the full bivariate sign check. The program can also refit the harmonic coefficients for specified powers and narrower cutoffs using **frontier.py**. Optimizer outcomes depend on numerical libraries and hardware.

The optional two-by-two rescaling is useful when the three-variable polynomial has a strict margin. For \(t>0\), scale the matrices and harmonic coefficients by \(\alpha>0\), put \(b_{11}=\alpha t\), \(b_{01}=(\alpha-1-b_{11})/2\), and take \(b_{00}\) just above \(b_{01}^2/b_{11}\). The pair expression scales by \(\alpha\) relative to a zero block. If the original objective without its constant is \(n_0\), minimizing the formal rescaled objective gives \(\alpha=1/\sqrt{(1-t)^2+4tn_0}\). This is only a way to propose dyadics. The verifier checks the actual block and all signs after rounding.

For a fixed target exponent, **constrain.sh** includes the corrected cyclic expression in the numerical semidefinite program and in the refit of the harmonic coefficients. It samples normalized squared lengths from 1 to slightly beyond the targeted cutoff. The final exponent can differ from the target because all signs must hold on the full domain. For example, after running the degree-14 command above, run

~~~sh
taskset -c 17 ./constrain.sh 15 work/r15_14_.605.npz 12
~~~

The optional argument `--self-shift auto` in **weighted_fit.py** finds the largest hundredth in the unit interval with a strictly positive shifted diagonal for the unscaled candidate. The final signs are rechecked after the refit. The optional `--penalty` in **discover.py** increases the numerical objective coefficient of the Gram endpoint, encouraging a higher fraction of harmonic coefficients and a larger variance correction. Neither parameter changes the verifier. For the constrained driver the final four arguments are the cosine cutoff, degree, minimum iteration count and penalty.

~~~sh
taskset -c 17 ./constrain.sh 16 work/w16_.605_p.npz 13 .625 12 10 .03
~~~

[Reweighting](reweight.py) tests larger root shifts on an already verified cap while holding its exponent fixed. It repeats the C11 and bivariate checks and promotes only a strict improvement passing the radial and angular checks.

~~~sh
taskset -c 17 ../../../venv/bin/python -B reweight.py 13 14 15 16
~~~

## Selection of the four witnesses

The final searches used degree 14, projected blocks through index 6, cosine cutoff 0.625 and target triple margin \(2\times10^{-6}\). We used the constrained objective with zero additional Gram penalty. The 13D search started from contacts found at cutoff 0.605 and targeted power 12. The 14D and 15D searches moved from power 12 to 15 at the same cutoff of 0.625. The 16D search moved from cutoff 0.6 to 0.625 at target power 15. All four refits used automatic root shifts. We selected by verified density. For example, a further degree-16 trial in dimension 16 reduced the weighted count bound but increased the resulting density estimate.

To regenerate the numerical comparison from the saved certificates, run the following command after the verification step.

~~~sh
taskset -c 17 ../../../venv/bin/python -B report.py
~~~
