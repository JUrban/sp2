# Independent audit of the averaged graph estimates

I found **no gap** in a57's [fixed profiles](../../a57/README.md),
[matrix graph theorem](../../a57/matrix.md), [mixed estimates](../../a57/mixed.md)
or [scaled profiles](../../a57/uniform.md) through commit `a8bde35`.
I replayed their four verifiers and checked the inequalities separately
with integer interval arithmetic. The independent replays cover all
nine fixed-profile cases, all eight sets of scaled constants, all twelve
reported scaled thresholds, and the graph or elementary portions of
the cube-root estimate for $1\le n\le2\cdot10^{12}$.

This audit takes the usual orthogonal-group representation facts in
[the Casimir calculation](../../a34/casimir.md) and the existing
[radial theorem](../../a34/blocks.md) as inputs. It does not evaluate
a50 or the product-packet theorem used above $2\cdot10^{12}$.
The graph-only exponential thresholds themselves hold throughout
their infinite tails without that last input.

## Reproduction

Run from the root with assertions enabled.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for f in squares recheck scaled small spectral
do
    taskset -c 12 venv/bin/python -B sprint/a49/graph/$f.py
done
~~~

* [squares.py](squares.py) checks 48 sample graph vertices at ranks
  two through nine in both parities of $n$, with 720 square-path
  comparisons. It uses full Weyl products, direct rational residues,
  detailed balance and squared midpoint comparisons. These are sample
  tests of the formulas. The sign argument is reviewed below.
  [Log](squares.log).
* [recheck.py](recheck.py) reads only `rows.txt` from a57. It computes
  the profile moments by beta integrals of Bernstein basis products.
  The nine sets of lengths and exponents are transcribed in the file.
  [Log](recheck.log).
* [scaled.py](scaled.py) reads the four lists of parameters in
  `uniform.py` as literal data. It verifies all eight table rows, all
  twelve thresholds, and twelve successive intervals for the cube-root
  estimate. [Log](scaled.log).
* [small.py](small.py) uses a57's trial-vector proposal, which imports
  python-flint. It independently checks the returned integers and
  computes the estimates with the standard library. The other four
  scripts require only the standard library. [Log](small.log).

All interval arithmetic uses [fixed-point integers](intervals.py)
with scale $10^{62}$. Products and reciprocals use outward integer
division. Square and cube roots are enclosed by integer roots.
For $\log x$ remove a power of two to leave $u\in[1,2]$, then use
$2\operatorname{atanh}((u-1)/(u+1))$ through degree 159. The tail
is below $2\cdot3^{-161}/(161(1-1/9))$. The same calculation gives
$\log 2$. The computation of $\pi$ uses the Machin identity with
alternating rational series. Only sine arguments in $(0,1)$ occur
and the first omitted Taylor term bounds the error. The logs show
interval endpoints rounded outward to fifteen decimal places.
When interval variables are combined into a cost, the **upper**
endpoint gives a uniform upper bound. The lower endpoint does not
estimate the true density. The independent enclosures use exact
endpoint products instead of symmetric balls, so their upper
endpoints can be slightly tighter.

## Fixed profiles

The following are upper bounds for $\log(2^{rn}\Delta_n)$ at the
start of each tail, rounded up. Every slope test passed.

| $r$ | Single start | Upper bound | Mixed start | Upper bound |
|---|---:|---:|---:|---:|
| .6043 | 8425000 | −.06548 | | |
| .60439 | 240650000 | −.08453 | 239000000 | −1.28832 |
| .6044 | 20100000000 | −1.47579 | 20000000000 | −6.41828 |
| .6044005 | 868000000000 | −14.91826 | 866000000000 | −17.99443 |
| .60440054 | 32400000000000 | −64.31014 | 32340000000000 | −11.91006 |

**First row and midpoint.** The shifted lengths are exactly the
Casimir lengths with $p-1$ stabilizer rows. The shifted stabilizer
poles $G_j+1/2$ interlace the $H_i$, so the $R_i$ in the fixed-profile
proof are nonnegative and sum to one by polynomial interpolation.
The downward numerator ratio for each $j$ is
$(H_i+G_j-1/2)/(H_i+G_j+1/2)$. The row cap implies $H_1\le3\rho$,
giving the required total downward probability at most $1/3$.
The test vector therefore gives $2\sqrt2/3<.95$ on every restriction.
Only this spectral bound and the kernel properties enter the radial
argument, so the extension beyond two rows is justified.

At the midpoint $H_i+1/2=m(1/2+x)$, the product of the two bare
numerators is $m^2x(1+x)$. The geometric means in the denominator
are bounded above by the arithmetic means of the individual positive
linear factors, after taking absolute values. This proves the midpoint
lower bound including the sign of the ratios of differences.

**Sampling.** In Bernstein degree 13 the coefficients of $P_0$ are
zero followed by $j c_{j-1}/(13\cdot100000)$ for $1\le j\le13$.
For degree $d$ the integral of $s^k B_{di}B_{dj}$ is
$$
 \frac{\binom di\binom dj}{(2d+k+1)\binom{2d+k}{i+j+k}}.
$$
This yields all five moments, taking derivatives via forward differences.
The change of variables to $t,x_2,\ldots,x_p$ has absolute Jacobian
$u_1$, exactly accounting for the normalization of the average.

For each real coordinate of a shifted lattice the two possible
triangular errors at a given $x$ are $z$ and $z-1$, with masses
$1-z$ and $z$. This identity applies with the same shift to both
endpoints of an edge by taking their midpoint. The grid sum covers
the whole support since the checked bounds interlace each integer
vertex where the profile is positive. The conditional mean error is
zero and its second moment is $z(1-z)\le1/4$. The extra weight
$u_1N$ makes the sampled norm cancel in the Rayleigh quotient and
preserves the zero means in the linear dimension terms. Convexity
of $N\log N$ at $N=0$ uses its continuous extension.

**Overlap and dimension costs.** The transverse means vanish in
the transformed variables. In the first moment of the longitudinal
overlap one can replace the product by the average of the two squares
minus half the squared difference. The first term centers at $\tau$,
and the support radius of the difference around $\tau$ is at most
$B+u_i/2$. This gives the stated linear error. The diagonal second
moment increases by at most $1/4$ under the two half-unit shifts, by
another $1/4$ under triangular sampling, then by at most $1/4$ for
independent stabilizer rounding. The log-factor remainder follows
by integrating $-t/(q(q+t))$ from zero to the perturbation.
The denominator terms use upper tangents since they enter negatively.

For the harmonic factor the binomial shift is the product over
$j=1,\ldots,t_i$ of $1+y/(1+j/m)$, giving both claimed bounds.
The ordinary Stirling upper and lower bounds justify the net
$(2\pi m)^{-1/2}$ and stabilizer penalty. For example, the positive
remainder $1/(12(m+\lambda))$ is smaller than the omitted
subtracted lower remainder $1/(12m+1)$ for $\lambda\ge1$.
The entropy curvature correction needs the supremum along the
segment from $b_j$ to the actual ratio, which the label interval
contains. In the lattice sum, maximizing
$e^{-y/2}(y+u_1/(e^{u_1/2}-1))$ for $y\ge0$ gives precisely the
longitudinal factor in a57 after summing the geometric denominator.
The independent check uses $e^{u_1/2}=\sqrt{1+1/a_1}$.

## Matrix step

**Compatibility.** Two different row increments give exactly two
paths to their shared target because the total highest-weight sum
increases by two. The swap on the two vector factors fixes the
contraction vector for every stabilizer type. All its entries are
nonzero by strict interlacing. If the swap were the identity on the
two-dimensional multiplicity space, the trace-free symmetric pair
would force the first coupling scalar. The equal remaining couplings
would then be scalar by the total Casimir. Their intermediate
eigenvalues $\lambda_i-i+1$ and $\lambda_j-j+1$ are distinct. Hence
the invariant subspace is a line independent of the stabilizer, and
its nonzero coordinate ratio fixes the relative signs. The full
box supplies the squares even if the actual support omits vertices.
Normalized adjoints preserve the signs on reverse edges.

**Positive vector.** The regularized simplex map has all coordinates
positive, and the coefficient $a_\lambda$ satisfies
$\sum_\lambda a_\lambda v_\lambda^2=(1+q)N$. Testing the fixed-point
relations against $v_\lambda^2/w_\lambda$ bounds the normalization
factor from below by one after pairing opposite directions. The
resulting inequalities pass to the closed simplex without dividing
by any limiting $w_\lambda$.

**Kernel scaling.** Projection of the mixed kernel contributes
$(D_\lambda/D_\nu)^{1/4}c_{\lambda\nu}(\mu)$ on each side of its
matrix. Detailed balance and sign compatibility identify both factors
with the appropriate entries of $C_e$. In the trace estimate each
$Z_\mu$ has trace equal to the code size. The matrix of inner products
of their centered versions is positive semidefinite, as is the
entrywise square of $Y$. Its contribution summed over both indices
is nonnegative. At a diagonal point the different stabilizer summands
are orthogonal, so the cost really contains $\sum_\mu 1/d_\mu$
and the gain contains $\operatorname{tr}(Y^2)$. The final
Cauchy–Schwarz step uses positive $v$ and permits zero coordinates
of $w$. Choosing all vectors to be the same coordinate basis vector
bounds the simultaneous minimum from above by a single graph's
Rayleigh quotient. This justifies the .95 cutoff in the annulus factor.

**Operator estimate.** Removing one geometric-series factor proves
$Y-Z_jYZ_j\succeq0$ for the diagonal coordinate multiplier $Z_j$.
This is the contraction in the correct norm even though the multiplier
need not be self-adjoint in that norm. The points are distinct by
their integer offsets. In the entrywise-square expansion of $Y$ the
summed monomials become squares, permitting retention of the constant
term. The log gain for $n=20$ billion before penalties is above 38.84.

For $g(t)=\log\|e^{tL}z\|$ and its normalized vector $u$, one has
$u'=Lu-g'u$ and $g''=\|u'\|^2+\langle L^*u,u'\rangle$.
Completing the square gives the $-\|L\|^2/8$ integrated error in
any real Hilbert norm. Factoring the exact geometric-mean numerators
at the midpoint gives the two logarithms of diagonal perturbations.
The check verifies $q''>0$ for every factor, so the replacement of
the logs by their linear parts is valid. In independent notation the
first-order stabilizer derivative is
$P_{ij}=-(1+2b_j)/(2(A(a_i)-A(b_j)))$.

**Cancellation.** Grouping both end contributions at a single
vertex replaces the neighboring entries by $2v_\lambda$ plus the
centered second difference. The main term is bounded below by
$-2N|G_1|R_1$ before division by $mN$, since the same vector at each
vertex is used across all its incident edges. No comparison of
vectors at different vertices is required. Along any coordinate
line the nonnegative profile has only upward derivative jumps at
its support endpoints, so the negative second difference is
bounded by the triangular convolution of the absolute regular
second derivative. Its weighted integral bounds half the absolute
weighted integral by the sign of $\int V\Delta_i^2 V$. This yields
exactly the factor two in the $H_i'U_i$ term. All estimates hold
before minimization. Alternatively the minimum is measurable by
using compactness on each of finitely many possible supports.

## Scaled and small cases

The scaling of the longitudinal, transverse and log costs gives
$t^{2/3}$, a constant and $(p-2)\log t$, respectively, for the
three changes in the upper bound. The label intervals stay valid
by $B_i\ge2(d_i-1)$ and, in the mixed cases, $N_j\ge2f_j$.
The drift contribution is bounded using $t-1\le t^2$.
The stabilizer gain cancels $(p-2)\log t$ after the stated endpoint
correction because the only critical point of
$2x(1-x^2/3)^2$ in $(0,1)$ is a maximum.
Every scaled threshold in [the table](../../a57/uniform.md)
has positive log margin, the smallest exceeding .02140.

For the cube-root comparison the difference in the variable $y=n^{1/3}$
has second derivative $6\operatorname{gap}\,y-3D/y^2$.
Thus the checked condition $2\operatorname{gap}\, n_0>D$ permits
endpoint tests. The largest upper endpoint is below **2.979782** at
$n=50000$. In the explicit two-row check the dimensions are propagated
backwards from a difference of binomials and the Weyl correction uses
the ratio of squared-length differences. I multiplied the two directed
residues, rounded each square root down to a multiple of $2^{-48}$,
and rounded the dimension square roots up to multiples of $2^{-24}$.
The check uses the relaxed annulus factor
$e(n+2)/(2(1-10^{-5}))$ below 1000 since $.9^{128}<10^{-5}$.
Every explicit witness for $128\le n<5000$ gives an upper constant
below 2.796. For $1\le n\le127$ the elementary maximum is below 2.93.

## Additional check of the asymptotic Airy coefficient

I also reviewed the [compact fixed-level result](../../a57/optimality.md)
added at `3b64566`. The localization and moment arguments check out.
The scope restriction to a fixed number of rows and a compact region
of strict interlacing is important for the lower bound. In particular
this argument does not bound the performance of a sequence of graphs
directly when the number of rows grows with dimension.

* Compactness controls every incident edge, even across the chosen
  boundary. The log cost dominates the mean of the log dimension
  ratio $X$, and the variance term from concavity has the correct sign.
  These give concentration at minima of the leading exponent and a
  single limiting $Z$ after passage to a subsequence. Truncation by
  $X\le\log P+10\log n$ loses squared norm at most $n^{-10}$. The
  resulting potential is nonnegative, so discarding localized pieces
  away from the limit set is valid. In each remaining ball, a line
  with gaps still controls the entire first moment measured in lattice
  sites from its last occupied point because the ball is convex.
  With $W=\sum f_i h_i^2$ the allocated slopes are $f_i h_i^3/W$.
  Thus the direction coefficients sum to
  $\sum f_i^{1/3}(f_i h_i^3/W)^{2/3}=W^{1/3}$, giving the claimed
  factor. Testing each coordinate in the matrix problem loses at most
  $2\log|\mathcal M|=O(\log n)$ in this argument. Attainment uses
  interiority to fit an entire transverse window of width $O(\sqrt n)$.
* The hyperbolic shift identity follows by adding the two fractions
  and using $\cosh(u+v)\cosh(u-v)=\cosh^2u+\sinh^2v$. It subtracts
  $\sum R_i\operatorname{sech}(v_i)v_i^2=ZT$ from $Z\pi^2/4$ in
  the unnormalized second moment. Also differentiating the logarithmic
  integral against $\nu$ gives $2h(a)/(1+2a)$ at $x=A(a)$.
  The fourth moment domination is uniform because $G$ is decreasing
  in $u$. This justifies second-moment convergence from entropy.
* [spectral.py](spectral.py) uses a common integer denominator for
  the Taylor polynomial and verifies positivity separately on eight
  unit intervals by a fractional linear change of variable. It
  checks the residual divided by $t$, the derivative at 8 and
  the trial quotient using independent beta moments. The resulting
  interval for $\alpha(\pi^2/6)^{1/3}$ is $(2.7600304,2.7600317)$.
  [Log](spectral.log).
