# Audit of the uniform 0.60 bound

I found no gap in [a50's proof](../a50/threshold.md) at commit
8b75494, including its refinement from dimension 27985 down to
27940. Here are details of the checks.

* For the graph and radial inputs I checked the [Casimir
  derivation](../a34/casimir.md), [variational argument](../a34/README.md)
  and [uniform radial factor](../a34/blocks.md). This uses the
  standard branching, highest weight and Weyl formulas. Detailed
  balance follows by contracting the adjoint intertwiner in the reverse
  direction with normalization $\sqrt{D_i/D_j}$. In the variational
  step the maximum is attained since the test-vector simplex is compact
  and the graph spectral radius is strictly below one. Taking variations
  within the support suffices. The two positive semidefinite inequalities
  for the radial argument hold for arbitrary signed coefficients by
  trace Cauchy–Schwarz on diagonal blocks.
* The midpoint substitution sends $i+2$, $i+n-3$ to $mI$, $m(1+I)$
  on the increasing first edge and $j+1$, $j+n-4$ to $mZ$, $m(1+Z)$
  on the increasing second edge. The denominator factors are paired
  by arithmetic-geometric mean. The lower affine estimate of the
  edge uses first the chord for $\log B$, then the tangent to each
  $\log L$ with negative sign and finally the tangent to the exponential.
  The corresponding upper tangent to the angular term has negative
  slope, as needed for this lower estimate.
* In the dimension bound, the harmonic binomial indices above $m$
  have shifts 2, 0 and 1 for the two ambient rows and the stabilizer
  respectively. The ratio of pair factors for the ambient rows is
  $1-j(j+n-4)/((i+1)(i+n-3))$. This gives exactly the stated upper
  factors after dropping the extra positive term in the numerator of
  the subtracted fraction. The stabilizer secant contributes
  $d_k(\sigma_3-1)$ with the indicated sign since $-H$ is convex.
  The logarithmic remainder from changing $t$ to 1 in the $Z$ average
  is bounded with $1-t\le(n-n_0)/m_0$. This gives the stated cost
  slope. Hölder preserves the weights used in the angular lower bound.
  The excess from $nt=n_0-5(1-t)$ in the angular tangent is at most
  $5(n-n_0)(R_\sigma-R_*)_+/(m_0 D)$.
* The radial beta integral in (7) has off-diagonal entry
  $\sqrt{t}\,\beta$ as claimed. Clipping a proposed solution cannot
  decrease the neighbor sum on retained entries. Regardless of this
  heuristic, the certificate recomputes all residual ratios.

I replayed the original endpoint and bridge. The maximum endpoint
intercept was below $-.0207565$ and the original bridge gave a log
bound below $-.0016050$ at dimension 27985. For the revised bridge,
[audit.py](audit.py) uses the proposal at 8b75494 but independently
computes the symmetric edges from shifted squares, floors at 90 bits,
uses harmonic dimensions by binomial subtraction, and takes the exact
minimum rational residual ratio before applying Arb. I used the lower
bound $\beta^2\ge\pi n/(4(n+1))$ since
$\Gamma(r+1)^2\le\Gamma(r+1/2)\Gamma(r+3/2)$ at $r=n/2$.
All 110 dimensions passed, with worst log bound below $-.0012556$
at 27940. To replay from the repository root at this revision run

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 10 venv/bin/python -B sprint/a57/audit.py
~~~

## 27936 refinement

I replayed [the updated endpoint](../a50/endpoint.py) from 2a9c2e1
with $k=563$, horizontal translation increased by 33, and new
solver shift. The maximum endpoint intercept was below $-.0308846$.
The inequalities and the uniform rounding argument are unchanged.
The current audit script tracks this updated support and radial
residual. Its independent check of all 114 finite dimensions gives
$$
 \log(2^{.60n}\Delta_n)+.0018(n-27936)<-.0004661
$$
with the largest bound at 27936. Use the same command above at 2a9c2e1
or later with the updated script. The earlier script at 5c437f3
targets the 27940 version.
