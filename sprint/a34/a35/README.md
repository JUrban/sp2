# Audit of the three-row construction

I found no correctness issue in the graph, radial tests, or interpolation
for the [Astra 35 certificates](../../a35/README.md) at commit
`37322d3`. The two independent scripts here test inputs and representative
bounds. A full numerical replay is separate.

## Analytic checks

* In a three-row graph $n\ge8$ meets the stable range. The zero final
  coordinates ensure the real multiplicity-one hypotheses as in
  [the principal-minor derivation](../casimir.md). A directed edge
  probability is the residue of the principal-minor quotient. With
  doubled eigenvalues, its squared symmetric weight is the product of
  the two residues. This gives the factors and orientation in check.py.
  In particular the factor $(x+2-R)$ comes from the reverse transition.
  The Weyl product splits into the three harmonic dimensions with the
  indicated pair corrections.
* A downward probability in direction $a$ is at most
  $(X_a-R)/(2X_a)$ by interlacing. Summing gives at most
  $(i+j+h+3)/(n-6)$. Under the stated restriction the proof
  [for arbitrary vectors](../blocks.md) applies, and the gain lower
  bound at dimension 2000 is greater than 1.88506339.
* The affine interpolation differentiates the logarithm of each edge
  through five numerator and six denominator factors in its square.
  All shifts used in the dimension cost are at least $-7$.
  For logarithmic interpolation in $x=n-7$, the numerator harmonics
  dominate the denominator shifts because $i\ge k$, $j\ge m$. Reserving
  shifts $i+4,k+3$ uses $k\ge2$ and cancels the adverse pair terms.
  For the scaled edge, the nonnegative decomposition of $U$ is valid
  even for $a=3$. In the reverse pairing the doubled step needs convexity
  of $x/(x+c)$ in $c$, since $B_r\ge C_{r+1}+1$ only gives the midpoint
  in that case. The scalar conditions then give $U'+U^2\le0$.
* Full-graph multiplication by $t$ follows from the mass-one identity
  on the stabilizer copies. Applying the positive Casimir to $tK_v$
  gives the sign $D=(JC-CJ)/2$. The weight derivative is
  $-(n-3)t/(2(1-t^2))$ for the log square root. Consequently
  $((1-t^2)f_v)'=f_{(D-J)v}$. Endpoints are harmless since the
  unweighted matrix functions and angle derivatives are bounded and
  $n\ge8$. The Hardy supersolution has $P(1)=133/256$,
  $P'(1)=-162/256$. Substituting it into the differential inequality
  yields $-9q^2/1024-135q^2(1-q)/256$. The two half-line boundary
  terms combined are less than $10\|U(0)\|^2/a$.
* The annulus substitution gives $e^{-x}$ since the radial Jacobian
  brings the exponent to $n-1$. The density multiplier uses the exact
  first moment and an upper bound on the second moment. The cutoff tests
  discard only nonpositive contributions. On the active negative branch
  the derivative of $H$ is bounded below by $P(5P-4)\ge-4/5$.
  This accounts for $2E/(5N)$ in the integrated sign bound. The
  absolute odd moments require the split at $v_0$ when $v_0>0$.
* The sparse action counts each internal undirected edge once and retains
  all external edges, including when a signed input has a zero component.
  Its two output scalings differ by a factor two. Only the support and
  its first two neighborhoods matter for the double commutator actions.
  Entrywise domination on this restricted domain justifies the operator
  norm corrections. The interpolation loss of a product of two matrix
  actions uses $t(1-t)\le1/4$. The relative estimate
  $J(n)\ge(1-\eta)[\bar J]$ gives a componentwise supersolution on
  nonnegative $v$. Signed vectors use the norm bounds instead.

## Interval and replication checks

In blocks.py the log costs and curvature bounds are rounded upward,
the log Rayleigh values downward. The directed tests validate the
inequality after conversion to Arb. The sharper formula uses positive
interpolation coefficients. In radial_blocks.py the tests on the
sign majorant use the union of the actual endpoint angles followed by
the common factor $1-\eta$, together with the whole dimension interval.
The printed upper bounds use wider saved intervals checked to contain
the computed scalars. Only containment is needed since the sign test
concerns the actual witness. Final decimal formatting has an explicit
strict Arb comparison against the printed endpoint. The proposals use
floating point but the certificates start from the resulting integers.

I checked that the supplied cutoffs $T$ are integers. This matters since
radial.py forms $T^2$ and $(T+1)^2$ before promotion to Arb. The verifier now has
an explicit integer type check. The saved decimals for the
block proof data, singleton endpoints and radial displacements are strings.

[inputs.py](inputs.py) checks the block ranges and input conventions,
and tests the scalar logarithmic interpolation conditions with exact
rationals. It passed all 170 logarithmic blocks, 398 radial blocks,
26 singleton witnesses and the 62,537 dimension indices. The counts
refer to the snapshot named above.

[direct.py](direct.py) uses the same proposal routines and recomputes
selected estimates with 250-bit unfloored edges from principal-minor
residues, direct Casimir differences, integer harmonic dimensions and
Arb's incomplete gamma function. [The sample log](direct.log) covers
singletons at 3000 and 14000, radial block interiors at 3006 and 14049,
and logarithmic interpolation at 14035. All checks passed. The log shows
direct evaluations inside the published endpoints, with interval radii.
They are diagnostic quantities.

After building the Astra 35 helper, run from the project root.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 6 venv/bin/python -B sprint/a34/a35/inputs.py
taskset -c 6 venv/bin/python -B sprint/a34/a35/direct.py
```

## Later interpolation revision

I rechecked the transition from `5cc6d55` to `37322d3`. The latter
uses logarithmic cost interpolation also in the radial blocks.
Its angular estimates remain affine in the original dimension variable.
The stored last interval encloses $(\max\sum_i u_i+9)/(l-7)^2$.
The new scalar test thus implies the cost convexity threshold, including
the two-row case with $m=0$.

The [general pair-count identity](../../a35/longer.md) also checks out.
In the infinite series for $t>1$, the omitted tail for row $i$ reduces
by geometric summation to the finite harmonic shifts after subtracting
the lower-index terms. For a fixed negative sum $-k$, each missing
negative integer $-h$ can destroy at most one unordered pair with that
sum, and then $h<k$. Missing negative partners of newly added integers
have $h\ge k$, so the two counts use disjoint removals. This proves
nonnegative multiplicities. Moving all rows upward can only increase
the number of pair sums above a threshold. The resulting sorted
matching therefore controls the dimension quotient even with the
stabilizer shift of $-1$. The numerical sample in direct.log is the
one recomputed after this revision.

## Update through cdae7e9

I reviewed all formula, data, and checker changes since `37322d3`.
I found no correctness issue. The changes to three-row radial projection
use a second lower bound for the scalar Rayleigh quotient. Here is why
it applies, including with the saved interval conventions.

1. For a fixed integer witness, $v^T Jv$ uses only edges with both ends
   in the support. All edges touching the support still enter the angular
   actions. The scaled-chord proof can therefore use the support alone
   even though the derivative proofs work on the larger graph. The raw
   lower endpoint values $a,b$ of the Rayleigh quotients use
   nonnegative $v$ and floors of the symmetric weights. They apply at
   the two endpoints without any loss from interpolation.
2. Write $L=l-7$, $H=h-7$, $x=n-7$, and $M=\max(i+j+h_{\rm row})+9$.
   The final stored interval times $L^2$ encloses $M$. The two derivative
   pairings in the three-row proof give
   $U'\le-\gamma U$ and $0\le U\le\gamma$ for
   $U=d\log(\sqrt{x}J_e)/d\log x$. In particular the row-1 estimate
   uses the increasing function
   $(2A+1)/(L+2A+1)-A/(2(H+A))$ on $0\le A\le M$.
   Its derivative is nonnegative since $L+2A+1\le2(L+A)$ and
   $H/(H+A)^2\le L/(L+A)^2$. Replacing $M$ by its certified upper
   endpoint only tightens the scalar hypotheses. The resulting
   concavity of $\sqrt{x}J_e$ in $\log x$ is preserved by nonnegative
   combinations, giving the lower bound
   $$
   (1-\beta)\sqrt{L/x}\,a+\beta\sqrt{H/x}\,b,
   \qquad \beta=\log(x/L)/\log(H/L).
   $$
3. Taking the maximum with the earlier lower bound preserves the
   inequality. Neither the componentwise supersolution nor the radial
   sign test depends on this maximum. They still use
   $s=(1-\eta)[s_i]$ and ordinary interpolation in $n$. In the density
   expression the maximum changes only the lower bound on
   $\lambda-s>0$. The separate annulus computation and constant
   projection in the expanded radial proof also check out. In particular
   the axial Jacobian is $r_1r_2/(d_0\rho)$, giving exponent $n-1$
   on each radius after the logarithmic substitution.

[Independent scalar checks](check_new.py) passed the cap inequalities
on all 429 radial blocks. In the 7,001 dimensions from 14000 through
21000 the chord lower endpoint consistently beat the affine lower
endpoint. For all 6,997 selected three-row radial block entries I took
the upper log cost and separate angle endpoints from the boxes, then
bounded the numerator at $s_{\min}$ and the denominator at $s_{\max}$.
Each resulting bound was below the printed endpoint. The four remaining
dimensions there use singletons. This check is conditional on the
endpoint witnesses and angular tests, which the lead replays separately.

[Direct samples](spot_new.py) also checked the chord against unfloored
residue-based actions at dimensions 14049 and 20931, including the new
last block with stabilizer second row 6. The true Rayleigh quotients
exceeded even the chords formed with the upper ends of the stored boxes
by more than $3\times10^{-7}$ at these interior points. See
[the sample log](spot_new.log).

The comparison file matches the blob in commit `de9e87b`. Exact
rational comparison confirms a factor above 1.76 for all 62,537
printed entries, with minimum approximately 1.76559246 at dimension
3157 and maximum approximately 555.69042 at dimension 65536.
[The scalar log](check_new.log) records the counts. The new
single-dimension replay checks the matching source record and printed
endpoint.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 6 venv/bin/python -B sprint/a34/a35/check_new.py
taskset -c 6 venv/bin/python -B sprint/a34/a35/spot_new.py
```
