# Audit of the uniform correction in all dimensions

I found **no mathematical gap** in [a57/strong](../../a57/strong/README.md)
through `4388595`. I checked the middle proof and the implementation
against each other. The full interval replay for that part is the
one in [the source directory](../../a57/strong/replay.log).
At the ends I also give alternate checks with fewer inputs. These use
the same [Casimir identities](../../a34/casimir.md),
[radial theorem](../../a34/blocks.md) and [scaled graph
estimates](../graph/README.md). For the infinite tail I checked the
handoff to a55, taking its effective crossing and operator estimates as
input. [a52](../../a52/lower/audit.md) provides a separate review of
the underlying complex analysis.

## Dimensions 65,537 through 99,999,999

Here are details of my review of [proof.md](../../a57/strong/proof.md),
[enclose.py](../../a57/strong/enclose.py) and
[ramp.py](../../a57/strong/ramp.py).

**Sampling and support.** The shifted lattice identity applies to each
continuous coordinate of every vertex and midpoint. For fixed $x$, the
two shifts in one coordinate have probabilities $1-z,z$ at $z,z-1$.
Fixing the midpoint before taking this conditional expectation keeps
the overlap independent of those shifts. In the discrete direction
there is one less integral and no random shift. The sum of squares
is one, and integrating $x_1$ first still gives $1/u_1$ for the
expected norm. Under norm weighting, zero-norm samples have no mass.
The longitudinal profile can have a different mean after perturbation.
The arguments use its support, with $\tau=LT_0$ the original center,
and require no centering of $x_p$ or $x_1$.

The interval tests concern the actual unshifted labels divided by $m$.
They imply strict interlacing even at the extreme shifts. For $i\le j$
the shifted ambient length at a retained edge exceeds $mb_j+1$,
since the ambient offset $d_i$ exceeds $f_j$ by at least $1/2$.
The analogous reverse order holds for $i>j$. Thus the stabilizer
replacements with variance $1/4$ or zero have the required signs.
At $\lambda_p=0$ the forbidden decreasing probability vanishes
by cancellation in the principal minor. The increasing edge
prefactor stays positive, and the same midpoint lower bound works.

One wording qualification concerns the sentence about both square
root arguments being at most one in absolute value. This applies to
the continuous directions. For a discrete edge, $|(j+1)/\alpha-1|$
can be greater than one. The proof immediately prescribes the exact
square root there. The code skips $R_8$ in that direction and puts
the exact factor in `Last.pairs`. The remaining $R_4$ is safe because
$J<m$ by interlacing and the first-row cap. No numeric change is needed.

**Edge polynomials.** Conditional independence allows the stabilizer
numerator and the reciprocal denominator to be averaged separately
after fixing $x,\eta_i$. Jensen applies on the strict chamber. In the
function `denom`, multiplying a reciprocal linear factor into an old
series $p$ gives $q_k=p_k-zq_{k-1}$ in homogeneous degree $k$.
The increasing degree loop implements precisely this recurrence.
The exponential integral argument gives a lower bound through odd
degree three, including where it is negative. The remaining factors
are bounded below by nonnegative polynomials. Replacing them when
the denominator bound is negative is justified directly by positivity
of the original integrand.

The generating polynomials in `Moment.product` implement the expansion
of $x_1/m$ excluding the active transverse coordinate. That coordinate
is restored in `term` with its possible extra powers coming from $x_1$.
For even powers of the shift, subtracting $1/8$ before integrating
an odd transverse monomial is valid by evenness of the transverse
overlap. The third signed moment is bounded by $1/(6\sqrt3)<1/8$
and the fourth by $1/12$. The supremum estimate for $\eta_1$ can use
the original support since both endpoints of each contributing edge
are in it. The polynomial used in the active discrete direction has
the exact finite signed moments, including the square root just once.
The separate constant term in `angular` is
$c_0 M_{\rm trans} M_{\rm long}-(1-2K_0 q^2)$
with $q=u_i/(2L)$, which explains the sign of the residual.

**Longitudinal perturbation.** The piecewise linear addition $r$ can
be reconstructed from its positive knots alone, since it is zero
together with its slope beyond the final knot. With $d$ the overlap
length and $u=(x-d)(z-d)$, $v=x+z-2d$, the first moment of two
ramps is $ud^2/2+vd^3/6+d^4/12$ by changing variables to $d-t$.
In the cross terms the moments computed relative to $t+h$ and $t-h$
become midpoint moments by the opposite shifts $-h/2$ and $h/2$.
For degrees at least two the absolute perturbation cost before
normalization is bounded by
$T_0^k\int_0^G(2t+h+1)\,dt=G(G+h+1)T_0^k$.
The denominator in the change to the mass is the perturbed norm
$D$, and the numerator subtracts $(D-D_*)M_0$ as required.

**Dimension.** Cancelling the pair denominators in Weyl's formula
leaves half-integer-centered gamma quotients for the ambient rows
and integer-centered ones for the stabilizer. After Stirling, the
powers from the pair and linear factors give $m^{p^2-(p-1)^2}$.
The gamma quotients give $m^{m-(p-1)}e^{-m}$ after extraction of
entropy and of the $\sqrt A$ factors. The product is $m^{m+p}e^{-m}$.
The gamma denominators in the two products cancel to
$\Gamma(m+1)\prod_{i=0}^{p-1}(m+2i+1)$ in the denominator of the
ratio. The upper error for one ambient row is
$R(X_i)-R(2X_i)$ with $R$ the Stirling remainder. For the discrete
row the code keeps that error exactly. Taylor applied to each
negative logarithm of the stabilizer prefactor has the stated sign,
with linear variance bounds $1/4$ per row and $1/2$ per pair.

Convexity of $1/A$ gives the curvature evaluation at one third of
the displacement. The terms linear in the common sample shift can
be removed before taking the logarithm and have zero weighted mean.
The remaining exponent of the dimension sum uses half these log
costs. Hoeffding then contributes $x_i^2/(32(B_i')^2)$ to the
exponent for a continuous coordinate. The coefficient uses the
conditional range length one.

**Dimension sum.** Jensen on $S/N$ gives
$2\log(u_1\mathbb E S)+\log\sup N$. The Fourier variation bound
includes the interior derivative jumps of $g^2$, at most
$2\sum_y|a_y|(y+1)$, while the two outer endpoints contribute zero
because $g$ vanishes there. Each continuous transverse integral
contributes a factor $\sqrt{w_i}$, accounted for by $\log w_i$
together with the norm correction. The first-coordinate exponential
bound $1-Y^2+Y^4/2$ is positive everywhere. This justifies extending
the longitudinal measure with $t+r(t)$ beyond its original support.
With factorial denominators, the moment combination is
$M_0-2M_2+12M_4$. The independent bound $M_0$ can be used after
integration by taking the smaller of the two upper endpoints.

For the Gaussian rule, the ellipse lies in $|z|\le5/4$ and the
argument of $A$ has positive real part at least the checked lower
bound. Hence the lower bound on $|m A|$ holds throughout the
ellipse. Summing both Laurent tails costs $4M'2^{-96}$ before
multiplication by the total mass four for the two integration rules.
The script adds the resulting radius before rescaling by the
moment powers.

**Block assembly.** For $t=a_p$ the log derivative of $F_i$ with
$i<p$ is $-1/(t-a_i)-1/(1+t+a_i)$. This gives the negative sum
in the derivative of $\sum_iF_i$ in `score`. Since the midpoint
parameter lies inside the varying interval, the interval mean value
estimate is valid. The angular derivative cost scales by
$(n/m)^{2/3}$ and the angular remainder by $n/m$ before division
of that remainder by $n^{1/3}$. The recursive intervals include
both endpoints, splitting into adjacent integer intervals, and the
log correction is largest at the left endpoint since $n>e^3$.

## An independent bridge through dimension 65,536

Use the [universal radial gain](../../a34/blocks.md) $1.88$ for
all $n\ge1000$ in this bridge. The proof applies with three rows
since it uses only the graph identities and the spectral estimate.
The latter follows as in [a35](../../a35/blocks.md) by pairing each
numerator factor with a denominator factor in the decreasing
probability for row $a$. The pairing uses index $r$ if $r<a$ and
$r+1$ otherwise. Interlacing then bounds the total decreasing
probability by $(i+j+h+3)/(n-6)\le1/3$. The positive test vector
$2^{-(i+j+h)/2}$ gives spectral radius at most $2\sqrt2/3<.95$.
For $q$ a lower bound for the Rayleigh quotient and
$s=q-2(1-q)/n$ this proves
$$
 \log\Delta_n\le\log P+\log((n+2)/3.76)
               +\tfrac n2\log((1-s)/2).
$$
The bound decreases with $q$.

[ends.py](ends.py) starts with the trivial and Blichfeldt inequalities.
Where needed for $90\le n<3000$, it uses the proposed integer
weights from a57. Appending a zero to both labels leaves the
representations unchanged, so the three-row dimension and transition
checker applies. Below $1000$ it uses the ordinary projection
denominator $1-\max(0,2s-1)^n$ in place of $1.88$, with $0<s<1$.

For $3000\le n\le65536$, [bridge.py](bridge.py) takes only the
primary nonnegative integer vectors $v$ and the block and label
parameters from a35. It uses the first 371 blocks of
[radial_blocks](../../a35/radial_blocks.jsonl) through 13999
and all 170 [blocks](../../a35/blocks.jsonl) thereafter. It uses
neither the CSV nor any numerical inequalities in the stored proofs.
The signed auxiliary vectors and the separate Hardy, radial sign
and operator perturbation tests are unnecessary for the three
correction bounds.

At each block endpoint the checker forms harmonic dimensions as
differences of binomial coefficients. Each pair correction uses
the ratio of the two squared-length differences in the Weyl product.
For the Rayleigh quotient the exact product of opposite transitions
is square-rooted down to multiples of $2^{-50}$. The chord check
from [a35](../../a35/blocks.md) applies as follows.

* Set $x=n-7$, $z=\log x$, $L\le x\le H$ and
  $M=\max(i+j+h)+9$. The dimension ratio is log convex in $z$
  by the [pair-counting argument](../../a35/longer.md). In that
  argument the negative pair sums lost at a specified total $-k$
  use distinct removed integers $-h$ with $h<k$. The missing
  partners of inserted nonnegative integers use distinct removals
  with $h\ge k$. This proves nonnegativity of the multiplicities.
  Termwise comparison of ordered shifted rows then pairs denominator
  factors with numerator factors of at least as large a shift.
  The log curvature of each $x+c$ is $xc/(x+c)^2$, increasing
  in $c$ over $0\le c\le2M<L$. Positive sums preserve the needed
  log convexity, giving the upper chord for $\log P$.
* For an edge let $U$ be the log derivative of $\sqrt x J_e$ in
  $z$, with the notation $A_*,B_r,C_r,d_r$ of a35. Its first
  pairing expresses $U$ as a nonnegative sum of differences
  $X_v-X_w$, where $X_c=x/(x+c)$ and $0\le v\le w\le2M$.
  Each such difference has derivative equal to itself times
  $1-X_v-X_w\le-(L-2M)/(L+2M)$. For the upper bound on $U$ the
  second pairing uses $B_r\ge C_{r+1}+1$ and convexity of $X_c$
  in $c$. The remaining term gives $M/(L+M)$ in directions 2 and
  3 and at most
  $(2M+1)/(L+2M+1)-M/(2(H+M))$ in direction 1. In the last
  case the expression increases up to $M$ by
  $H/(H+M)^2\le L/(L+M)^2$ and the same inequality at any
  smaller nonnegative argument. Both bounds are checked below
  $(L-2M)/(L+2M)$. Thus $U'+U^2\le0$, proving concavity of
  $\sqrt xJ_e$ in $z$. Summing gives the lower chord for
  $\sqrt x q$ of the fixed trial. Directed endpoint rounding
  preserves both chords.

## From 100 million onward

The previously [verified scaled table](../graph/scaled.py) gives
conservative $r,c,b$ for each of the last four samples with no extra
log term. With $y=n^{1/3}$ and $\epsilon=\gamma-r\log 2$ the error
after subtracting a target $C y-t\log n$ is bounded above by
$$
 \epsilon y^3+(c-C)y+b+3t\log y.
$$
Its second derivative is $(6\epsilon n-3t)/y^2$. The endpoint test
in [ends.py](ends.py) uses these rounded table entries, checking
$6\epsilon n>1$ starting at the left endpoint. The intervals adjoin
and reach $2\cdot10^{12}$.

For even $n=2m\ge 2\cdot10^{12}$ only the classical row of
[a55/product](../../a55/product.md) is needed. The exponent in
natural units is at least $\gamma+(1-\eta)b/2$. Here
$\tau=mb^2$ increases and $(3.35+\tfrac12\log\tau)/\tau$
decreases over $\tau\ge4.45$. Hence a positive gain at the first
point suffices. The input to the [crossing theorem](../../a55/crossing.md)
comes from the ratio threshold $2.084$ and $q_0>.6366$ for
the classical packet. On the bank, $Z$ is on the unit circle with
$\Im Z/\Re Z>2.084$, so $|Z-i|<1$. Removing the diagonal after
joint normalization costs at most one, and $10^4+1<m^2$.

There is also a shorter handoff avoiding the harmonic quadrature.
Keep $Y_0=2.18727$, choose $c=.313$ and use the explicit
[elementary bank](../../a41/slit.md). The script checks
$C_-(Y_0)>c$, the same ratio $>2.084$, $\tau>4.45$ and
$\eta<.94$ at $m=10^{12}$. The lower bound
$q_0\ge(2/\pi)(1-b)>.6366$ holds throughout. These are sufficient
for the same packet and crossing conclusions.

For odd $n$, stacking periodic packings one diameter apart multiplies
density by $V_{n+1}/(2V_n)$. A periodic approximation loses a
vanishing fraction as the repeat cell side tends to infinity after
selecting a high-count cell in increasingly large balls. The gamma
inequality $\Gamma(x+1/2)^2\le\Gamma(x)\Gamma(x+1)$ gives
$2V_n/V_{n+1}\le2\sqrt{(n/2+1)/\pi}<n$. The extra log cost is
less than $\log n<n^{1/3}$, valid at the first endpoint and then
by monotonicity of $\log n/n^{1/3}$. Since $1+t\le4/3$, all three
targets follow.

## Reproduction

Run from the root with assertions enabled and python-flint.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 10 venv/bin/python -B sprint/a49/strong/ends.py
taskset -c 10 venv/bin/python -B sprint/a49/strong/bridge.py
~~~

Both runs passed. The [bridge log](bridge.log) covers 9,760,229
vertices across 541 blocks. Its three largest checked coefficients
are approximately 2.802494, 2.836943 and 2.894360. The
[other checks](ends.log) cover $1\le n<3000$, four scaled profiles
and both tail handoffs. The small-dimension checker stops when one
trial proves all targets. At $n=398$ this leaves only about
$3.42\cdot10^{-6}$ of slack in the third coefficient. The tests
use Arb comparisons before conversion to floating point for display.
For the elementary tail alternative the lower bound on $C$ exceeds
$.3130743$, the ratio exceeds $2.0840051$, and the initial $\tau$
and $\eta$ are about $4.47104$ and $.922291$.
