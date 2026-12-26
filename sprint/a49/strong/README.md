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
