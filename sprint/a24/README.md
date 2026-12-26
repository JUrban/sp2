# Referee audit of the slit argument

**Verdict.** I found no gap in the [slit theorem](../a14/slit.md) of
`bcf1064` or its finite-set and packing consequences added in `b50084f`.
This includes the crossing statement for real $m\to\infty$. The packing
claims use the stated **weighted** packet bounds as inputs. I checked the
reduction to their hypotheses, without auditing their proofs. I checked
the portions of [Astra 12](../a12/descent.md) at `401462f` and
[Peng–Wu](../../papers/pengwu-sprint.txt) needed for this argument.
The slit argument uses no lattice-specific cancellation or dual zero atom.

[check.py](check.py) independently verifies the numerical estimates by
rational inequalities, including those for descent. Run from the repository
root with

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 16 venv/bin/python sprint/a24/check.py
```

The script brackets $\pi$ by Machin's identity with alternating remainders.
For positive exponentials it sums through degree 96 and majorizes the
remaining tail by a geometric series starting at degree 97. All proof
comparisons use fractions, including the upper bound $.69315$ for $\log 2$.
Below are the analytic checks and reductions to endpoint inequalities.
The labels (1)–(8) refer to the slit theorem.

## Crossing and unperturbed estimates

* In Peng–Wu §§1–3 the positive transforms are holomorphic by local
  domination. Real crossing therefore extends to the right half-plane.
  In the enlarged strip $Z$ is nonvanishing with $\Re Z>0$ (verified
  below), so $D(w)-D(1-w)=\log Z(w)$ uses the right-half-plane
  logarithm throughout. Thus fractional $m$ introduces no phase ambiguity.
  The identity for $H$ subtracts the primal constant. On the real axis
  the resulting factor is exactly $R(1/Z(u))$.
* On $[-1/2,3/2]$ in real part the removable values at 0 and 1 cause
  no difficulty. The boundary bounds $3,7$ for $Z,D'$ follow from
  $|\cot(Tw)|=1$, $|\sin\pi w|=\cosh\pi y$ and vertical infinity.
  Cauchy with radius $.4$ gives all derivative constants through order 3.
  The two edge formulas for $Z$ give $\Re Z'>0$ and $\Im Z'>0$
  on the upper open half-strip by the harmonic minimum principle,
  since $Z'\to0$ uniformly at vertical infinity. On the left this uses
  $1+y^2\le\sinh(\pi y)/(\pi y)<(1+y^2)/(1-y^2)$ for $0<y<1$,
  from the first two coefficients and decreasing nonconstant coefficients
  below 2. On real $[0,1]$ one obtains $Z''\ge0$ by taking the limit
  of $\Im Z'(s+iy)/y$. Hence $p\le Z'\le T$. Extension to $s\ge-10^{-4}$
  on the left preserves $Z,Z'>1/2$ by the derivative bounds.
* On the vertical edges up to height 2 the respective lower bounds on
  $\Re Z'$ are $p/25$ and $T/\cosh^2\pi$, both above $.01$.
  The harmonic cosine-times-cosh comparison in Astra 12 therefore
  gives $\Re Z'\ge1/200$ to height 1. For $v=1-s$ and $0\le s\le1$,
  $\Im P(s+iy)$ there is bounded below for $0<y\le1$ by
  $vy(5y^2+2v^2)/(11y^2+5v^2)\ge.4vy$. The numerator uses
  $1-\cos t\ge2t^2/\pi^2$ on $[0,\pi]$ integrated to $\pi v$.
  The identity for $\Re P-P(s)$ gives a nonnegative second term in
  $\Im((P-P(s))Z')$ at every positive height. Hence the unperturbed
  drop has derivative at least $vy/500$ to height 1 and stays above
  $v/1000$ thereafter. For $-10^{-4}\le s<0$, comparison with
  $\log(1+y^2)/2$ costs $164|s|y$ in the derivative to height 1
  (integrate $D'''$ on the rectangle and use $|P(s)|\le2|s|$),
  and $26|s|$ in value above height 1. The same lower bounds hold.
* For $v<1/20$ the unperturbed drop at height 1 is at least
  $1/18-9v^2$. Indeed the value at $s=1$ exceeds $1/18$ by
  $-\log u-1+u\ge(1-u)^2/2$ at $u=p\tanh T<2/3$.
  The displacement on the real axis gives a nonnegative contribution
  by $D'\le1$. The change in $P$ costs at most $v^2$ and the
  horizontal integral on the upper side costs at most $8v^2$ by
  $0\le\Im P(r+i)\le2(1-r)$ and $\Re P(r+i)\ge P(s)$ for $r\ge s$.
  This verifies the extra $1/20000$ tail bound.
* Peng–Wu Proposition 2 applies to the actual normalized pair. In its
  proof the unperturbed kernel lower bound on $[0,u/C]$ needs only
  $u/C<p$ fixed. The scaled crossing formula follows by evaluating
  at $Z/C$, and its nonconstant term on the left loses no power of $C$
  since the factor $C^m$ cancels $(C\Re Z(1-w))^{-m}$ there.
  The uniform tail estimate (31) uses $a^m G(a)\le2$ for $a\le1$
  and $ae^{1-a}\le1$ otherwise after restricting to $x\ge1$.
  Positivity below $u$ then gives (36) of that paper. On a descending
  mesh of width $h$, $C=(u+h)/p$ gives $0<p-x/C\le2h$ on
  $[u-h,u]$. The loss in rate is $O(h^{3/2})$ per step by (25).
  The grid is fixed during the $m$ limit, then refined. This bounds
  the mass on $[p,1]$ at rate zero. One last step with $u=p$ and
  fixed $C>1$, followed by $C\downarrow1$, gives the other term
  of (30) since $B(x/C)\le B(x)$. This input has no dependence on the tilt.

## Slit and displaced boundary

The identity $u(z-i)=i(1-2Yt)/(1-it)$ for $u=-1/2+iY$ verifies the
midline formulas for $x$, the ratio and $|z-i|$. The derivative
of $\Re D+\log|u|$ is positive and its value at infinity is zero.
Thus the integral from $Y$ to infinity enters with a minus sign.
After division by $t$, an upper bound in (2) is
$$
 -p+(2Y+p)t^2+t/2+2Y^2t/(1-2Yt).
$$
All positive terms decrease for $Y\ge3.7$, and the result at $3.7$
is less than $-.636370$.

The only preimages of the square-root cut are the specified two rays.
For $j=AU/c$ one has $j^2=(1-r)/(1+r)$ with $\Re r\ge0$ and
$\Re(2j/(1+j^2))=2(1+|j|^2)\Re j/|1+j^2|^2$. These verify the
modulus and sign claims. On either bank $r$ is purely imaginary
and $\Re U=c/\cosh\pi Y$. The rational term in $h$ has nonpositive
real part throughout the strip. On the slit the linear term contributes
at most $-.001b$, so (1) gives (3) on both sides and both rays by
conjugation. In particular (3) is uniform out to infinite height.

For heights through 1, $|r|\ge1-144/A^2$ by rationalization and
$|r'|\le144\pi/(A^2|r|)$. Differentiating $U'$ therefore gives
$|U''|<40b$. The rational term has derivative bounds
$60b^{3/2},1200b$ by distance $.1\sqrt b$ from its pole, with the
second below $b$ for $\Re w\ge.5$. This yields the stated two bounds
on real $h'$ by integration from 0 for the lower bound.

For $J_t$ the second normal derivative at $t=0$ equals its Laplacian
since $J_0$ vanishes identically. Harmonicity of $a_t$ gives
$\Delta J=|Z'|^2/a_t^2$. At zero displacement this equals
$u^2/y^2+(1-u)^2\le1$ exactly when $0\le u\le2y^2/(1+y^2)$,
with $u=1-\pi y/\sinh\pi y$. The series comparison above proves this
for $|y|<1$, and $u\le1$ suffices outside. The value at zero is by
continuity. Peng–Wu (66) also gives the zero first normal derivative.

For $|y|\le2$, $a_t>.48$ by the derivative bound on $Z$. For $y\ge2$
the radius $.4$ circle estimate for $y|Z-i|$ is at most
$1.25+3(y+1.25)e^{-\pi(y-.4)}<2$, largest at the lower endpoint.
Hence $|Z'|\le5/y$, $a_t\ge.98/y$, and Cauchy through order 3
gives the claimed ratios $17,80,625$ after combining the two ranges.
Reflection gives positivity on the opposite displaced band.
On $0\le\Re w\le1$ use $\Re Z'>0$ and the left edge.
These bounds and $|Z|\le3$ also give polynomial bounds for the
reciprocals of the real parts of $Z$ and $1/Z$. The third derivative
bound for $J$ is $14619<15000$, so Taylor costs at most
$2b^2+20000b^3$ in (4).

For $|y|\ge.3\sqrt b$ the rational penalty is at least $5.4b^2$.
Below that height integrate $U'$ from the imaginary axis for a penalty
of at least $1.999b^2$. The lower bound for $q_0a_d$ follows from
$a_d\ge T(1+d)-19(d^2+y^2)$. The tangent line to the convex $I_+$
at $1+1.009b$ gives the claimed lower bound, even if $q_0a_d<1$,
since the slope is at most $1.009b$. The rational penalty is at least
$60by^2$. Thus the constant in units of $b^2$ is at most
$2.00002-1.999-.508=-.50698$, sufficient for (5).

## Saddles, shifts and reconstruction

The descent estimate uses $h''$ only through height 1 and real-part
differences up to height 3.5. This local version covers $s=1/2$.
Above height 1 the rational term is favorable since
$\Re(z/(a+z))$ with $a>0$, $\Re z\ge0$ is smallest at zero height.
The derivative loss is at most $(M_2+76M_1)y$, and the value loss
at most $M_0+12M_1$. With the proposed constants the tight branch
near 1 reduces to $117.76\sqrt b\le.003$. The curvature statement
follows by passing to $y=0$ in the derivative bound. Then $X$ increases,
with opposite signs at $-d,0$, and the lower bound for $F(s_0)/b^2$
after completing the square is
$$
 -(.997)^2/2-2(1.00001-.997)-120b>-.504.
$$
This gives (6) on the real saddle interval, which contains $[-b,3/4]$.

The small-$v$ integral for $p-P(1-v)$ yields coefficients between
$.99\pi/6$ and $\pi/(6\cdot.99)$. It applies up to $2r_*$.
With $Z'(1-r_*)>1$ this gives $p-r_*^2\le x_*<p$, and
$P(1-2r_*)<x_*$. Thus $E(x)\le2r_*^3/x_*<4r_*^3<.0016b$
for $x_*\le x\le p$. The pointwise maximization in $a_0>0$ gives
$(ex)^{-m}=e^{-mB(x)+mE(x)}$ there. Using Peng–Wu (30), (31) as
stated covers the entire high tail without any sign information.
The right-edge cost $-.002b$ leaves $-.0004b$ in (7).
Both this and the bank rate $-.001b$ are strictly below $C$.

For $|y|\ge3.5$, both summands bounding $|\Re D'|$ decrease with
$|y|$, giving $\Re D\le-\log(3.5)+.084(1+d)<-1.15$.
Consequently the central horizontal connectors and the original right
tails have phase below $-1.14$, uniformly separated from the low saddle
values above $-1.01$. The individual low kernels move only through this
central rectangle, which has positive distance from the slits. On the
shifted vertical the drop yields an integrable Gaussian majorant after
rescaling by $\sqrt m$ near the saddle and uniform exponential decay
outside height 1. The third derivative is uniformly bounded there for
fixed $b$. With $dw=i\,dy$ the coefficient is positive, uniformly
bounded below after removing the exponential and $m^{-1/2}$ by
compactness. Conjugation makes the original kernel real.

For $H$, take positive boundary orientation with the right edge upward.
At fixed height $>Y_0$ and fixed $m$ the two notches shrink with bounded
integrand even at the tips. Each slit contributes both banks in opposite
orientations. Bound their absolute integrals separately. Taking the height
to infinity next is justified by $W$, bounded $\Re h$, the horizontal
$D'$ bound and polynomial growth for fixed $m$ from the real-part
bounds above. Fubini on the original right edge costs at most
$a_0^mG(a_0)\le1+T^m$ apart from $W$ and the favorable tilt.
Thus the low kernel integral is bounded by the left edge, the banks,
the subtracted term and the absolute high tail. Its uniform lower
bound gives (8) with only a polynomial loss.

In Cauchy's formula the original boundary distances from $u$ are at
least $\min(b,1/4,Y_0)$. For the low part, the $\pm1/m$ displacements
are eventually inside the central rectangle, with distance at least
$1/m$ from the pole. The phase changes by $O(1/m)$ uniformly by
compactness. The piecewise measurable choice yields a positive residue
exactly for $s_x<u$. At equality the shifted line is to the right, and
its full contribution is in the $O(m)$ times saddle-value bound.
Equation (8) bounds the integrated errors. The residue is controlled by the
same estimate since $x\ge0$ and $Z$ increases. Division by
$W(u)e^{mF(u)}$ therefore gives rate at most $C-F(s_0)\le-.002b^2$.
Taylor at 1 gives $q_0Z(1+b)>1+.009b$ and $Z(3/4)>1$ by monotonicity.
The real gap estimate on the upper tail and monotonicity of $G$ on
the lower tail then contradict $\sup R=1$. All limits here hold with
$Y_0$ fixed. No dimension threshold uniform in $Y_0$ is required.

## Packing consequence

Maximizing jointly in weights and scale gives $M=1$ for every vector
on the dilated set. The maximizing vector supplies the normalized
crossing pair by Fourier inversion. At the putative gap $q\ge q_0$,
$q>.6366$, and the two choices of $Y_0$ give the required packet ratios.
The diagonal after weighting costs at most one. A constant or polynomial
packet prefactor therefore gives (1) uniformly, including arbitrarily
small positive real parts. This excludes every violating sequence and
undoing dilation gives the stated operator bound.

For fixed dimension and $t>0$, take the growing boxes with equal unit
weights per point, dividing the quadratic form by the number of points.
Each translate has relative multiplicity tending to one and bounded by
one, so Gaussian summability gives the per-center limit. Taking $t$ to
zero after that limit recovers the periodic center density via the dual
zero atom. Peng–Wu §8 then gives
$\limsup \Delta_n^{1/m}\le e(1-.99b)/(2\pi)$ by Stirling and periodic
approximation. The gain is at least $.99b/(2\log 2)$, exceeding
$1.50\cdot10^{-11}$ at $4.023$ and $2.71\cdot10^{-12}$ at $4.295$.
