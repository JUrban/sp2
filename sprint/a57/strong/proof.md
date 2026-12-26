# Averaging over the last row

This is the proof for [enclose.py](enclose.py). Begin with the
[single-type graph bound](../README.md), keeping its $m=n-2p-1$,
$d_i=p-i+1/2$, $f_j=p-j$, $A,H,h,a,b,F,Z,U,u$, and $L,\tau,P_0,I_0,T_0,K_0$.
Here $K_2=\int_0^1 (P_0'')^2/I_0$ uses ordinary differentiation on
the interior. All dimensions in this calculation exceed 10,000.
Write $X_i=\lambda_i+d_i$ and $Y_j=\mu_j+f_j$ for shifted lengths,
and write $X_i$ at the midpoint on an edge when estimating its weight.

Keep the triangular shifts $X_i=ma_i+x_i+\eta_i$ and independent
unbiased stabilizer rounding $Y_j=mb_j+\epsilon_j$. Retain the
longitudinal profile $\phi(\tau-u\cdot x)$ in $V$, with
$\tau=LT_0$. Use either of the following transverse profiles for $i\ge2$,
supported in $|x_i|\le w_i$. In the variable $z=x_i/w_i$ they are
$$
 \psi_i(x_i)=\frac1{\sqrt{w_i}}\begin{cases}
 \cos(\pi z/2)&d=0,\\
 (1-z^2)^d/\sqrt{\beta(2d,0)}&d\ge1,
 \end{cases}
 \qquad \beta(r,j)=\int_{-1}^1 |z|^j(1-z^2)^r\,dz.
$$
Here $d$ is the integer profile parameter supplied in the list
`shape`. Integration by parts gives
$\beta(0,j)=2/(j+1)$ and $\beta(r,j)=2r\beta(r-1,j)/(2r+j+1)$.

## A discrete final coordinate

There is a separate option for the final coordinate. Take
$\eta_p=0$, $\alpha=ma_p$, and sum over integers $j=\lambda_p$ from
0 to $J$. Then $x_p=j+1/2-\alpha$. Use a positive unit vector $v_j$
as the final transverse profile, in our case proportional to
$(c^j/j!)^{\nu/2}$. The shifted upper and lower bounds on all labels
include every such $j$. Allowing $\lambda_p=0$ in the graph inequality
is justified by the [Casimir calculation](../../a34/casimir.md).
The first-row spectral argument is unchanged since the probability
of decreasing a zero row vanishes.

In the notation of the earlier proof take
$B_i=w_i$ for $i\ge2$, using
$w_p=\max(\alpha-1/2,J+1/2-\alpha)$ as a bound in the discrete case.
Use $B_1=((1-T_0)L+\sum_{j\ge2}u_j w_j)/u_1$.
All the equalities $\mathbb E N=1/u_1$,
$\mathbb E_*\eta_i=\mathbb E_*\epsilon_j=0$ continue to hold,
where $\mathbb E_*$ has weight $u_1N$. Indeed the integral in
the last coordinate becomes a sum of squares. The value of
$\mathbb E_*x_p$ need not be zero.

## Edge lower bounds

Let $i$ be the edge direction. Use the measure $M_i$ of the earlier
proof, with counting measure in place of Lebesgue measure on the
discrete coordinate if present. At a discrete midpoint use
$x_p=j+1-\alpha$ and the product $v_jv_{j+1}$. The conditional shifts
given $x$ are still independent and centered by the triangular
sampling identity. Compute a lower bound for
$$
 \frac{\mathbb E[F_i(a+(x+\eta)/m,b+\epsilon/m)\mid x,\eta_i]}{F_i(a,b)}.
$$
Write $y=(x_i+\eta_i)/m$. For each stabilizer coordinate the numerator
ratio uses
$$
 1+\frac{(1+2a_i)y+y^2-\sigma_j^2/m^2}{A(a_i)-A(b_j)}
$$
exactly by independence, where $\sigma_j^2=\mathbb E\epsilon_j^2$.
In this formula replace $\sigma_j^2$ by $1/4$ if $i\le j$, and by
zero otherwise. The result is a nonnegative lower bound. Indeed,
when $i\le j$ the label checks imply $m(a_i+y)>mb_j+1$ at the
midpoint of a retained edge, so even the subtracted $1/(4m^2)$
leaves positive numerator. In the other case the two differences
are negative.

For $|z|\le1$ let $R_r(z)$ be the binomial polynomial for
$\sqrt{1+z}$ through degree $r-1$ with $r$ even, plus a monomial
of degree $r$ chosen to make $R_r(-1)=0$. This gives
$0\le R_r(z)\le\sqrt{1+z}$. Indeed all nonconstant terms of the
binomial series at $-1$ are nonpositive and their absolute values
sum to 1 by the limit from inside the disk. Hence the new monomial
bounds the tail below, and every term attains its minimum at $-1$.
For the square root factors use
$$
 R_8(y/a_i) R_4(y/(1+a_i)).
$$
The label checks bound both arguments in magnitude by 1. In the
discrete direction $i=p$, retain $\sqrt{1+y/a_p}=\sqrt{(j+1)/\alpha}$
exactly instead of using $R_8$.

For the reciprocal denominator product, each signed affine factor
is positive by strict interlacing. The reciprocal product is
log-convex, hence convex. Jensen's inequality sets $\eta_l=0$ for
$l\ne i$. The new factors in the denominator after normalization
are $1+z$ for the list of linear forms
$$
 z=\frac{2y}{1+2a_i},\qquad
 \frac{y-x_l/m}{a_i-a_l},\qquad
 \frac{y+x_l/m}{1+a_i+a_l}\qquad(l\ne i).
$$
Their reciprocal product is bounded below by the degree-three
Taylor polynomial in these forms. In fact it is the expectation
of $\exp(-\sum z_j E_j)$ for independent exponential variables
of mean 1. Use the global cubic lower bound for the exponential.
The resulting polynomial may be negative. Multiplication by
nonnegative lower bounds for the numerator is still valid, since
in that case the result is nonpositive.

## Moments

The verifier groups the product polynomial by monomials in
$x_l/m$ for $l\ne i$, retaining a polynomial in $y$ for each.
For each direction integrate these monomials against $M_i$ and
average over $\eta_i$. This uses the identity
$$
 \frac{x_1}{m}=\frac L{u_1m}(T_0-t/L)
             -\sum_{j\ge2}\frac{u_j}{u_1}\frac{x_j}{m},
 \qquad t=\tau-u\cdot x .
$$
Under $M_i$ the variables $t,x_2,\ldots,x_p$ factor. For powers of
a sum the code multiplies exponential moment polynomials, whose
degree-$k$ coefficients are moments divided by $k!$.

* For the longitudinal factor the exact $k$th moment of $T_0-t/L$
  is the polynomial in $q=u_i/(2L)$ given by
  $I_0^{-1}\int_q^{1-q}(T_0-s)^k P_0(s-q)P_0(s+q)\,ds$.
  It is formed over the rationals. For $k=0$ the terms through
  degree two are $1-2K_0 q^2$ by differentiation and integration
  by parts using $P_0(0)=P_0(1)=0$.
* For a continuous transverse profile the factor is even, giving
  zero odd moments. For absolute moments of $z=x_j/w_j$ set
  $h'=1/(2w_j)$ if $j=i$, zero otherwise, and $b'=1-h'$.
  For cosines use
  $\int_0^{b'} z^k(\cos(\pi z)-\cos(\pi b'))\,dz$ by the product
  identity. The recursion in `trig` integrates twice by parts.
  For polynomial profiles the integrand on $[-b',b']$ uses the
  factor $(b'^2-z^2)^d(b'^2-z^2+4h')^d/\beta(2d,0)$.
  Expand the second power and use $\beta$ after rescaling.
  Both factors increase pointwise with $b'$ on their support.
  For the polynomial this follows by differentiating
  $(1-(z-h')^2)(1-(z+h')^2)$ in $h'$. Endpoints thus enclose
  every absolute moment.
* For $i\ge2$ continuous, expand $(x_i+\eta_i)^k$ by the binomial
  theorem even when multiplied by powers of $x_i$. The conditional
  law of $\eta_i$ depends only on $x_i$. Its first moment is zero,
  its even moments of positive order belong to $[0,1/4]$, and
  odd moments of order at least 3 belong to $[-1/8,1/8]$.
  Indeed for values $z,z-1$ with probabilities $1-z,z$, the third
  moment is $z(1-z)(2z-1)$, with absolute value below $1/8$.
  The fourth moment $z(1-z)(1-3z(1-z))$ is at most $1/12$ and
  bounds all higher absolute moments. When the remaining power of
  $x_i$ is odd, even moments can be replaced by $[-1/8,1/8]$ as
  well, since the constant $1/8$ integrates to zero against that
  odd power.
* For $i=1$ the first conditional moment again vanishes. For
  $j\ge2$ bound each term containing $\eta_1^j$ by $1/4$ times
  the supremum of the other factors using $B_l$ and $M_1(1)\le1$.
* A discrete final row uses finite signed moments of $x_p$ with
  weights $v_j^2$ if $i\ne p$, or
  $v_j v_{j+1}\sqrt{(j+1)/\alpha}$ if $i=p$, incorporating the
  retained square root above.

Write $1-K_0 u_i^2/(2L^2)+R_i$ for the integrated lower bound
including all the factors. By the midpoint graph estimate and the
upper tangent to the angular logarithm, the angular contribution is
at most
$$
 \frac n2\log(Z/2)+\frac{n K_0\sum_i F_i u_i^2}{2L^2Z}
 +\frac nm C,\qquad C=-m\sum_i F_i R_i/Z .
$$
The function `angular` encloses $C$.

## A compact perturbation at the longitudinal boundary

The optional refinement in [ramp.py](ramp.py) replaces
$f(t)=L P_0(t/L)$ by $g(t)=f(t)+r(t)$ on the positive half-line
and uses the longitudinal profile $g/\sqrt D$ where $D=\int g^2$.
All the quantities $T_0,K_0,K_2,\tau$ still refer to the unmodified
profile. The perturbation is linear between the following successive
pairs of knots, and zero outside their range.

| $t$ | 0 | .5 | 1.4 | 2 | 2.8 | 4 | 6 | 10 | 16 | 24 | 32 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $r$ | 0 | .06 | −.41 | −.37 | −.54 | −.60 | −.63 | −.57 | −.42 | −.22 | 0 |

Write $G=32$. By the first Bernstein coefficient, $f(t)\ge
t(1-t/L)^{12}$ on $[0,L]$. This ensures $g\ge0$, since
$|r|\le1$, $r(t)\ge-t/2$ and $t(1-t/L)^{12}$ takes its minimum
on $[2,G]$ at an endpoint, both values exceeding 1 for $L>300$.

Here are the changes to the longitudinal moments. With $h=u_i$,
add to each old normalized moment multiplied by $D_*=I_0 L^3$ the
quantity
$$
 \int_0^\infty (T_0-(t+h/2)/L)^k
 [r(t)f(t+h)+f(t)r(t+h)+r(t)r(t+h)]\,dt,
$$
then divide by $D$. For $h=0,k=0$ this integral is $D-D_*$.
For $k\ge2$ its absolute value is at most
$G(G+h+1)T_0^k$, since the terms vanish above $G$, $f(t)\le t$,
$|r|\le1$ and $LT_0>G+h$. For $k=0,1$ integrate exactly as follows.

Let $y$ run over the positive knots and let $a_y$ be the jump in the
slope of $r$ there. Thus $r(t)=\sum_y a_y(y-t)_+$ for $t\ge0$.
For products of two ramps integrate the quadratic on
$[0,\max(0,\min(y,z-h))]$, where the knots are $y,z$ in that order.
For the cross terms expand $f$ in powers and use, for $k\ge1$,
$$
 \int_0^\infty(y-t)_+(t+d)_+^k\,dt
 =\frac{(y+d)_+^{k+2}-d_+^{k+2}-(k+2)y d_+^{k+1}}
 {(k+1)(k+2)}.
$$
Here $d=h$ for the first term and $d=-h$ after a change of variable
for the second. The first moment with center $t+h/2$ uses the
corresponding shifts by $-h/2$ and $+h/2$ relative to $t+d$.
The coefficient of degree zero of $P_0$ vanishes. In particular
the extra term in the longitudinal mass, beyond the original
polynomial $M_0$, is
$(\text{added integral}-(D-D_*)M_0)/D$. This is included in
$R_i$ in the angular bound. Without this refinement take $r=0$.

## Centered dimension estimate

The [Weyl dimensions](../../a35/README.md) telescope in the shifted
variables. In each formula multiply the indicated one-body product
by $\prod_{i<j}(V_i-V_j)(m+V_i+V_j)$ for the corresponding vector
of shifted lengths $V=X,Y$. The one-body products are
$$
 \prod_{i=1}^{p}
 \frac{(m+2X_i)\Gamma(m+X_i+1/2)}
      {\Gamma(X_i+1/2)\Gamma(m+2(p-i)+2)},\qquad
 \prod_{j=1}^{p-1}
 \frac{(m+2Y_j)\Gamma(m+Y_j+1)}
      {\Gamma(Y_j)\Gamma(m+2(p-j)+1)}.
$$
For example in the ambient case the pair denominators at fixed
$i$ run through the products
$\prod_{l=i+1}^p(\lambda_i+l-i)(\lambda_i+n-i-l)$.
Cancel them against the factorials of the harmonic dimension
in dimension $n-2i+2$, and use $n-1,p-1$ in the stabilizer case.

Write
$$
 W(x)=\prod_i(1+2x_i)\prod_{i<j}(x_i-x_j)(1+x_i+x_j),
 \qquad W_-(x)=W(x)\prod_i\sqrt{A(x_i)} .
$$
Stirling's inequalities give
$$
 \log\frac{D_\lambda}{d}
 \le m\left(\sum_i H(X_i/m)-\sum_j H(Y_j/m)\right)
 -\tfrac12\log(2\pi m)+\log\frac{W(X/m)}{W_-(Y/m)}
 +\sum_i e(X_i)+\sum_j\frac{1}{12Y_j},
$$
where $e(x)\le 1/(12x)$ and on the discrete coordinate we use
$$
 e(j+1/2)=(j+1/2)(\log(j+1/2)-1)+\tfrac12\log(2\pi)-\log(j!).
$$
Indeed, the usual Stirling remainder $R(z)$ for $\log\Gamma(z)$
on $z>0$ decreases from positive values toward zero and is below
$1/(12z)$. To see this, $R(z)-R(z+1)=\sum_{k\ge1}
(2z+1)^{-2k}/(2k+1)$ decreases and is below
$1/(12z(z+1))$. Telescope to infinity using Stirling's asymptotic.
The remainder for $\log\Gamma(z+1/2)$ relative to
$z(\log z-1)+\tfrac12\log(2\pi)$ is $R(2z)-R(z)$ by duplication,
and $e(z)$ is its negative. After cancellation the normalization
outside the entropy and $W$ factors is bounded by
$$
 \frac{m^{m+p}e^{-m}}{\Gamma(m+1)\prod_{i=0}^{p-1}(m+2i+1)}
 \le (2\pi m)^{-1/2}.
$$

Let $E$ collect the following errors. For continuous ambient rows
use $1/(12(ma_i-B_i-1))$ for each $e(X_i)$. For the stabilizer,
average the entropy and $\log W_-$ terms using independent
$\epsilon_j$ of mean zero and variance at most $1/4$. The errors
for these terms and the ordinary Stirling term are bounded by
$$
\begin{aligned}
 &\sum_j\left[\frac1{12(mb_j-1)}+\frac1{8m A(b_j-1/m)}
 +\frac1{2(m(1+2b_j)-2)^2}
 +\frac1{16(mb_j-1)^2}+\frac1{16(m(1+b_j)-1)^2}\right]\\
 &+\sum_{j<l}\left[\frac1{4(m(b_j-b_l)-2)^2}
 +\frac1{4(m(1+b_j+b_l)-2)^2}\right].
\end{aligned}
$$
This follows by Taylor's theorem with $-H''=1/A$ and by bounding
the second derivative of each negative logarithm by the inverse
square of its minimum argument. Each pair has variance at most
$1/2$. Add these bounds to $E$.

For $\log W(X/m)$ use its tangent at $a$, with gradient $l_i$.
For $v_i=x_i+\eta_i$ use
$$
 mH(a_i+v_i/m)\le mH(a_i)+u_i v_i-
 \frac{v_i^2}{2m A(a_i+v_i/(3m))}.
$$
Indeed $1/A$ is convex, and $2(1-s)\,ds$ on $[0,1]$ in the
integral remainder has mean $1/3$. For continuous coordinates
replace $v_i$ in the denominator by $x_i+1$, or by $B_1+1$ for
$i=1$. Denote the resulting $mA$ in the denominator by $B_i'$.
On the discrete coordinate keep the exact argument.

Set $c_i=(l_i-l_1 u_i/u_1)/m$ for $i\ge2$. The terms linear
in $\eta$ are independent of the vertex, so factor out of the
sum defining $P$ before taking logs, and vanish in expectation.
By $u\cdot x=\tau-t$, the remaining linear terms contribute
$$
 (1+l_1/(m u_1))(\tau-t)+\sum_{i\ge2} c_i x_i .
$$
Since $l_1>0$, bound the term involving $t$ by $-t$. Thus for
the dimension part of the graph bound we have
$$
 \mathbb E_*\log P\le mU-\tfrac12\log(2\pi m)+\log\frac{W(a)}{W_-(b)}
 +E+(1+l_1/(m u_1))\tau+\mathbb E_*\log(S^2/N),
$$
where
$$
 S=\sum_\lambda V(x)\exp\left(-t/2+\sum_{i\ge2}c_i x_i/2
 -\sum_i v_i^2/(4B_i')+e_{\rm disc}/2\right).
$$
Here $e_{\rm disc}$ is the retained $e(j+1/2)$ when a discrete
row is used, zero otherwise.

## Integrating the dimension sum

Jensen's inequality on $S/N$ yields
$$
 \mathbb E_*\log(S^2/N)\le\log u_1+2\log\mathbb E S+
 \log\sup(u_1N).
$$
In fact $\mathbb E_*(S/N)\le u_1\mathbb E S$ and
$\mathbb E_*\log N\le\log\sup N$.

For the supremum, a continuous normalized squared profile $f$
sampled at steps $h$ has
$h\sum_{k\in\mathbb Z} f(a+kh)\le1+h^2\|f''\|_1/12$,
where $\|f''\|_1$ includes all jumps of the first derivative.
This follows by bounding each nonzero Fourier coefficient of
the periodization by $h^2\|f''\|_1/(4\pi^2 k^2)$ and summing.
Apply this first in the longitudinal direction with $h=u_1$, then
in the transverse directions with $h=1$. A discrete coordinate
has squared norm 1. For the unperturbed longitudinal profile use
$\|f''\|_1\le2(K_0+\sqrt{K_2})/L^2$. For the perturbed one use
$$
 \|(g^2)''\|_1\le4(L I_0 K_0+\textstyle\int |r'|^2)
 +2\sqrt{D K_2 I_0/L}+2\sum_y|a_y|(y+1)
$$
by the product rule, Cauchy–Schwarz and $g(y)\le y+1$, then divide
by $D$. For a polynomial transverse profile, the derivative of
its square on the positive half-interval has a single extremum at
$z=1/\sqrt{4d-1}$. Its total variation over both halves is
at most $16d/(w_i^2\sqrt{4d-1}\,\beta(2d,0))$. For cosines the
Fourier transform of the squared profile at integral frequency $k$
is $\sin(2\pi k w_i)/(2\pi k w_i(1-4k^2w_i^2))$ for $k\ne0$.
The sum of absolute values over nonzero frequencies is at most
$1.21/(\pi w_i(4w_i^2-1))$ by $\zeta(3)<1.21$, which follows
by summing through 10 and bounding the rest by an integral.

For $\mathbb E S$ the averaged lattice sum is again an integral.
Conditionally on the continuous coordinate $x_i$, the shift
$\eta_i$ has mean zero and support of length 1. Dropping the
nonpositive square term involving only $\eta_i$, then using
Hoeffding's lemma for the linear term, gives
$$
 \mathbb E[\exp(-v_i^2/(4B_i'))\mid x]
 \le\exp\left(-\frac{x_i^2}{4B_i'}(1-1/(8B_i'))\right).
$$
For the first coordinate $B_1'$ is constant. Put
$\alpha'=\sqrt{(1-1/(8B_1'))/(4B_1')}/u_1$ and
$Y=\alpha'(\tau-t-\sum_{i\ge2}u_i x_i)$.
Bound its factor $e^{-Y^2}$ by $1-Y^2+Y^4/2$ or by 1. For
the other variables use the following product measure.

* Use $(t+r(t))e^{-t/2}\,dt/4$ on $t\ge0$, and outside the
  integral multiply by $4/(u_1\sqrt D)$. This uses
  $g(t)\le t+r(t)$ with the positive extension past $L$.
  The moments of the $t$ part without $r$ are $(k+1)!2^k$.
  Integrate the ramps exactly using
  $I_k(y)=\int_0^y t^k e^{-t/2}dt=2k I_{k-1}(y)-2y^k e^{-y/2}$
  for $k\ge1$ and $I_0(y)=2(1-e^{-y/2})$.
* For each continuous transverse coordinate use
  $\psi_i(x_i)e^{c_i x_i/2}$ times the conditional upper bound
  above, with Lebesgue measure. On the discrete coordinate use
  the exact factors of $S$ summed over the finite support.

Compute the moments of $Y$ through order four by multiplying
exponential moment polynomials as before. Both upper bounds on
$e^{-Y^2}$ use the same product measure, so take the smaller result.

### Validated quadrature

The transverse integral moments in $z=x_i/w_i$ use $q=48$ Gaussian
nodes for Lebesgue measure on $[-1,1]$, with nodes and weights enclosed
by Arb. On the Bernstein ellipse of parameter 2, $|z|\le5/4$.
Set $y=5w_i/4$ and $b=m A(a_i+(1-y)/(3m))$. The argument of
$A$ here is checked positive, hence on the ellipse the complex
$B_i'$ has magnitude at least $b$. For the factor in $z$ without
$z^k$ or $\sqrt{w_i}$ a uniform magnitude bound is
$$
 M=\exp\left(|c_i|y/2+y^2(1+1/(8b))/(4b)\right)
 \begin{cases}
 e^{5\pi/8}&d=0,\\
 (1+(5/4)^2)^d/\sqrt{\beta(2d,0)}&d>0.
 \end{cases}
$$
The first five integrands including $z^k$ therefore have bound
$M(5/4)^4$. For an analytic function bounded by $M'$ on the
ellipse, truncating its Chebyshev expansion before degree $2q$
has uniform error at most $4M'2^{-2q}$. Indeed substitute
$z=(w+w^{-1})/2$ and sum the two Laurent tails with Cauchy bounds
on $|w|=2,1/2$. Gaussian quadrature integrates the truncation
exactly. Both it and the integral have norm 2, so the script
adds a symmetric error of radius $16M(5/4)^4 2^{-2q}$.

## Final upper bound on a block of dimensions

Let $E_D$ denote the upper bound for
$\mathbb E_*\log P-mU-\tau$ computed above by `dimension`. Write
$L=L_0 m^{1/3}$, $k=2p+1$ and $\gamma=\tfrac12\log(2\pi/e)$.
Adding the angular and dimension terms in the graph inequality gives
$$
\begin{aligned}
 \frac{\log\Delta_n+\gamma n}{n^{1/3}}
 &\le n^{2/3}(U+\tfrac12\log(Z/2)+\gamma)
 +L_0 T_0+\left(1+\frac{k}{m}\right)^{2/3}
 \frac{K_0\sum_i F_i u_i^2}{2 L_0^2 Z}\\
 &\quad+\frac{1+\log((n+2)/3.76)-kU+E_D+(1+k/m)C}{n^{1/3}} .
\end{aligned}
$$
This uses $\tau/n^{1/3}\le L_0T_0$. Throughout each interval of $n$,
keep all $a_i,b_j$ fixed except for the final $a_p$. The discrete
profile fixes $\alpha$ at the listed $a_p$ times the midpoint value
of $m$, then uses $a_p=\alpha/m$ across the interval. To limit
interval overestimation evaluate $U+\tfrac12\log(Z/2)+\gamma$
at the midpoint parameter and add the parameter increment times
an enclosure of its derivative
$$
 h(a_p)-\frac1Z\sum_i \partial_{a_p} F_i
$$
on the full parameter interval. This is the `leading` term of
`score`. Every other term uses direct interval evaluation.
