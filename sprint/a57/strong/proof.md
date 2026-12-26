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
