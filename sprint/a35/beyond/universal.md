# Universal obstruction for finite representation graph bounds

Let $\Lambda=\tfrac12\log(2\pi/e)$ and $V_n=\pi^{n/2}/\Gamma(1+n/2)$.
We prove a dimension-uniform obstruction with **no restriction on
the number or lengths of ambient rows, stabilizers or fiber dimensions**.
The proof starts with a positive semidefinite kernel on the sphere and
the elementary [matrix Nash inequality](sharp.md). It does not need
high-weight formulas.

Let $n\ge2$ and let $K(x,y)$ be any bounded Borel measurable kernel of
finite matrices on the unit sphere whose block matrices on finite
sets are positive semidefinite. Write $\sigma$ for uniform probability.
Define
$$
 N=\iint \|K(x,y)\|_{\rm HS}^2\,d\sigma(x)d\sigma(y)>0,\qquad
 P=\frac{\int\|K(x,x)\|_{\rm HS}^2 d\sigma(x)}N,\qquad
 q=\frac{\iint (x\cdot y)\|K(x,y)\|_{\rm HS}^2
                         d\sigma(x)d\sigma(y)}N .
$$
With $\delta=1-q\in(0,2)$ we have
$$
 \boxed{\quad P(\delta/2)^{n/2}
 \ \ge\ \frac{V_n n^{n/2}}{(2\pi)^n}\,
          e^{-1/8}(1-e^{-\sqrt{n\delta}}).\quad} \tag{1}
$$
In particular $\log P+\frac{n-1}{2}\log(\delta/2)\ge
-n\Lambda-\tfrac12\log n-O(1)$.
For every $-1<s<q$ the ordinary projected graph estimate satisfies
$$
 \boxed{\quad
 \frac{1-s}{q-s}\,P\,
  \frac{((1-s)/2)^{n/2}}{1-\max(0,2s-1)^n}
 \ \ge\ c\sqrt n\,e^{-n\Lambda}\quad} \tag{2}
$$
with $c=1/10$. These are lower bounds on a specific
**method of upper bounds**. Neither inequality is a lower bound
on packing density or an obstruction to different methods.

## Modulated finite block matrices

First take points $z_j\in\mathbb R^n$ and a positive semidefinite
matrix of blocks $C_{jk}$ of equal size. Define
$$
 N_C=\sum_{j,k}\|C_{jk}\|_{\rm HS}^2>0,\quad
 E_C=N_C^{-1}\sum_{j,k}|z_j-z_k|^2\|C_{jk}\|_{\rm HS}^2 .
$$
Choose a real nonnegative smooth compactly supported scalar function
$g$ with $\int g^2=1$. Put $B_{jk}(\xi)=g(\xi)
 e^{i\xi\cdot(z_j-z_k)}C_{jk}/\sqrt{N_C}$.
The entire block matrix is positive semidefinite at every $\xi$ by
unitary conjugation. Its integrated squared norm is one and its
Dirichlet energy equals $E_C+\int|\nabla g|^2$ because $g$ is real.
By (1) of [the matrix entropy proof](sharp.md),
$$
 (E_C+\int|\nabla g|^2)
 \left(\frac{\sum_{j,k}|\widehat g(z_j-z_k)|^2
                            \|C_{jk}\|_{\rm HS}^2}{N_C}\right)^{2/n}
 \ge 4n, \tag{3}
$$
where $\widehat g(u)=\int e^{i\xi\cdot u}g(\xi)\,d\xi$.

## Sampling the sphere and thickening the radii

Use the annulus $1-w\le |z|\le1$ with $w=\sqrt{\delta/n}$, of
volume $V=V_n(1-(1-w)^n)$. Sample $z_j$ independently and uniformly
in its volume, write $x_j=z_j/|z_j|$ and set $C_{jk}=K(x_j,x_k)$.
The double sums divided by sample size squared converge in probability
to their two-point integrals. Indeed the diagonal terms are bounded,
and in the variance only pairs sharing an index contribute.
Thus (3) passes to these integrals for each fixed $g$.

Write $r=|z|$ for the random radius. Since radii and directions are
independent, $E_C$ tends to
$$
 2\left(\delta(\mathbb E r)^2+\operatorname{Var}r\right)
 \le2\delta(1+1/(4n)).
$$
The second factor before the exponent in (3) has limit at most
$(2\pi)^n P/V$. To see this use block positivity, which gives
$$
 \|K(x,y)\|_{\rm HS}^2
 \le\|K(x,x)\|_{\rm HS}\|K(y,y)\|_{\rm HS}
 \le\tfrac12(\|K(x,x)\|_{\rm HS}^2+\|K(y,y)\|_{\rm HS}^2).
$$
The first step follows by trace Cauchy–Schwarz on the two positive
products from a Gram factorization. For each fixed $z$ the average
of $|\widehat g(z-z')|^2$ over $z'$ in the annulus is at most
its whole-space integral divided by $V$, which is $(2\pi)^n/V$
by Plancherel. This proves the claimed limit estimate.

Now dilate $g$ keeping $\int g^2=1$ until its Dirichlet energy tends
to zero. The sample-size limit was taken first. We get
$$
 2\delta(1+1/(4n))\left((2\pi)^nP/V\right)^{2/n}\ge4n.
$$
Using $(1-w)^n\le e^{-\sqrt{n\delta}}$ yields (1).
The prefactor $V_n n^{n/2}/(2\pi)^n$ is asymptotic to
$e^{-n\Lambda}/\sqrt{\pi n}$ by Stirling.

## Thresholds and projection

Let $r=(1-s)/\delta>1$ and $t=n\delta$.
After factoring out $P(\delta/2)^{n/2}$ the expression in (2) is at least
$$
 \frac{r^{n/2+1}}{(r-1)\min(1,2rt)}
 \ \ge\ \frac{r^{n/2}}{(r-1)\min(1,2t)}
 \ \ge\ \frac{n/2}{\min(1,2t)}
$$
by Bernoulli's inequality. Since
$(1-e^{-\sqrt t})/\min(1,2t)$ is bounded below by an absolute
positive constant for all $t>0$, (1) proves (2).
It also gives the same order of obstruction for the fixed-factor
radial bound with $q<0.95$ in [the earlier construction](../blocks.md).

## Applicability

For the single-type graph take
$K(x,y)=\Phi^*\rho(g_x^{-1}g_y)\Phi$
where $g_x o=x$ and $\Phi$ is the direct sum of the stabilizer
embeddings multiplied by $(v_\lambda\sqrt{D_\lambda})^{1/2}$.
This is a block Gram kernel and its squared norm is independent
of the choices of rotations. The orthogonality and multiplication
identities of [the matrix proof](matrix.md) give exactly the graph
values $P$ and $q$. More generally that proof gives the same
conclusion for any positive system of matrix coefficients.
The minimum quotient in [Astra 57's mixed graph theorem](../../a57/matrix.md)
is at most the corresponding exact $q$ with the same $P$.
Thus every application of that theorem followed by annular projection
obeys (2). In view of [the upper theorem](mixture.md), the limiting
exponent of the entire method is exactly $\Lambda$, even allowing
arbitrarily many rows growing at any rate permitted by the finite
representation formulas. See also [the multiplier extension](spectral.md).

## Explicit constants for every $n\ge2$

The ratio $(1-e^{-\sqrt t})/\min(1,2t)$ in the projection argument
is minimized at $t=1/2$. This follows by differentiation on the
two intervals, or by concavity of the numerator.
Its minimum is greater than $1/2$. Also
$$
 \frac{V_n n^{n/2}}{(2\pi)^n}\ge
 \frac{e^{-n\Lambda}}{\sqrt{\pi n}}\,e^{-1/(6n)} .
$$
For the latter bound, let $R(x)$ be the remainder in
$\log\Gamma(x+1)=(x+1/2)\log x-x+\tfrac12\log(2\pi)+R(x)$.
The gamma recursion gives, with $u=1/(2x+1)$,
$$
 R(x)-R(x+1)=(x+1/2)\log(1+1/x)-1
 =\sum_{j\ge1}\frac{u^{2j}}{2j+1}\le\frac1{12x(x+1)}.
$$
Telescope using $R(x+j)\to0$ and take $x=n/2$.
Thus the coefficient in (2) is at least
$e^{-1/8-1/12}/(4\sqrt\pi)>1/10$.

For the other quotients of [the spectral proof](spectral.md)
the following constants multiplying $\sqrt n\,e^{-n\Lambda}$
follow in the same dimension range.

| Multiplier | Valid lower constant |
|---|---:|
| Euclidean heat mixtures | $1/2$ |
| Nonnegative power series in $(1+t)/2$ | $1/40$ |
| Nonnegative power series in $t$ | $1/60500$ |

For the first line use (1) there with $(1+2/n)^{n/2}\ge2$
and $e^{-1/12}/\sqrt\pi>1/2$.
For the second use the factor at least $1/4$ in (3) there
when $s\ge0$. For the third the factor in (4) there is at least
$1/6050$ when $s\ge1/10$. For the remaining angles on either line
the trivial $(.45)^{n/2}$ lower bound suffices, since
$.45\cdot2\pi/e>1.03$ and
$(1.03)^{n/2}\ge1+.015n\ge\sqrt{.06n}$.
