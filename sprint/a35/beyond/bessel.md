# A spherical step in the Euclidean Fourier graph

In the [heat proof](heat.md) one can vary the spectral multiplier.
A natural choice of a step in frequency space is uniform measure on a
sphere, with its oscillating Fourier transform. Log convexity as in
[the heat comparison](spectral.md) then fails, even before the first
zero. We prove that **all radii and thresholds for this single step**
preserve the same obstruction. We also obtain a bound for positive
mixtures with the threshold estimated componentwise.

## Statement

Let $m=n/2$, $\Lambda=\tfrac12\log(2\pi/e)$ and
$$
 F(y)=\int_{S^{n-1}} e^{i m\sqrt y\,\omega_1}\,d\sigma(\omega)
 \quad(y\ge0),
$$
with probability measure on the sphere. For $R,d>0$ use convolution
$H$ with probability measure on the sphere of radius $m\sqrt d/R$.
Its multiplier at angular frequency $\xi$ is $F(d|\xi|^2/R^2)$.
Choose
$$
 c\ge c_d=\sup_{y\ge d}F(y).
$$
For any square integrable compactly supported Hermitian positive
semidefinite matrix trial $B$, set
$Q=\int\operatorname{tr} B(HB-c B)>0$.
There exists an absolute constant $C$ such that in all sufficiently
large dimensions,
$$
 \boxed{\quad \frac{V_n R^n}{(4\pi)^n}
       \frac{(1-c)\|\int B\|_{\rm HS}^2}{Q}
 \ \ge\ C^{-1} n \frac{V_n n^{n/2}}{(2\pi)^n}
 \asymp \sqrt n\,e^{-n\Lambda}.\quad} \tag{1}
$$
This is again an obstruction on the numerical upper bound.
It is uniform over choices of $d,R,B$ depending on $n$.
The same conclusion holds for probability mixtures over $d>0$
if $c$ is at least the corresponding mean of $c_d$.
For mixtures on $0<d\le1$ this componentwise threshold is exactly
the true supremum on $|\xi|\ge R$. Cancellations in general mixtures
are outside this assertion.

For completeness, as an upper bound on packing density the
expression on the left is valid for real trials with the permutation
covariance and irreducibility of the [heat proof](heat.md).
Multiply the spectral multiplier by $e^{-\epsilon|\xi|^2}$ first.
This convolves the positive step measure with a Gaussian in
the graph and produces a continuous density. The bound by $c$
on $|\xi|\ge R$ remains valid since $c>0$ as shown below.
Periodize the multiplier with threshold $c+\epsilon'$ and repeat
the cell-average construction of that proof. Fourier coefficients
are samples of the new density, times the frequency cell volume.
For finite mixtures they are absolutely summable by Gaussian decay.
The periodized tails tend uniformly to zero on the central cube by
the Gaussian multiplier. Send the period to infinity, then
$\epsilon',\epsilon$ to zero using Plancherel and bounded convergence.
General mixtures at the componentwise threshold follow from finite
mixtures by approximation of the two scalar averages $Q$ and $c_d$.

## A Laplace transform bound

Let $r=|\xi|^2/R^2$ under probability measure proportional to
$\|\widehat B(\xi)\|_{\rm HS}^2 d\xi$ and set
$$
 P=\frac{\|\int B\|_{\rm HS}^2}{\|B\|_2^2},\qquad
 p=P^{1/m}R^2/(4n).
$$
Our main input for every $\beta>0$ is
$$
 \mathbb E e^{-m\beta r}\le(1+\beta/p)^{-m}. \tag{2}
$$
Indeed, for $u(t)=\mathbb E e^{-t|\xi|^2}$ the field $H_{t/2}B$
with the heat operator of the heat proof has integrated squared norm
$u(t)\|B\|_2^2$ and normalized Dirichlet energy $-u'(t)/u(t)$.
Its integral is unchanged. The [matrix Nash inequality](sharp.md),
applied with smooth cutoffs as in [the heat comparison](spectral.md),
gives $-u'/u\ge 4n(u/P)^{1/m}$. Integrate the derivative of
$u^{-1/m}$ from $0$ to $m\beta/R^2$ to obtain (2).

Normalize to $c=c_d$, since increasing $c$ can only increase the
left side of (1). By Plancherel it remains to show
$$
 \mathbb E F(dr)-c\le (C/m)(1-c)p^m. \tag{3}
$$
This estimate also covers nonpositive differences and therefore
integrates over mixtures. We use repeatedly the elementary inequality
for $A,\beta,g>0$, $g<A$,
$$
 \frac{A^m(1+\beta/p)^{-m}-g^m}{p^m}
 \ \le\ \frac{A^m(1-(g/A)^{m/(m+1)})^{m+1}}{\beta^m}
 \ \le\ \frac{A-g}{A}
       \left(\frac{A-g}{\beta}\right)^m . \tag{4}
$$
For the first inequality differentiate in $p$ to find the maximum
at $p/(p+\beta)=(g/A)^{m/(m+1)}$. If $g\ge A$ the left side is
nonpositive.

## Elementary estimates for the step

The coordinate density proportional to $(1-x^2)^{(n-3)/2}$ gives
$\mathbb E\omega_1^{2j}=(1/2)_j/(m)_j$ by the beta integral, where
$(a)_j$ denotes a rising factorial. Thus the series of $F$ has
coefficients $(-m^2/4)^j/(j!(m)_j)$, giving
$$
 yF''+mF'+(m^2/4)F=0,\qquad F(0)=1.
$$
Before the first zero write $v=-F'/(mF)$, so
$$
 v(0)=1/4,\qquad v+(y/m)v'=1/4+yv^2.
$$
In particular on $0\le y\le1$,
$$
 1/4+\frac{y}{16(1+1/m)}
 \ \le v(y)\le u(y)=\frac{1}{2(1+\sqrt{1-y})}. \tag{5}
$$
Indeed $(y^m(v-1/4))'=m y^m v^2$ proves the lower estimate in
two iterations. The increasing function $u$ solves $u=1/4+yu^2$,
and $v'(0)<u'(0)$ by the equation. At a first contact before 1
the derivative $v'$ would vanish, impossible. Boundedness therefore
excludes zeros through $1$. For fixed $y<1$, $v(y)\to u(y)$ as
$m\to\infty$. To see this, iterate the integral equation from the
constant $1/4$ any fixed number of times. The lower polynomials are
obtained by mapping each monomial $a y^k$ of the square to
$a y^{k+1} m/(m+k+1)$ and adding $1/4$. The limits as $m$ grows
iterate $z\mapsto1/4+yz^2$ and increase to $u(y)$.

Put $a_0=2/e$. Integrating (5) gives for $0\le d\le1$
$$
 F(d)^{1/m}\ge G(d)=\frac{2e^{\sqrt{1-d}-1}}{1+\sqrt{1-d}}
       \ge 1-d/4-(3/4-a_0)d^2,\qquad
 F(1)^{1/m}\longrightarrow a_0 . \tag{6}
$$
For the quadratic inequality, $G'(d)=-e^{\sqrt{1-d}-1}/(1+\sqrt{1-d})^2$.
Writing $s=\sqrt{1-d}$ gives
$-G''(d)= e^{s-1}(1-s)/(2s(1+s)^3)$ for $0<d<1$.
This is increasing in $d$ by taking a log derivative in $s$.
Thus $(1-d/4-G(d))/d^2$ is increasing by the integral Taylor formula.
The limit at 1 for $F$ follows by bounded convergence in (5).

For $x\ge1$ define $w(x)=x^{m-1/2} F(x^2)$. Then
$$
 w''+m^2 k(x)w=0,\qquad
 k(x)=1-\frac{(m-1/2)(m-3/2)}{m^2 x^2}.
$$
We have $k(1)\asymp1/m$, $k$ increasing to 1, and
$-1/2\le w'(1)/w(1)\le m$ by (5).
For $J=w'^2+m^2 k w^2$ one has $0\le J'/J\le k'/k$.
Consequently
$$
 |w(x)|\le C m F(1),\qquad
 w(x)\ge C^{-1}m^{-1/2} F(1)
      \quad\text{at every positive maximum on }[1,\infty).
$$
Every interval of length $2\pi/\sqrt m$ there contains a point
with $w'=0$, $w>0$ for large $m$. In fact the angle of the vector
$(w,-w'/\sqrt m)$ has derivative at least $\sqrt m$ since
$m^2 k\ge m$. Taking the first such maximum at or after $\sqrt d$
for $d\ge1$ shows uniformly
$$
 c_d^{1/m}\ge (a_0-o(1))d^{-1/2},\qquad
 |F(y)|\le C m F(1) y^{-(m-1/2)/2}\quad(y\ge1). \tag{7}
$$
Here the shift in $\sqrt d$ costs at most a factor
$(1+2\pi/\sqrt m)^{-1}$ after the $m$th root.

We also have $c_d=F(d)$ for $d\le1$ in large dimensions.
To check that later peaks do not exceed $F(1)$, the first zero of
$w$ lies beyond $1+\eta m^{-2/3}$ for a fixed sufficiently small
$\eta>0$. On that interval $m^2 k\le 4m^{4/3}$ for large $m$.
Until a zero, compare with the solution of $z''+4m^{4/3}z=0$
with the same initial data. The difference is the convolution of
$(4m^{4/3}-m^2 k)w$ with the nonnegative sine kernel there.
The comparison solution is positive by $w'(1)\ge-w(1)/2$.
The original $F$ decreases while positive up to this first zero
by $(y^m F')'=-(m^2/4)y^{m-1}F$. Beyond that interval the upper
bound in (7) is $o(F(1))$. This proves the claimed supremum.

## Small steps

Let $0<d\le1$. On $0\le r\le1$ integrate the lower estimate (5)
and use $r^2\ge2r-1$. With
$$
 b=\frac{1}{32(1+1/m)},\qquad A=e^{b d^2},\qquad
 \beta=d/4+2b d^2,\qquad g=F(d)^{1/m},
$$
we obtain $F(dr)\le A^m e^{-m\beta r}$ on this interval.
For $r>1$ the quantity $F(dr)-c$ is nonpositive.
To use the subtraction in (4), we need an exponential majorant
also when $r>1$. The integrated lower estimate for $v$ remains
true until the first zero, by the same integral identity.
Beyond that zero all positive peaks are $o(F(1))$ as proved above.
More precisely we can use $\epsilon_m=Cm\exp(-c_1m^{1/3})$ for
some $c_1>0$. Hence globally
$$
 F(dr)-c\le A^m e^{-m\beta r}-(1-\epsilon_m)c .
$$

Suppose first $1/(2m)\le d\le1$ and put
$g_1=((1-\epsilon_m)c)^{1/m}$. We have for large $m$
$$
 A-g_1\le \beta-.01d^2.
$$
Indeed $e^{bd^2}\le1+(b+.001)d^2$ by the series,
$3/4-a_0<.015$, and $g_1\ge G(d)-o(d^2)$ uniformly by (6).
Thus (2) and (4) yield
$$
 (\mathbb E F(dr)-c)/p^m\ll d\,e^{-c_2 m d}\ll 1/m .
$$
Here $1-c$ is bounded below since $F(d)\le e^{-md/4}$, proving (3).

For $0<d<1/(2m)$ we instead use a chord with a linear factor.
On $0\le y\le1/m$ we have $-F'(y)\asymp m$ by (5), and
$|F''(y)|\ll m^2$ by the power series, since $(m)_j\ge m^j$.
For a sufficiently large absolute $a$ this implies
$$
 F(y)-F(d)\le (-F'(d))(d-y)e^{-am(y-d)}
$$
on the same interval. Indeed $|\partial_y\log(-F')|\le am$ there,
so integrate the derivative from $d$ to $y$ in each direction.
The inequality continues to hold for $y\ge1/m$ after increasing $a$,
because $F(d)-F(y)\ge F(1/(2m))-F(1/m)\gg1$ by the supremum
estimate and $m(y-d)\ge1/2$.
With $y=dr$ this gives
$$
 \frac{F(dr)-c}{1-c}\le C_d (1-r) e^{-a m d r},\qquad
 C_d=\frac{(-F'(d))d e^{amd}}{1-c}\ll1 .
$$
The expectation on the right without $C_d$ is at most
$p^m/(m+1)$ by the heat tilt in [the spectral proof](spectral.md).
Explicitly let $u$ be the mass after the exponential tilt and $z$
the tilted mean of $r$. The matrix Nash inequality gives
$u\le (pz)^m$, so $u(1-z)\le p^m/(m+1)$ by scalar maximization.
This finishes (3) for small steps.

## Steps through and beyond the first zero

Take $d\ge1$. On $y\le1$ the same quadratic estimate gives
$$
 F(y)\le A_1^m e^{-m\beta_1 y/d},\qquad
 A_1=e^b<1.032,\qquad \beta_1=(1/4+2b)d\ge.312d .
$$
For $1\le y\le1.01d$, (7) gives
$$
 F(y)\le A_2^m e^{-m\beta_2 y/d},\qquad
 A_2=(Cm F(1))^{1/m} e^{\beta_2/d},\qquad
 \beta_2=
 \begin{cases}
  d/4& 1\le d\le3,\\
  .8&3<d\le10,\\
  1&d>10 .
 \end{cases}
$$
In fact $\frac12(1-1/(2m))\log y\ge(\beta_2/d)(y-1)$
on these intervals. The ratio $\log y/(y-1)$ is decreasing and
$d\log(1.01d)/(1.01d-1)$ is increasing. Checking the endpoints
uses $\log(3.03)>1.10$ and $\log(10.1)>2.30$.
For $y>1.01d$ we have $F(y)\le c/3$ for all sufficiently large $m$
uniformly. Indeed the proof of (7) gives the more precise estimate
$$
 c_d\gg m^{-1/2} F(1) d^{-(m-1/2)/2}
                    (1+2\pi/\sqrt m)^{-(m-1/2)} .
$$
Compare with the second bound of (7).

It follows that, with $y=dr$, globally
$$
 F(dr)-c\le \sum_{j=1}^2\big(A_j^m e^{-m\beta_j r}-c/3\big).
$$
Set $g=(c/3)^{1/m}\ge .73/\sqrt d$ for all sufficiently large $m$
by (7). Both terms satisfy $A_j-g\le(1-\eta)\beta_j$
with an absolute $\eta>0$. For $j=1$ the required strict margin
follows from
$$
 .312d+.73/\sqrt d\ge 3(.312\cdot.73^2/4)^{1/3}>1.032
$$
and continuity in the coefficient $.312$.
For $j=2$ and $1\le d\le3$ we have $A_2<.95$ for large $m$ by
(6), while $3(.25\cdot.73^2/4)^{1/3}>.95$.
For $3<d\le10$ we have $A_2<.97<.8+.73/\sqrt{10}$.
For $d>10$ even $A_2<.82$ suffices.
Using (2) and (4), the left side of (3) divided by $p^m$
is therefore exponentially small. Since $c_d\le F(1)$ in this range,
(3) and hence (1) follow.

## Thresholds for mixtures beyond the first turning radius

A weaker aggregate condition than the componentwise supremum
also suffices for (1). For $m$ large put
$$
 c_d^{\rm ref}=
 \begin{cases}
  F(d)&d\le1,\\
  e^{-m^{3/4}} F(1)d^{-(m-1/2)/2}&d>1 .
 \end{cases}
$$
Then the obstruction (1) holds whenever $c$ is at least the mean
of $c_d^{\rm ref}$ over the mixture. In fact (3) remains valid
for a single step with this reduced threshold. For $d>1$ the proof
uses only $(c/3)^{1/m}\ge .73/\sqrt d$, $1-c$ bounded below,
and $F(y)\le c/3$ for $y>1.01d$. All three still hold by (6) and
(7), since $e^{m^{3/4}}Cm(1.01)^{-(m-1/2)/2}\to0$.
Now take averages as in (3).
For a packing upper bound one of course also needs the chosen
threshold to bound the actual multiplier on $|\xi|\ge R$.

For example, the actual threshold is sufficient if every step has
$\sqrt d\le1+(7/5)m^{-2/3}$.
For $d>1$ in this range put $y=m^{2/3}(x-1)$ and
$V(y)=w(x)/w(1)$ as in the oscillator calculation above.
We have $V'(0)\ge-m^{-2/3}/2$ and
$$
 V''(y)=-m^{2/3}k(x)V(y),\qquad
 0\le m^{2/3}k(x)\le 2y+O(m^{-1/3}).
$$
The coefficient bound uses $k'(x)\le2$.
The same integral comparison at the end of
[the antipodal proof](antipodal.md) gives $V(y)\ge.05$
for $0\le y\le7/5$.
Thus $F(d)\ge .05F(1)d^{-(m-1/2)/2}\ge c_d^{\rm ref}$ for
these steps. The value of the mixture at $|\xi|=R$ already
dominates the required reference average.
