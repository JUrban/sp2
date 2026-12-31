# Exact compatibility between scales

The [projection theorem](../projection/translates.pdf) also produces
a family of matrices that can be compared at different scales.
Here we keep all weights equal. The mean diagonal is known, while
the diagonal may vary from site to site. This leads to a test on the
*same* pair data in many Gaussian scales.

## The physical matrix

Use the notation of that theorem with $X$ a union of $N$ translates
of $\Lambda=L\mathbb Z[i]^d$ of density $\delta$. For now write $a$
for a positive scale with $m=aL^2$ integral and $N\ge m^d+d$.
Take representatives as in Lemma 2, all weights one, and use
$$
 G_a(x,y)=\exp\{\pi a(y^*x-(|x|^2+|y|^2)/2)\}.
$$
This is the complex conjugate of the Gram matrix in the
[spectral test](../kernel/kernel.pdf). It acts boundedly on
$\ell^2(X)$ by the Gaussian row bound. Let $P_a$ project onto the
closure of its range.

**Claim.** $P_a$ is diagonally unitarily conjugate to the site
projection of Sections 3–4. In particular its diagonal has mean
$p_a=a^d/\delta$. The averaged law of its squared entries, divided
by $p_a$, satisfies (1.2) with scale $a$. The atom at zero is now
at least $p_a$, by the mean square inequality. The projection
entries have rapid decay.

To check the claim, use the unweighted evaluation matrix $Y(z)$
from (2.2). Take Fourier coefficients as in (3.1) of
$$
 R(z)=e^{-\pi a |z|^2}Y(z)Y(z)^* .
$$
Use the exponential for a single pairing here. In the entry indexed by two arbitrary representatives
$x,y$, the coefficient of $\chi_{x-y}$ times
$e^{\pi a(|x|^2+|y|^2)/2}$ equals
$$
  \mathbb E_z e^{-\pi a(|z|^2+y^*z+z^*x)}
       f(z+x) f(z+y)^* .
$$
This is entire in $x$ and antiholomorphic in $y$. On $x=y$ its
value is $C_a e^{\pi a |x|^2}$ with
$C_a=\mathbb E_z e^{-\pi a |z|^2} f(z)f(z)^*>0$, by translation
of a periodic integrand. Consequently it equals
$C_a e^{\pi a y^*x}$ everywhere. For example, identify its
coefficients by the power series on the diagonal in $x,\bar x$.

Changing a representative by an element $\ell$ of $\Lambda$
only multiplies the row of $Y$ by a constant phase. Indeed, the
unitary $M_\ell$ in (2.1) is scalar by the two generator formulas
and $m\mathbb Z[i]^d$ in units of $L/m$. Hence the Fourier
coefficient operator of $R$ is $C_a G_a$ up to conjugation by
these row phases. These matrices of functions multiply by ordinary
convolution on the site side. More explicitly, on the function
side remove $\chi_{x_i-x_j}$ to obtain a periodic matrix, and
apply the Fourier series isometry on the period index of each
orbit. Under that isometry the range projection of $R$ acts by
the projection onto the columns of $Y(z)$ with the same phases
removed. This proves the claim. The proof of (1.2) there never
uses balancing. All averages of products of entries below are
taken on the physical matrices after undoing the phases.

## A positive contraction with prescribed range

Use any finite family of admissible scales, simultaneously generic.
A finite collection of positive rational scales below
$\delta^{1/d}$ can be tested for upper bounds by choosing $L^2$
a large common multiple of the denominators and approximating
by cubic packings with strict separation.

For $0<s<t$ set $h=t-s$ and form the entrywise product
$T=P_s\circ G_h$. Then
$$
              0\preceq T\preceq P_t,\qquad P_t T=T. \tag{1}
$$
In fact, Schur multiplication by a positive matrix of unit diagonal
preserves the operator interval $[0,I]$. Every column of $P_s$
is an $\ell^2$ limit of finite linear combinations of columns of
$G_s$. A product of one column of $G_s$ and one of $G_h$ is
proportional to a sampled Gaussian times a holomorphic exponential
at scale $t$. Such a sample is in the closed range of $G_t$, even
when the center of the exponential is not a site. To see this,
write $G_t=V_t V_t^*$ using the map from the square-summable
monomial coefficients to the values of the holomorphic functions
times the Gaussian at the sites. Boundedness follows from the
Gram bound. The closed ranges of $G_t$ and $V_t$ agree by taking
orthogonal complements. Passing to the limit proves (1).

In particular, for every site $x$,
$$
  \sum_y\overline{P_t(x,y)} P_s(x,y) G_h(x,y) = P_s(x,x).
                                                               \tag{2}
$$
The same sum is zero after multiplication of the summand by any
antiholomorphic polynomial in $y-x$ vanishing at zero. Indeed
the product of the column at $x$ with its conjugate polynomial
in the varying site is still sampled from holomorphic functions,
by using the same argument with a polynomial times an exponential.
Here and in (2), when using rows one conjugates the column argument.

There is also a simple pointwise inequality. Write $q_j=P_j(x,x)$.
Cauchy–Schwarz in (2) off the diagonal gives, at minimum distance
two,
$$
   q_s^2(1-q_t)^2
    \le q_t(1-q_t)\sum_{y\ne x}|P_s(x,y)|^2 e^{-\pi h |x-y|^2}
    \le q_t(1-q_t)e^{-4\pi h}q_s(1-q_s).
$$
Thus the odds $q_j/(1-q_j)$ grow at least exponentially with
rate $4\pi$ wherever finite and positive.
## Laguerre inequalities and the simultaneous test

Write $Q_n(u)=L_n^{d-1}(u)/\binom{n+d-1}n$. The matrix
$$
     G_{h,n}(x,y)=G_h(x,y)\,Q_n(\pi h |x-y|^2)
$$
is positive with unit diagonal for every $n\ge0$. For a direct
proof put $\epsilon(u)=(u^\alpha/\sqrt{\alpha!})_\alpha$.
At label $w=\sqrt{\pi h}\,x$ use the vectors given by coefficients
of $z^\alpha/\sqrt{\alpha!}$ in
$e^{-|w|^2/2-w^*z}\epsilon(w+z)$. Pair the generating function
at $v=\sqrt{\pi h}\,y$ in variable $u$ with this one. The result is
$$
  G_h(x,y)\,\exp\{u^*z+u^*(w-v)-(w-v)^*z\}.
$$
Equal coefficient indices give the product of ordinary Laguerre
polynomials in the squared coordinate differences, by expanding
the three exponentials. Summing these products over $|\alpha|=n$
gives $L_n^{d-1}(|w-v|^2)$, by multiplying the generating
functions $(1-r)^{-1}\exp(-q r/(1-r))$. Thus averaging gives
the stated matrix.

Form $T_n=P_s\circ G_{h,n}$, or $T_n=G_{t,n}$ when $s=0$.
Its mean diagonal is $p_s$ in the first case and one in the
second. The diagonal mean of $P_t T_n$ is real and lies between
zero and the mean diagonal of $T_n$. Indeed simultaneous
translation by a period conjugates both factors by the same
diagonal unitary, by the explicit Gaussian phases, so their
averages can be taken on increasing boxes of periods. On each
finite box the trace of the product of compressions is between
zero and the trace of the second factor by positivity. The
boundary discrepancy per site tends to zero by rapid decay.
At $n=0$ the upper bound is attained by (1), or by the definition
of $P_t$ when $s=0$.

For a finite set of positive scales with an additional index zero,
at every ordered pair put
$$
   v_0(x,y)=1,\qquad
   v_s(x,y)=P_s(x,y)\exp\{-i\pi s\,\operatorname{Im}(y^*x)\}
/\sqrt{p_s}\qquad(s>0).
$$
For each squared distance $u$, form the real positive semidefinite
matrix $F(u)$ with entries equal to the sum of
$\operatorname{Re}(v_s\overline{v_t})$ over pairs at $u$ per site,
using the first endpoint in one period. The $00$ entry is the
original pair count per site, including one at zero. Also
$F_{0t}(0)=\sqrt{p_t}$ and $F_{tt}(0)\ge p_t$ for $t>0$.
For $0\le s<t$ one now has
$$
   0\le
   \sum_u F_{st}(u)e^{-\pi(t-s)u/2} Q_n(\pi(t-s)u)
   \le
   \begin{cases}
     1/\sqrt{p_t}&s=0,\\
     \sqrt{p_s/p_t}&s>0,
   \end{cases}
$$
with equality on the right at $n=0$. Each positive diagonal
$F_{tt}$ has total mass one, first moment $d/(\pi t)$, and
its rotationally uniform distribution on the corresponding spheres
has Fourier transform at least $e^{-\pi|\xi|^2/t}$. The comparison
is obtained by averaging (1.2) over directions.
These are the constraints tested in [the experiments](README.md).
## An additional check using differences of operators

For a strictly increasing list of positive scales $a_j$ define
$D_1=P_{a_1}$ and
$$
     D_j=P_{a_j}-P_{a_{j-1}}\circ G_{a_j-a_{j-1}},\qquad j>1 .
$$
These are positive by (1). For $0<i<j$ the mean trace of
$D_j (D_i\circ G_{a_j-a_i,n})$ is nonnegative, by the same
compression argument. This is still true with the second factor
conjugated by a diagonal plane wave and averaged over directions,
since it remains positive. Also use this test with the first scale
zero by taking just $D_j$ against $G_{a_j,n}$. In the matrices
$F(u)$ use the linear combinations
$$
 \sqrt{p_j}\,v_{a_j}
   -e^{-\pi (a_j-a_{j-1})u/2}\sqrt{p_{j-1}}\,v_{a_{j-1}}
$$
for $j>1$. This gives the extra checks in [delta.py](delta.py).
