# Spectral multipliers

Two classes of multiplier preserve the obstruction from
[the universal argument](universal.md). The statements below
concern numerical trial quotients. Thus they also apply when
the actual proof uses a lower estimate for their Rayleigh
numerators. We make no assertion about general linear programming
bounds.

## Euclidean heat mixtures

Let $W(y)=\int e^{-ty}\,d\nu(t)$, $y\ge0$, with $\nu$ a probability
measure on $[0,\infty)$ giving positive mass to $(0,\infty)$.
For $R>0$ set $s=W(R^2)$. Given a square integrable compactly
supported positive semidefinite matrix trial $B$, write
$$
 Q=\int\operatorname{tr} B(W(-\Delta)-s)B>0.
$$
Here $W(-\Delta)$ multiplies by $W(|\xi|^2)$ in angular frequency.
The [heat graph expression](heat.md) obeys
$$
 \boxed{\quad
 \frac{V_n R^n}{(4\pi)^n}\frac{(1-s)\|\int B\|_{\rm HS}^2}{Q}
 \ \ge\ \frac{n+2}{2}(1+2/n)^{n/2}
                  \frac{V_n n^{n/2}}{(2\pi)^n}.\quad} \tag{1}
$$
This includes every $t>0$ in (2) of the heat graph proof, as well
as arbitrary finite positive mixtures of such multipliers.
For a finite mixture the upper bound argument there works unchanged
by summing the periodizations. A constant summand cancels.
For arbitrary $\nu$ the estimate (1) on the quotient needs no
periodization assumption.

Indeed set $b=R^2$ and $D(y)=(W(y)-W(b))/(b-y)$ with the
continuous value at $b$. It is a positive mixture of exponentials
since the divided difference of one exponential equals
$\int_0^t e^{-uy-(t-u)b}\,du$. Thus $\log D(y)$ is convex by
Hölder's inequality and decreasing. The chord through $0,b$
lies above it on the intervening interval and below it to the
right. Therefore for $a=\log(D(0)/D(b))/b>0$,
$$
 W(y)-s\le(1-s)(1-y/b)e^{-ay},\qquad y\ge0 .
$$
Apply Plancherel with $C=H_{a/2}B$. This field is positive
semidefinite, has unchanged integral, and satisfies
$Q\le(1-s)\|C\|_2^2(1-E/b)$ with
$E=\|\nabla C\|_2^2/\|C\|_2^2$. The [matrix Nash bound](sharp.md)
applies by smooth compact cutoffs converging to $C$ in $H^1$ and
$L^1$, since $C$ and its derivatives have Gaussian tails.
It yields
$$
 \frac{\|\int B\|_{\rm HS}^2}{\|C\|_2^2}\ge (4n/E)^{n/2}.
$$
Minimizing $(b/E)^{n/2}/(1-E/b)$ over $b>E$ gives the factor
on the right of (1). In particular the entire class has a lower
barrier of order $\sqrt n\,e^{-n\Lambda}$.

## Spherical objectives

Use $K,N,P$ and $\Lambda$ of [the universal proof](universal.md).
Let $\mathbb E$ be expectation in $t=x\cdot y$ under the probability
law $\|K(x,y)\|_{\rm HS}^2\,d\sigma(x)d\sigma(y)/N$.
Given $W(t)\le W(1)=1$ on $[-1,1]$, take a threshold $-1<s<1$ and
$c$ with $W(t)\le c$ for $-1\le t\le s$ and
$\overline W=\mathbb E W(t)>c$. Write
$$
 L_n(s)=\frac{((1-s)/2)^{n/2}}{1-\max(0,2s-1)^n},\qquad
 \mathcal B_W(K,s,c)=L_n(s)\frac{(1-c)P}{\overline W-c}.
$$
For $W(t)=t$, $c=s$ use the shorter notation $\mathcal B(K,s)$.
For a scalar polynomial $h$ with nonnegative coefficients and $h(1)=1$,
$K_h(x,y)=h(x\cdot y)K(x,y)$ is again a positive semidefinite kernel,
since $t^j$ is the Gram kernel of tensor powers. For such a tilt,
$$
 \mathcal B(K_h,s)=L_n(s)
           \frac{(1-s)P}{\mathbb E[(t-s)h(t)^2]} \tag{2}
$$
whenever the denominator is positive.

These quotients include usual spectral trials on the single-type
spherical graph. Multiplication by $t$ in the spherical matrix-coefficient
basis is the full normalized graph $J$, by orthogonality and the
coordinate identity used in [the matrix proof](matrix.md).
Consequently $\overline W$ is $\langle v,W(J)v\rangle/\|v\|^2$
for a trial $v$. For a power series in $t$ with nonnegative summable
coefficients the identity follows from polynomials by uniform
convergence. Computing instead with $J$ restricted to a finite
set containing the support of $v\ge0$ only decreases this numerator,
by deleting walks of nonnegative weight.

The tilt in (2) preserves the ambient row restriction in
[the latitude theorem](latitude.md) for matrix coefficients with
at most $p-1$ stabilizer rows. Indeed $t^j K(g)$ is implemented by
tensoring the embedding with the vector $o^{\otimes j}$ and taking
the corresponding tensor action. Direct sums with square-root weights
give the tilt. Keeping only the irreducible constituents reached by
the embedding, every remaining one contains a prescribed stabilizer
type and therefore has at most $p$ rows by interlacing.

## Nonnegative powers of the lazy graph

Suppose
$$
 W(t)=\sum_{j\ge0} b_j ((1+t)/2)^j,\qquad
 b_j\ge0,\quad\sum b_j=1,\quad b_0<1.
$$
This includes $e^{\tau(t-1)}$ for $\tau>0$. For $s\ge0$ we have
$$
 \boxed{\quad \mathcal B_W(K,s,c)\ge
          \left(\frac{1+s}2\right)^2\mathcal B(K_h,s)
                   \quad} \tag{3}
$$
for some nonnegative integer $k$ and $h(t)=((1+t)/2)^k$.
Indeed we may take $c=W(s)$ since the quotient is nondecreasing
in $c$. Put $r=(1+t)/2$, $u=(1+s)/2$ and
$D(t)=(W(t)-W(s))/(t-s)$, extended continuously to $s$.
This has a power series with nonnegative coefficients in $r$
by the geometric sum identity. Therefore $\log D$ is convex in
$\log r$ by Hölder. Set
$$
 a=\frac{\log D(1)-\log D(s)}{-\log u},\qquad k=\lceil a/2\rceil .
$$
The chord on $[\log u,0]$ gives
$D(t)\le D(s)(r/u)^a$ for $t\ge s$, with the reverse inequality
for $t<s$. Raising $a$ to $2k$ preserves both directions.
By continuity at $r=0$ we have on the full interval
$$
 W(t)-W(s)\le D(s)u^{-2k}(t-s)h(t)^2,\qquad
 D(s)u^{-2k}\le u^{-2}D(1).
$$
Integrate to obtain (3). For $s<0$ the elementary estimate
$\mathcal B_W\ge 2^{-n/2}$ follows from $P\ge1$ by block positivity.
Thus all these multipliers preserve the $\sqrt n\, e^{-n\Lambda}$
lower bound up to an absolute factor, and preserve the Airy lower
estimate with the same row dependence.

## Nonnegative powers of the original graph

Now let $W(t)=\sum b_j t^j$ with the same coefficient conditions.
No monotonicity on the negative axis is required. In this case
there is an absolute $C$ such that for $s\ge1/10$ one has
$$
 \boxed{\quad \mathcal B_W(K,s,c)\ge
 n^{-C}\mathcal B(K_h,s'),\qquad
 s'=s-\frac{1-s}{10n}\quad} \tag{4}
$$
for some polynomial $h(t)=t^k((1+t)/2)^l$. Thus the loss in the
universal and Airy barriers is at most $O(\log n)$ on the log scale.
For $s<1/10$ we have $\mathcal B_W\ge(9/20)^{n/2}$, exponentially
larger than $e^{-n\Lambda}$.

Set $U(t)=(W(t)-c)(1-W(s))/(1-c)\le W(t)-W(s)$ pointwise.
Use the chord construction above with $r=t,u=s$ on $0\le t\le1$.
Write $d=s-s'$, $b=(1+s)/2$, $C_0=D(s)s^{-2k}$, so
$C_0\le s^{-2}D(1)$. Choose the least integer $l\ge0$ with
$$
 b^{2l}\ge 3\cdot2^{-2l},\qquad
 \frac4s(1-s/2)^{2l}\le d .
$$
Let $H(t)=t^{2k}((1+t)/(1+s))^{2l}$.
For $t\ge0$ the extra factor is above 1 for $t>s$ and below 1
for $t<s$, so
$$
 U(t)\le W(t)-W(s)\le C_0(t-s)H(t).
$$
For $t=-u\in[-s/2,0)$, use $W(-u)\le W(u)$ and
$(s+u)/(s-u)\le3$. The choice of $l$ then gives
$U(-u)\le -C_0(s+u)H(-u)$.
For $t<-s/2$ use only $U(t)\le0$.
The resulting omission can be absorbed by the change of threshold.
Indeed
$$
 \mathbb E[(s'-t)H(t)\mathbf 1_{t<-s/2}]
 \le \frac4s((1-s/2)/(1+s))^{2l}
       \mathbb E[|t|^{2k+1}\mathbf 1_{t<0}].
$$
Every odd moment $\mathbb E t^{2k+1}$ is nonnegative, since the
scalar kernel $t^{2k+1}\|K(x,y)\|_{\rm HS}^2$ is positive semidefinite
by tensor products and its integral is nonnegative by finite sampling.
Consequently the last expectation is at most
$\mathbb E[t^{2k+1}\mathbf 1_{t\ge0}]$.
For $t\ge0$, $t^{2k+1}\le(1+s)^{2l} H(t)$. Thus the omission
costs at most $d\mathbb E[H(t)\mathbf 1_{t\ge0}]$ in units of $C_0$,
giving $\mathbb E U\le C_0\mathbb E[(t-s')H(t)]$.
In particular (2) at $s'$ has positive denominator, with
$h(t)^2=b^{2l} H(t)$. We obtain
$$
 \frac{\mathcal B_W(K,s,c)}{\mathcal B(K_h,s')}
 \ge s^2 b^{2l}\frac{1-s}{1-s'}\frac{L_n(s)}{L_n(s')}.
$$
The last two ratios together are at least
$(1+1/(10n))^{-1-n/2}$ by monotonicity of the radial denominator.
Since $l=O(\log(n/(1-s)))$ and $-\log b=O(1-s)$,
$b^{2l}\ge n^{-O(1)}$ uniformly even at extremely small angles.
This finishes (4).
