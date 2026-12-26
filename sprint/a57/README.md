# Finite packing exponents from averaged representation graphs

The [scaled-profile theorem](uniform.md) gives the best thresholds here,
including $r=.6043$ from 8,411,000, $r=.60439$ from 238,940,000,
and $r=.6044$ from 19,980,000,000. It also gives an explicit
cube-root correction at the limiting LP exponent.
[The simultaneous limit](hierarchy.md) and its [fixed-level
version](optimality.md) explain the leading correction and the
scope of the matching graph lower estimate.

## Single-type estimates

For **all** equal-ball packings in every integer dimension $n\ge n_0$,
$$
 \Delta_n<e^{-.05}\,2^{-rn}
$$
for each row of this table.

| $r$ | $n_0$ | number $p$ of ambient rows |
|---|---:|---:|
| .6043 | 8,425,000 | 4 |
| .60439 | 240,650,000 | 6 |
| .6044 | 20,100,000,000 | 9 |
| .6044005 | 868,000,000,000 | 9 |
| .60440054 | 32,400,000,000,000 | 9 |

[Mixing stabilizer weights](mixed.md) lowers the .6044 threshold to 20 billion.

The graph inputs are the orthogonal group construction of *Ten Advances*,
chapter 2, and the [radial refinement](../a34/blocks.md). The new step
is to average inequalities for different integer vertices and stabilizers.
This makes the angular estimate an ordinary integral over a tilted
parallelepiped and removes the first-order losses from rounding.
Its evaluation costs $O(p^2)$ arithmetic operations even though the
graphs could be enormous. The direction normal to the tilted face
uses a compact approximation to an Airy profile. Exact rational
polynomial moments suffice.

Run from the root with python-flint

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 10 venv/bin/python -B sprint/a57/check.py
~~~

[check.py](check.py) uses 192-bit Arb and rational polynomial arithmetic.
The values used below are the interlaced lists $a_1,b_1,\ldots,b_{p-1},a_p$
in [rows.txt](rows.txt), after the initial row count, and the five
choices of $n_0,p,r,L,(w_2,\ldots,w_p)$ in `cases` in the script.
A different [audit](audit.md) treats the lower exponent 0.60.

## 1. Graph bound and the first row

Use the [Casimir formulas](../a34/casimir.md) for a finite set of
integer ambient weights $\lambda=(\lambda_i)_{i=1}^p$ and a fixed
integer stabilizer weight $\mu=(\mu_j)_{j=1}^{p-1}$, with strict
interlacing $\lambda_i>\mu_i>\lambda_{i+1}$ and $\lambda_p>0$.
Here $n\ge10000$ and $2p+4\le n$. Write
$$
 m=n-2p-1,\quad d_i=p-i+1/2,\quad f_j=p-j,
 \quad H_i=m/2+\lambda_i+d_i,\quad G_j=m/2+\mu_j+f_j,
 \quad \rho=(m+1)/2.
$$
Write $D_\lambda$ and $d$ for representation dimensions, $J$ for the
symmetric graph with geometric means of the forward and reverse
transition probabilities on unit edges. For any nonnegative nonzero
$v$ write
$$
 N=\sum v_\lambda^2,\quad q=v^T Jv/N,\qquad
 P=\frac{(\sum v_\lambda\sqrt{D_\lambda/d})^2}{N}.
$$
We will use
$$
 \log\Delta_n\le 1+\log((n+2)/3.76)+\log P+\frac n2\log((1-q)/2).
 \tag{1}
$$
It suffices that $\lambda_1+p-1\le n-2p$ throughout the graph.

Here is why this first-row hypothesis works for any $p$. Put
$$
 R_i=\prod_{j<p}\big(H_i^2-(G_j+1/2)^2\big)\Big/
 \prod_{l\ne i}(H_i^2-H_l^2).
$$
These are nonnegative by interlacing and sum to one by partial fractions.
By (76), the probability of decreasing row $i$ is at most
$R_i(H_i-\rho)/(2H_i)$. Indeed each numerator factor
$(H_i-1/2)^2-G_j^2$ has the same sign as the corresponding factor
in $R_i$ and no greater magnitude, as is seen by factoring both
differences of squares. Thus the sum of decreasing probabilities is
at most $(H_1-\rho)/(2H_1)\le1/3$. The full transition matrix tested
on $2^{-\sum\lambda_i/2}$ has coordinate ratios at most $2\sqrt2/3$,
a bound preserved by restriction. Similarity gives spectral radius
below .95. The remaining steps of the [radial theorem](../a34/blocks.md)
use only this spectral estimate and the [kernel identities](../a34/README.md),
which hold for these interlacing rows. Applying that theorem and
$(1+2/n)^{n/2}\le e$ gives (1).

Let $A(x)=x(1+x)$, $H(x)=\log(1+x)+x\log(1+1/x)$ and $h=H'$.
Define
$$
 F_i(a,b)=\frac{\sqrt{A(a_i)}}{1+2a_i}
 \frac{\prod_{j<p}(A(a_i)-A(b_j))}
 {\prod_{l\ne i}(A(a_i)-A(a_l))},
 \quad Z=1-2\sum_iF_i,\quad U=\sum_iH(a_i)-\sum_jH(b_j).
$$
At the midpoint $\lambda'$ of an edge increasing row $i$ one has
$$
 J_e\ge F_i((\lambda'+d_\bullet)/m,(\mu+f)/m).
 \tag{2}
$$
In (76), the geometric mean of the two prefactor numerators is
$\sqrt{(H_i+\rho)(H_i+1-\rho)}$, with $H_i$ at the lower end.
The remaining numerator factors are $|(H_i+1/2)^2-G_j^2|$.
For the denominator replace $2\sqrt{H_i(H_i+1)}$ by $2H_i+1$
and bound the geometric means of the factors $|H_i\pm H_l|$
separately by their arithmetic means. Dividing by powers of $m$
gives (2).

## 2. Continuous profile and sampling

Set $u_i=h(a_i)=\log(1+1/a_i)$. Take $P_0(s)$ on $[0,1]$ to be
$s$ times the Bernstein polynomial of degree 12 with coefficients
`c` from `moments()` divided by 100000. Extend by zero off this
interval. It vanishes at both ends and $0\le P_0(s)\le s$ on $[0,1]$.
Write $I_0=\int P_0^2$, $T_0,V_0$ for the mean and variance in
density $P_0^2/I_0$, and $K_0=\int (P_0')^2/I_0$. Use the unit
$L^2$ profiles
$$
 \phi(t)=\frac{P_0(t/L)}{\sqrt{LI_0}},\qquad
 \psi_i(z)=\frac{\cos(\pi z/(2w_i))}{\sqrt{w_i}}
 \mathbf 1_{|z|<w_i}\quad(i\ge2).
$$
Their weak derivatives are square integrable. Set
$$
 \tau=LT_0,\quad t=\tau-u\cdot x,\qquad
 V(x)=\phi(t)\prod_{i\ge2}\psi_i(x_i).
$$
Let $B=\max(\tau,L-\tau)$, $B_i=w_i$ for $i\ge2$,
$B_1=(B+\sum_{i\ge2}u_i w_i)/u_1$. On the support $|x_i|\le B_i$.
The integral of $V^2$ is $1/u_1$ by the change of variables
$x\mapsto(t,x_2,\ldots,x_p)$. For the probability density $u_1 V^2$
the coordinates have zero mean, with variances
$$
 v_i=(1/3-2/\pi^2)w_i^2\quad(i\ge2),\qquad
 v_1=(L^2V_0+\sum_{i\ge2}u_i^2v_i)/u_1^2 .
$$
Here $v_i$ is a scalar variance and $v_\lambda$ a graph entry.

Independently round each $mb_j-f_j$ to the two adjacent integers
with its original value as expectation, giving $\mu_j=mb_j-f_j+\epsilon_j$.
Independently choose each $\eta_i$ with triangular density
$(1-|z|)_+$, and put
$$
 x=\lambda+d_\bullet-ma-\eta,\qquad v_\lambda=V(x).
$$
The script verifies the label restrictions of Section 1 uniformly
via intervals containing all $1/m\in[0,1/m_0]$ where $m_0=n_0-2p-1$.

For any fixed translation $c$ the operation
$\mathbb E\sum_{\lambda\in\mathbb Z^p}$ on $x=\lambda+c-\eta$
gives Lebesgue measure in $x$. Conditionally at $x$, the $\eta_i$
are independent, centered and have second moment at most $1/4$.
Indeed for each coordinate the two possible errors are $z,z-1$
with weights $1-z,z$ for some $z\in[0,1]$. This also explains the
same moment bounds on $\epsilon_j$. We may take $c=d_\bullet-ma$
for vertices or add half a basis vector for edge midpoints.

Consequently $\mathbb E N=1/u_1$. Average (1) with probability
weight $u_1 N$, writing $\mathbb E_*$ for this average and omitting
any zero-norm samples. Both $\mathbb E_*\eta$ and
$\mathbb E_*\epsilon$ vanish. Also $-\mathbb E_*\log N\le\log u_1$
by convexity of $z\log z$.

## 3. Averaging the edges

Write $F_i=F_i(a,b)$, $g_i=\partial_{a_1}\log F_i$ and
$$
 e_i=\frac{u_i^2 K_0}{2L^2},\qquad
 c_i=e_i+\begin{cases}0&i=1,\\ \pi^2/(8w_i^2)&i\ge2.\end{cases}
$$
For each edge direction let $dM_i(x)=u_1 V(x-\mathbf e_i/2)
V(x+\mathbf e_i/2)\,dx$, where $\mathbf e_i$ is a basis vector.
The mass is between $1-c_i$ and 1. In fact for a unit profile $f$
the integral of $f(z-y/2)f(z+y/2)$ is at least
$1-y^2\int|f'|^2/2$ by Cauchy–Schwarz on the difference. Apply
this separately to the longitudinal and transverse variables, whose
overlaps lie in $[0,1]$.

All $\int x_j\,dM_i$ with $j\ge2$ are zero by evenness in the
transverse variables. Also $|\int x_1\,dM_i|\le (B+u_i/2)e_i/u_1$.
To see this consider the first moment of $\tau-t$ in the product of
$\phi(t\pm u_i/2)$. In the mean of their squares this moment is
zero. The difference is half the square of the difference of the
profiles, with integral at most $e_i$. For this estimate the bound
$|\tau-t|\le B+u_i/2$ holds on the union of the two translated
supports. Finally
$\int x_i^2\,dM_i\le v_i+1/4$ by bounding the product by the
mean of squares after shifting $x_i$.

Put $D(q,r)=1/(2q(q-r/m_0))$ and $r_i=B_i+1$. Define
$$
 Q_i=\frac{v_i+1/2}{2}\big(D(a_i,r_i)+D(1+a_i,r_i)\big)
 +(v_i+3/4)\sum_{j<p}\big(D(|a_i-b_j|,r_i+1)
 +D(1+a_i+b_j,r_i+1)\big).
$$
All denominators are checked positive. Then
$$
 \mathbb E_* q\ge 2\sum_i F_i\left(1-c_i-
 \frac{|g_i|(B+u_i/2)e_i}{m u_1}-\frac{Q_i}{m^2}\right).
 \tag{3}
$$
Indeed, (2) at the sampled midpoint gives $F_i$ at
$a+(x+\eta)/m,b+\epsilon/m$. Factor every difference of $A$'s into
two affine factors with the appropriate signs. For each positive
numerator factor changing from $q$ to $q+z/m$, $|z|\le r$, use
$$
 \log(1+z/(mq))\ge z/(mq)-D(q,r)z^2/m^2,
$$
by integration of the log derivative. For denominator factors use
the tangent upper bound. Exponentiating with $e^y\ge1+y$ and
integrating against $M_i$ gives (3). The linear term involves only
$g_i$ by the centering identities. The quadratic terms use
$\int\mathbb E[(x_i+\eta_i)^2\mid x]dM_i\le v_i+1/2$, increasing
to $v_i+3/4$ when adding or subtracting $\epsilon_j$.
The sampling identity applies because each edge is counted by its
lower vertex, with both entries nonzero exactly on the overlap.

## 4. Bounding the dimension cost

Use $X_i=\lambda_i/m$ and $Y_j=\mu_j/m$ and $T=1/m$.
For a vector $z$ and $l=2p+1$ (ambient) or $2p$ (stabilizer) set
$t_i=l-1-2i$. Define the product
$$
 W_l(z)=\prod_i M_i(z_i)\sqrt{1+1/z_i}
 \prod_{i<j}\left(1-
 \frac{z_j(z_j+1+(l-2j)T)}
 {(z_i+(j-i)T)(z_i+1+(l-i-j)T)}\right),
$$
where
$$
 M_i(y)=\begin{cases}
 (1+2y)(1+y)^{t_i} & l=2p+1,\\
 (1+2y/(1+(t_i+1)T))(1+y/(1+t_iT))^{t_i}&l=2p .
 \end{cases}
$$
Let $W$ be an upper bound on
$W_{2p+1}(X)/(\sqrt{2\pi}\,W_{2p}(Y))$. By the
[Weyl product](../a35/README.md), the pair terms are exact.
Each harmonic term has binomial $\binom{m+t_i+my}{my}$, whose ratio
to $\binom{m+my}{my}$ is between $(1+y/(1+t_i T))^{t_i}$ and
$(1+y)^{t_i}$. Its remaining harmonic prefactor is
$1+2y/(1+(t_i+1)T)$. The Stirling binomial bound in
[a50's proof](../a50/README.md) applies, giving the square root
in $W_l$ with a net $(2\pi m)^{-1/2}$ for the extra ambient row.

Use the upper tangent to $H$ at each $a_i$, and for $-H$ at $b_j$
use the tangent plus the second-order bound from
$-H''(y)=1/A(y)$. Choose
$$
 D_0=-\sum_i u_i d_i+\sum_j h(b_j)f_j,
 \qquad D_1\ge\frac1{m_0}\sum_j
 \left(\frac{1+1/Y_j}{12}+\frac{(f_j+1)^2}{2 A(Y_j)}\right)
$$
uniformly on the label intervals, which include $b_j$.
The first term in $D_1$ accounts for the Stirling lower bound on
the stabilizer. Then
$$
 \log(D_\lambda/d)\le
 mU-\tfrac12\log m+\log W+D_0+D_1+\tau-t+
 u\cdot\eta-\sum_j h(b_j)\epsilon_j.
$$

Uniformly for each shifted lattice,
$$
 \sum_\lambda V(x)e^{-t/2}\le S=
 \frac{2\exp(-1+u_1/(2(e^{u_1/2}-1)))}
 {(1-e^{-u_1/2})\sqrt{I_0 L^3}}
 \prod_{i\ge2}\frac1{\sqrt{w_i}\sin(\pi/(4w_i))}.
$$
First sum over $\lambda_1$, using $\phi(t)\le t/\sqrt{I_0 L^3}$
for $t\ge0$. The sum of $(y+ku_1)e^{-(y+ku_1)/2}$ over nonnegative
integers $k$ is maximized at $y=2-u_1/(e^{u_1/2}-1)$, yielding
the first factor. The transverse bounds follow by summing a finite
geometric progression of complex exponentials and taking the modulus.
Thus
$$
 \mathbb E_*\log P\le mU-\tfrac12\log m+
 \log(u_1 S^2 W)+D_0+D_1+\tau.
 \tag{4}
$$

## 5. Final comparison

Take the upper tangent to $\log((1-q)/2)$ at $q=1-Z$ and use
(3) and (4). Put
$$
 E=U+r\log2+\tfrac12\log(Z/2)+\sum_i F_i c_i/Z.
$$
For $n\ge n_0$ the log of $2^{rn}\Delta_n$ is bounded above by
$$
 nE+1+\log((n+2)/3.76)-(2p+1)U-\tfrac12\log m_0
 +\log(u_1 S^2W)+D_0+D_1+\tau
 +\frac{n_0}{m_0 Z}\sum_i F_i
 \left(\frac{|g_i|(B+u_i/2)e_i}{u_1}+\frac{Q_i}{m_0}\right).
$$
Here $n/m$ decreases with $n$. The script checks this expression
below $-.05$ at $n_0$ and checks $E+1/(n_0+2)<0$.


## Search and reproducibility

[search.py](search.py) is optional. It uses mpmath, NumPy and SciPy
to suggest the interlacing rows, fit the Bernstein profile by minimizing
the half-line energy, and locally optimize the longitudinal lengths,
transverse widths and stabilizer radii. For at most five rows, the
starting points come from [the earlier asymptotic search](../a35/asymptote.py).
Higher rows use logarithmic extrapolation, BFGS and root polishing on
the gradient of the exponent. The search can report a precision loss
even when the subsequent root polishing succeeds. The rounded decimal
choices used in the certificates are recorded directly in the verifiers.
No optimization step or assertion of global optimality enters those
verifiers.
