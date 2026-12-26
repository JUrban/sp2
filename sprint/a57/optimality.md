# The leading correction for localized graph bounds

The finite thresholds in [uniform.md](uniform.md) approach a barrier
of the graph method. This note identifies its leading correction in the
regime of a fixed number of rows with all scaled lengths and gaps in a
compact subset of the strict interlacing region. It is a theorem about
the **numerical value of the graph bound**. It makes no lower-bound
claim about actual packing densities or other LP methods.

## Result

Let $p$ be fixed, and $K$ a compact subset of
$a_1>b_1>\cdots>b_{p-1}>a_p>0$. Use the functions of
[the averaged graph proof](README.md) to define
$$
 E=U+\tfrac12\log(Z/2),\qquad
 T=\frac{\sum_i F_i h(a_i)^2}{2Z},\qquad
 E_* =\min_K E,\quad T_* =\min_{K\cap\{E=E_*\}} T .
$$
For each $n$ take the infimum $L_n$ of
$$
 \log P+\frac n2\log((1-q)/2)
 \tag{1}
$$
over nonnegative nonzero vectors on arbitrary finite vertex sets
with $(\lambda/n,\mu/n)\in K$. Here $q$ is the Rayleigh quotient on
the symmetric graph and $P$ is the squared dimension cost from the
averaged graph proof. An empty infimum is $+\infty$.
Let $\alpha$ be the variational ground energy of $-d^2/dt^2+t$ on the
positive half-line with zero boundary value. Then
$$
 \liminf_{n\to\infty}\frac{L_n-nE_*}{n^{1/3}}\ \ge\ \alpha T_*^{1/3}.
 \tag{2}
$$
If a simultaneous minimizer $E=E_*,T=T_*$ is interior to $K$,
the limit exists with equality. Including the
[several-stabilizer formula](matrix.md) in this optimization has
the same conclusions, as do angular-to-packing prefactors of size
$\exp(O(\log n))$.

For any sequence of interlacing tuples, of possibly different
lengths, with $E\to-\tfrac12\log(2\pi/e)$, one has
$$
 T\longrightarrow\frac{\pi^2}6,
 \qquad 2.7600304<\alpha(\pi^2/6)^{1/3}<2.7600317 .
 \tag{3}
$$
Thus the coefficient seen in [the computed bounds](uniform.md)
arises in the order of limits where the dimension goes to infinity
first at each fixed level. The proof of (2) gives no uniformity
as the compact sets or the number of rows vary.

## An elementary half-line estimate

Define $\alpha$ by the infimum of
$\int(|f'|^2+t f^2)/\int f^2$ over nonzero compactly supported
piecewise smooth continuous functions on $[0,\infty)$ vanishing at
zero. Nonnegative functions suffice by piecewise linear approximation
and taking absolute values. The computation in
[airy.py](airy.py) proves $2.338107\le\alpha<2.338108$.
For the upper bound use $P_0(t/7)$ from the averaged
proof. For the lower bound take the degree-128 Taylor polynomial $g$
for $g''=(t-2.3381071)g$ with $g(0)=0,g'(0)=1$. On $[0,8]$ the
script proves $g(t)/t>10^{-6}$ by positive Bernstein coefficients
on four intervals, with the quotient continued at zero. The only
residual terms in $(t-2.3381071)g-g''$ have degrees 127 through
129 and on this interval sum in absolute value to at most
$10^{-13}t$. Also $g'(8)>0$. Extending $g$ by the constant $g(8)$
to the right gives $g''\le (t-2.338107)g$ distributionally.
Completing the square with $f'-fg'/g$ and integrating by parts
gives the lower bound. The boundary term at zero vanishes for
piecewise linear test functions, which suffice by approximation.

For a finitely supported sequence $w_j$, $j\ge0$, let $w_{-1}=0$,
$S=\sum w_j^2$, $D=\sum_{j\ge0}(w_j-w_{j-1})^2$.
Interpolate linearly with values $w_j$ at $j+1$ and zero at
the origin. The interpolant has squared norm $S-D/6$, derivative
energy $D$ and first moment at most $\sum_{j\ge0}(j+1)w_j^2$
by convexity of the square. For $A,B>0$, rescaling the half-line
inequality gives
$$
 AD+B\sum j w_j^2\ge
 \alpha A^{1/3} B^{2/3}(S-D/6)-BS .
$$
The left side dominates $AD$. Hence if $A/n$ and $B$ stay in
fixed compact positive intervals then
$$
 AD+B\sum j w_j^2\ge(\alpha A^{1/3}B^{2/3}-O(1))S .
 \tag{4}
$$

## Lower bound on the graph value

Normalize $\sum v_\lambda^2=1$ and put
$X_\lambda=\log(D_\lambda/d)$. Throughout a compact neighborhood
inside the strict chamber, uniformly as $n\to\infty$,
$$
 X_\lambda=nU(\lambda/n,\mu/n)+O(\log n),\qquad
 X_{\lambda+\mathbf e_i}-X_\lambda=h(\lambda_i/n)+O(1/n),
 \qquad J_{\lambda,\lambda+\mathbf e_i}=F_i+O(1/n).
$$
These follow directly from the harmonic and pair products in the
[Weyl formula](../a35/README.md), taking successive ratios for the
middle assertion, and from the factored Casimir transitions. Extend
$v$ by zero. Include all edges incident to the support, with exact
edge weights from the same formulas. Write $\langle f\rangle$
for the $v_\lambda^2$-average, evaluating functions at the
scaled labels. Then
$$
 1-q=\langle Z\rangle+\mathcal E+O(1/n),\qquad
 \mathcal E=\sum_{\{\lambda,\nu\}}J_{\lambda\nu}
                   (v_\lambda-v_\nu)^2.
$$
This is the row-sum identity. We have $0<Z<1$ uniformly on the
compact set by the positive partial fraction weights below.

It suffices to consider subsequences with (1) at most
$nE_*+O(n^{1/3})$. Since $P\ge\sum v_\lambda^2 e^{X_\lambda}$,
$\log P\ge\langle X\rangle$. Concavity of $\log$ and its uniform
strict curvature on the range of $Z$ give
$$
 (1)\ge n\langle E\rangle+\log P-\langle X\rangle+
 c n(\mathcal E+\operatorname{Var}(Z))-O(\log n)
$$
for some $c>0$. Here $\mathcal E$ is bounded, so the log increment
from adding it to $\langle Z\rangle$ is at least a constant times
$\mathcal E$. Consequently $\mathcal E,\operatorname{Var}(Z)$
and $\langle E-E_*\rangle$ are $O(n^{-2/3})$. Pass to a
subsequence with $\langle Z\rangle\to z_*>0$.
The mass concentrates near the compact set
$K_* = K\cap\{E=E_*,Z=z_*\}$. This follows by compactness and the
two expectation estimates. Expanding just the log increment from
$\mathcal E$ more precisely gives
$$
 (1)\ge nE_*+\log P-\langle X\rangle+
             n\mathcal E/(2z_*)-o(n^{1/3}).
$$

Put $t_\lambda=\log P+10\log n-X_\lambda$ and truncate $v$
to $w=v\mathbf 1_{t\ge0}$. The lost squared mass is at most
$n^{-10}$ by the displayed lower bound on $P$. The difference in
energies is $O(n^{-5})$ by bounded degree and bounded edge weights.
The potential lost in the discarded region is $O(n^{-9})$ since
$X$ and $\log P$ are $O(n)$, the latter by Cauchy–Schwarz and
the polynomial number of labels. It remains to lower bound
$$
 \sum t_\lambda w_\lambda^2+\frac n{2z_*}\mathcal E(w).
 \tag{5}
$$

Fix a small $\epsilon>0$. Localize using finitely many smooth
functions $\chi_j$ supported in balls of diameter at most
$\epsilon$ in the strict chamber, with $\sum\chi_j^2=1$ near
$K$. Such functions follow by dividing ordinary bump functions
by the square root of the sum of their squares. The sum of the
energies for $\chi_j w$ differs from $\mathcal E(w)$ by
$O_\epsilon(n^{-2})$. In fact the difference per edge, apart
from its weight, is
$w_\lambda w_\nu\sum_j(\chi_j(\lambda)-\chi_j(\nu))^2$
using scaled arguments. The potentials add exactly.
Discard balls with closures disjoint from $K_*$. All terms in
(5) are nonnegative and the retained squared mass tends to one.

In each retained ball take positive lower bounds $f_i,h_i$ on
the edge weights and the forward increments of $X$ in direction $i$,
including edges incident to the localized support. They may be
chosen within $O(\epsilon)$ of $F_i,h(a_i)$ at a single point
of $K_*$ touching the closure, for large enough $n$. On any line
in direction $i$ enumerate the sites in reverse order from the last
nonzero entry, so the last site has index 0. At an occupied site
of index $k$ one has $t_\lambda\ge k h_i$, since the last site
has nonnegative $t$ and the segment stays in the ball.

Put $W=\sum_i f_i h_i^2$ and $\omega_i=f_i h_i^2/W$. Assign
a fraction $\omega_i$ of the potential to direction $i$.
Applying (4) on all lines in that direction with
$A=n f_i/(2z_*)$ and $B=\omega_i h_i$ and summing over directions
gives the local squared mass times
$$
 \alpha n^{1/3}\left(\frac{W}{2z_*}\right)^{1/3}-O(1).
$$
At every point of $K_*$ we have $T\ge T_*$. Letting $n$ tend to
infinity and then $\epsilon$ to zero proves (2).
For the matrix graph bound, the minimum defining $q$ is at most
the Rayleigh quotient for any one stabilizer by testing a coordinate
vector at every vertex. Its cost $P$ is at least the corresponding
single-type cost divided by $|\mathcal M|^2$, since $|Y_{ij}|\le1$.
At fixed $p$ the cardinality is polynomial in $n$. This proves
the same lower estimate.

## Attainment

At an interior simultaneous minimizer use the
[averaged profile](README.md) with $w_i=\sqrt n$ in the transverse
directions. Use a normalized nonnegative longitudinal profile
$f$ supported on a fixed bounded interval of the positive half-line
and satisfying $f(0)=0$, then dilate by $(nT_*)^{1/3}$. Piecewise
linear profiles suffice, with the earlier pointwise bound on
$P_0$ replaced by $f(t)\le C_f t$. Center at its mean as before.
All sampled vertices lie in $K$ for large $n$. For the optimization
of (1) itself no radial or spectral prefactor is required. The
dimension prefactors and all lattice sums cost $O_f(\log n)$.
The transverse kinetic and the edge quadratic errors cost $O_f(1)$
since all widths are $O_f(\sqrt n)$ and the chamber is compact.
The two leading corrections are the longitudinal mean and derivative
energy. Thus some sample has (1) at most
$$
 nE_*+(nT_*)^{1/3}\int_0^\infty (t f(t)^2+f'(t)^2)\,dt
       +O_f(\log n).
$$
Taking the infimum over $f$ proves equality.

## A moment identity for the coefficient

Here is a direct identity giving (3). It complements the entropy
formula in *Ten Advances*, chapter 2, Proposition 8.1. Write
$x_i=A(a_i)$, $y_j=A(b_j)$, $c=1/4$, and
$$
 G(t)=t\frac{\prod_j(t+y_j)}{\prod_i(t+x_i)}
     =\sum_i R_i\frac{t}{t+x_i}.
$$
By interlacing, the residues $R_i=\prod_j(x_i-y_j)/
\prod_{l\ne i}(x_i-x_l)$ are positive and sum to one. Use the
probability measures on $0<t<c$
$$
 d\rho=\frac{dt}{\pi\sqrt{t(c-t)}},\qquad
 d\nu=\frac{dt}{\sqrt{c-t}},\qquad d\rho_G=G\,d\rho/Z.
$$
For $t=c\operatorname{sech}^2 u$, $u\ge0$, the first two densities
are $(2/\pi)\operatorname{sech}u$ and $\operatorname{sech}^2u$ in
$u$. Put $x=c/\sinh^2 v=A(a)$, so $v=h(a)/2$ and
$\operatorname{sech}v=2\sqrt{x}/(1+2a)$. The shift identity
$$
 \frac{x}{x+t}\operatorname{sech}u
 =\frac{\operatorname{sech}(u-v)+\operatorname{sech}(u+v)}
        {2\cosh v}
$$
shows $\int G\,d\rho=Z$ and gives
$$
 \int u^2\frac{x}{x+t}d\rho=\operatorname{sech}v\,(\pi^2/4+v^2).
$$
Here $\int u^2d\rho=\pi^2/4$ and $\int u^2d\nu=\pi^2/12$
by the beta integral for $\int_{\mathbb R}e^{su}\operatorname{sech}^k u\,du
=2^{k-1}B((k+s)/2,(k-s)/2)$ with $k=1,2$ and differentiation
at zero. Summing with weights $R_i$ now yields
$$
 T=\int (\pi^2/4-u^2)\,d\rho_G.
$$
Also $D_{\rm KL}(\nu\Vert\rho_G)=2E+\log(2\pi/e)$ as in the
cited proposition. Indeed $d\nu/d\rho=\pi\sqrt t$,
$\int\log(\pi\sqrt t)d\nu=\log\pi-1$, and
$\int\log(1+x/t)d\nu=2H(a)$ by differentiating in $x$ and
using the value at zero. In the limit in (3) the entropy tends to
zero, hence $\rho_G\to\nu$ in total variation by Pinsker.
Since $G(t)$ decreases in $u$, the fourth moment of $u$ under
$\rho_G$ is bounded by that under $\rho$ via opposite monotonicity.
The second moments therefore converge, proving (3).

Replay the Airy scalar checks with

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 10 venv/bin/python -B sprint/a57/airy.py
~~~
