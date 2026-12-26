# Mixing stabilizers at logarithmically growing depth

Using a matrix norm to mix stabilizers removes one logarithm from
[the single-type upper bound](upper.md). In natural logs, for the
density of any equal-ball packing,
$$
 \boxed{\quad\log \Delta_n\le
 -\frac n2\log(2\pi/e)+\alpha(\pi^2 n/6)^{1/3}+O((\log n)^2).\quad} \tag{1}
$$
This is an asymptotic upper estimate from spherical representation
graphs alone. Here $\alpha$ is the lowest Dirichlet energy of
$-d^2/dt^2+t$ on the positive half-line. The result uses
[Astra 57's matrix graph inequality](../../a57/matrix.md), including
its signs and multiplicity assumptions. We give an asymptotic
construction with no fixed upper bound on the number of ambient rows.
The improvement over the single-type estimate is in the remainder.
There are stronger asymptotic estimates by non-graph methods.

The main issue is controlling the mixed edge operators without
paying a factor of the number of types. We choose a large subset of
a stabilizer box by discretizing all first variations of edge weights
simultaneously. The normalized variations are bounded on average in
squared norm. This keeps the loss of types exponential in the number
of coordinates, even though each coordinate has polynomially many
possible values. We use the same variations as extra coordinates
in a positive definite kernel.

## 1. Parameters and two sets of linear forms

Keep $L,p,m,a_i,b_j,x_i,y_j,u_i,F_i,Z,U,T$ of
[the grid proof](grid.md), the rank indices and shifts of
[the upper proof](upper.md), and $\ell=(n\pi^2/6)^{1/3}$.
All implied constants are absolute. The widths in the transverse
ambient directions and the stabilizer directions are now
$$
 w_i=\sqrt{ma_i/L}\quad(i\ne0),\qquad
 r_j=\sqrt{mb_j/L}.
$$
For each ambient direction let
$$
 P_{ij}=\tfrac12\partial_{b_j}\log F_i
   =\tfrac12\left(-\frac1{a_i-b_j}+\frac1{1+a_i+b_j}\right),
 \quad A_i=\sqrt{mL/a_i}.
$$
For each stabilizer coordinate let
$$
 G_j=\frac2Z\sum_i F_i P_{ij}
     =-\tfrac12\partial_{b_j}\log Z,\qquad v_j^*=H'(b_j).
$$
Both $|G_j|$ and $v_j^*$ are $O(L)$. For the former differentiate the
cut integral for $Z$ from the grid proof. The log derivative of
$\omega(t)$ is $(1+2b_j)/(1/4-t^2+y_j)$. The grid proof gives
$\omega/Z\ll1$ and the integral of this log derivative over the
interval equals $2H'(b_j)$.

Write $d_{ij}^{-}=|a_i-b_j|$, $d_{ij}^{+}=1+a_i+b_j$.
For either sign the spacing bounds in (3) of the grid proof imply
$$
 \sum_j(d_{ij}^{\pm})^{-2}\ll L^2/a_i^2,\qquad
 \sum_j r_j^2 (d_{ij}^{\pm})^{-2}\ll A_i^2. \tag{2}
$$
For the second, split at $b_j=2a_i$. For smaller $b_j$ use the
first inequality, and for larger $b_j$ use
$b_j/(a_i-b_j)^2\le4/b_j$ and $p=O(L^2)$.

## 2. Selecting many integer points

The stabilizer label errors are
$\delta_j=g_j-m(b_j+1/2)$ on a translated integer lattice.
We construct a finite set $\mathcal M$ of size $M$ such that
$$
\begin{aligned}
 \log M&\ge\sum_j\log r_j-O(p),\\
 |\delta_j|&\le 3r_j,\qquad
 \left|\sum_j P_{ij}\delta_j\right|\le 2 A_i,\\
 |G\cdot\delta|+|v^*\cdot\delta|&\le C L^2 .
\end{aligned} \tag{3}
$$

First choose a baseline rounding $e$ with $|e_j|\le1$,
$|P_i\cdot e|\le A_i$, and
$|G\cdot e|+|v^*\cdot e|\ll L^2$. Round independently to adjacent
integers with each expectation equal to its real target.
The last two sums have second moments $O(pL^2)=O(L^4)$.
By (2) and the bounded independent sum inequality, the probability of
$|P_i\cdot e|>A_i$ is at most
$2\exp(-c\,ma_i/L)\le 2\exp(-c'L)$.
This inequality follows, for example, by bounding
$\mathbb E e^{t e_j}$ by $\cosh(t)\le e^{t^2/2}$ using convexity.
The union bound and Chebyshev give the claim.

Next take independent uniform integers $z_j$ with $|z_j|\le r_j$.
The vector $y=(P_i\cdot z/A_i)_i$ has
$\mathbb E\sum_i y_i^2\ll p$ by (2). At least half the points have
$\sum_i y_i^2\le C p$. There are at most $\exp(O(p))$ possible
vectors of integer parts there. Indeed the squared norm of the
integer parts is $O(p)$, so their count is bounded by
$\exp(O(p))(\sum_{q\in\mathbb Z} e^{-q^2})^p$.
Further classify by the integer parts of $G\cdot z$ and
$v^*\cdot z$. Each has only polynomially many possibilities.
Use a largest class and subtract one fixed vector $z^0$ of that class
from all its members. Taking $\delta=e+z-z^0$ gives (3), since
$\log n=O(p)$.

## 3. The matrix norm

For each type $\mu$ use as real coordinates $s_{\mu l}$ the quantities
$$
 \delta_j/(6r_j),\qquad (P_i\cdot\delta)/(4A_i),\qquad
 (G\cdot\delta)/(2CL^2).
$$
All have magnitude at most $1/2$ and the points are distinct.
Use the product kernel from [the fixed-depth proof](../../a57/mixed.md)
on this larger set of coordinates,
$$
 Y_{\mu\nu}=\prod_l
 \frac{\sqrt{(1-s_{\mu l}^2)(1-s_{\nu l}^2)}}{1-s_{\mu l}s_{\nu l}} .
$$
It is positive definite with diagonal 1. Expand the denominators
in geometric series to get the Gram representation by all monomials.
Polynomials separate the finitely many distinct points.
Each coordinate multiplier is contractive in the norm
$\|z\|_Y^2=z^TYz$, by deleting the corresponding denominator in
the positive semidefinite kernel. Also every entry is at least
$\exp(-O(p))$, giving $\operatorname{tr}(Y^2)\ge M^2 e^{-O(p)}$.
Writing $T_j$ for the diagonal matrix of the errors $\delta_j$ on
the selected types and using this operator norm gives
$$
 \|T_j\|\ll r_j,\qquad
 \|L_i^0\|\ll A_i,\quad L_i^0=\sum_j P_{ij}T_j,\qquad
 \left\|\sum_i F_i L_i^0\right\|\ll Z L^2. \tag{4}
$$
In the last inequality we used the extra $G$ coordinate.
These operator estimates hold even though the number of labels
can exceed every power of $n$.

## 4. Ambient sampling

Use the positive profile $V$ of [the upper proof](upper.md) with
the new transverse widths. For the normalized longitudinal $f$ use
the Airy function with a nonnegative smooth cutoff from $L$ to $L+1$
and bounded first two cutoff derivatives. Thus $\int |f''|^2=O(1)$
on the positive half-line. Keep $K,\phi,\tau$ as there.
On the ambient lattice let $\eta_i$ be independent variables of
density $(1-|t|)_+$, and take
$$
 \xi_i=h_i-m(a_i+1/2),\qquad v_\lambda=V(\xi-\eta),\qquad
 N=\sum v_\lambda^2 .
$$
This sampling rule is from [the finite averaging argument](../../a57/README.md).
For any translated integer lattice, averaging its counting measure
after subtracting $\eta$ gives Lebesgue measure. Conditional on the
point, the rounding errors have mean zero. In one dimension the two
possible errors are $z,z-1$ with probabilities $1-z,z$, for
$0\le z\le1$. In particular $\mathbb E N=1$.
Write $\mathbb E_*$ for expectation weighted by $N$.

Every label in the ambient support strictly interlaces every stabilizer
type, even allowing the entire rectangular box of coordinate extremes.
Indeed the relative displacements of the transverse and stabilizer
coordinates are $O(1/\sqrt{ma_i L})$ and $O(1/\sqrt{mb_j L})$,
both $O(L^{-3/2})$. The distinguished displacement is
$O(L\ell+\sum_{i\ne0} u_iw_i)=O(\sqrt{mL})$.
These are smaller than the interlacing gaps by (3) of the grid proof.
All labels are positive and the finite matrix graph theorem applies
to the support with zero values discarded. It permits induced subgraphs
of the full box. Both groups have the required zero tails for large $n$.

## 5. Dimension and cardinality

The following upper bound on the log cost holds simultaneously for
all ambient vertices of positive weight and all selected types,
$$
 \log(D_\lambda/d_\mu)\le
 nU+\tau+u\cdot\eta+O(L^2). \tag{5}
$$
We record the details because discarding all the dimension prefactors
would lose a full logarithm.

Write $b=m/2$ for the endpoint of the finite cut. Use formula (4)
of [the barrier proof](barrier.md). The log sum for $Q_m(h)$ differs
from $I(h)$ by $O(1)$. Likewise
$\log Q_{m+1}(g)=I(g)+\tfrac12\log(g^2-b^2)+O(1)$.
Indeed on each unit interval the error for midpoint or trapezoid
integration of $\log(x-t)$ is bounded by the supremum of
$(x-t)^{-2}$, summable since $x-b\ge1$ throughout.
The ratio of the products of $h_i$ and $g_j$ has log
$\log m+O(L)$ by interlacing and polynomial size.
The normalization ratio has log
$-\log(m!)-p\log m+O(p)$ by its exact factorial formula.

Consider the coordinate arrays $X_i=(h_i/m)^2-1/4$,
$Y_j'=(g_j/m)^2-1/4$. The sum of the relative errors from $x_i,y_j$
is $O(1)$. In fact the transverse and stabilizer errors sum to
$$
 O\left(\sum_i (ma_iL)^{-1/2}
       +\sum_j (mb_j L)^{-1/2}\right)=O(L^{-1/2})
$$
by geometric summation from the smallest pole.
The distinguished coordinate adds $O(\sqrt{L/m})$.
Therefore $\frac12\sum_j\log(g_j^2-b^2)=(p-1)\log m+O(1)$
since $\sum_j\log y_j=0$. Each Vandermonde log on the scaled
variables changes by $O(p)$. To see this, every relative pair error
is $o(1)$ by the spacing bound. Its absolute value is bounded by a
constant times the two relative coordinate errors times
$\max(1,L/|i-j|)$. Summing this last factor over each row costs
$O(p+L\log p)=O(p)$.

For the unperturbed grid,
$$
 \log\frac{V(x)}{V(y)}
   =\frac{p k h}{2}+\sum_{j=1}^{p-1}\log(1-e^{-jh})
   \le \frac{p k h}{2},
$$
using decreasing order and $h=1/L$ for the step size here.
This follows by factoring the larger coordinate from every
difference and counting multiplicities. Returning to the unscaled
Vandermondes adds $2(p-1)\log m$. Thus all $\log m$ contributions
outside the factorial cancel, and
$$
 \log(D_\lambda/d_\mu)
 \le\sum_i I(h_i)-\sum_j I(g_j)-\log(m!)
   +p k h/2+O(p).
$$
Use concavity of $I$ in the ambient variables and the linear term
$u\cdot\xi\le\tau+u\cdot\eta$ from the support condition.
For the stabilizer shifts the linear term costs $O(L^2)$ by (3),
and the curvature costs $O(\sum_j r_j^2/(mb_j))=O(p/L)$ since
$I''(x)=-m/(x^2-b^2)$. Thus the right side is bounded by
$mU+\tau+u\cdot\eta+p k h/2+O(L^2)$.
Finally $U=kh/4+O(1)$ by (1) of the grid proof, so replacing $mU$
by $nU$ absorbs $p k h/2$ up to $O(p)$. This proves (5).

For the matrix graph cost
$$
 P_{\rm mix}=\frac{(\sum_\lambda v_\lambda\sqrt{D_\lambda})^2}{N}
                  \frac{\sum_\mu 1/d_\mu}{\operatorname{tr}(Y^2)}
$$
we have
$$
 \mathbb E_*\log P_{\rm mix}\le nU+\tau+O(L^2). \tag{6}
$$
Indeed the number of ambient vertices has log at most
$\sum_{i\ne0}\log w_i+O(p+L)\le\log M+O(p+L)$.
Pair the increasing lists of transverse and stabilizer labels, which
differ by just a half-step. Use (3) and the bound on
$\operatorname{tr}(Y^2)$ to cancel $\log M$ after Cauchy–Schwarz.
Finally $\mathbb E_* \eta=0$ by the sampling rule.

## 6. Mixed edge inequality

Take arbitrary $Y$-unit vectors $z_\lambda$ at all ambient vertices
and $C_e=\operatorname{diag}_\mu\sqrt{J_e(\mu)}$.
For an edge in direction $i$ let $y$ denote its displacement at
the midpoint, so the two $\xi$ values are $y\pm e_i/2$.
Put $A'_i=A_i$ if $i\ne0$, $A'_0=\sqrt m\,L$. We claim
$$
 \frac{\|C_e z_\lambda\|_Y\,\|C_e z_\nu\|_Y}{F_i}
 \ge 1+\frac{\sum_j c_{ij}y_j+l_i(z_\lambda)+l_i(z_\nu)}m
 - O\left(\frac{L^2y_i^2}{m^2a_i^2}
                      +\frac{(A'_i)^2}{m^2}\right), \tag{7}
$$
where $c_{ij}=\partial_{a_j}\log F_i$ and
$l_i(z)=\langle z,L_i^0 z\rangle_Y$.

For the proof use the unrounded stabilizer $g_j=m(b_j+1/2)$
in the midpoint formula, retaining all ambient displacements.
This scalar edge is at least
$$
 F_i\exp\left(\sum_j c_{ij}y_j/m
             -O(L^2 y_i^2/(m^2a_i^2))\right)
$$
by the log estimates in (6) of [the upper proof](upper.md)
with no stabilizer rounding and no cell shifts.
The ratio of $C_e$ to the square root of that unrounded exact edge
is $\exp(B_i)$, with
$$
 B_i=\frac12\sum_j\left[
 \log\left(I-\frac{T_j}{m(a_i-b_j)+y_i}\right)
 +\log\left(I+\frac{T_j}{m(1+a_i+b_j)+y_i}\right)\right].
$$
All log series converge in the operator norm. Indeed
$|y_i|/(m d_{ij}^{\pm})=o(1)$ by the support bounds, while
$\|T_j\|/(m d_{ij}^{\pm})\ll A_i/m=O(L^{-1/2})$ by (2).
By (2), (4) and Cauchy–Schwarz,
$$
 \|B_i-L_i^0/m\|
 \ll \frac{A_i^2+|y_i| A_i L/a_i}{m^2}
 \ll \frac{(A'_i)^2}{m^2},\qquad \|B_i\|\ll A'_i/m.
$$
The last comparison uses $|y_i|\ll w_i$ for $i\ne0$ and
$|y_0|\ll\sqrt{mL}$ at the distinguished coordinate.
For any unit vector and any operator $B$ of sufficiently small norm,
$\log\|\exp(B)z\|\ge\langle z,Bz\rangle-O(\|B\|^2)$
by the exponential series, Cauchy–Schwarz and the scalar log expansion.
Apply this at both ends and use $e^x\ge1+x$ to obtain (7).

## 7. Cancellation and the averaged quotient

Write
$$
 q_{\rm mix}=\min_{\|z_\lambda\|_Y=1}
 \frac2N\sum_{e=\{\lambda,\nu\}}v_\lambda v_\nu
                   \|C_e z_\lambda\|_Y\|C_e z_\nu\|_Y .
$$
The estimate is
$$
 \mathbb E_*q_{\rm mix}\ge
 1-Z-\frac{K}{\ell^2}\sum_i F_i u_i^2-O(ZL^2/m). \tag{8}
$$

First deal with the terms in (7) involving $l_i$. In the sum for
$Nq_{\rm mix}$ their expression before minimization is
$$
 \frac2m\sum_{i,\lambda} F_i v_\lambda
  (v_{\lambda+e_i}+v_{\lambda-e_i})l_i(z_\lambda).
$$
Replace the parenthesis by $2v_\lambda$. The resulting term is
bounded below by $-O(N ZL^2/m)$ by (4).
The remaining absolute error is
$$
 O\left(\frac1m\sum_i F_i A_i
    \sum_\lambda v_\lambda|\Delta_i^2 v_\lambda|\right),
$$
where $\Delta_i^2$ is the centered second difference and values off
the support are zero. No regularity of minimizers is needed.

By sampling, the expectation of the inner sum equals
$\int V|\Delta_i^2 V|$, bounded by
$$
 C\left(u_i^2/\ell^2+\mathbf1_{i\ne0}/w_i^2\right).
$$
For completeness the regular part of $\partial_i^2 V$ has this
$L^2$ norm bound by the product rule and Cauchy–Schwarz for the
mixed term. Jumps of the first derivative at support endpoints
are nonnegative because the function is nonnegative, continuous
and zero outside. Thus convolution of the regular absolute second
derivative with the unit triangle bounds the negative part of
$\Delta_i^2 V$. Its integral against $V$ is bounded by the stated
norm. The signed integral is nonpositive by translation invariance,
proving the estimate with a factor 2.
Consequently
$$
 \sum_i(F_i/Z)A_i
      \left(u_i^2/\ell^2+\mathbf1_{i\ne0}/w_i^2\right)
 \ll L^2.
$$
For the first part use $\sup_i \sqrt{a_i}u_i^2=O(1)$ and
$\sum_i F_i/(Za_i)=O(L)$, giving $O(\sqrt{mL}L/\ell^2)$.
For the second use $\max_i A_i/m=O(1)$ and the same sum estimate.

The remaining contributions to (8) use the midpoint sampling rule
with $x=y-\eta$ and overlaps $W_i(x)$ from [the upper proof](upper.md).
The conditional mean of $\eta$ vanishes. Thus the linear terms in
$c_{ij}y_j$ are exactly the first moments in (5) there, costing
$O(Z L^3/(m\ell))$. The second moments of $y_i$ integrated against
the overlap are bounded by $O(w_i^2)$ for $i\ne0$ and $O(m)$ for
$i=0$. The latter uses $\ell^2+\sum u_i^2w_i^2=O(m)$.
After multiplication by $m/Z$, the transverse errors in (7) cost
$O(L\sum F_i/(Za_i))=O(L^2)$. The distinguished errors cost
$O(L^2F_0/Z)=O(L)$. Equation (4) of the upper proof gives the
longitudinal kinetic term in (8) and the extra transverse cost at most
$O(\sum_{i\ne0}F_i/w_i^2)=O(ZL^2/m)$. This proves (8).

## 8. Transfer

For each sample of positive $N$ put $q'=\min(q_{\rm mix},1-n^{-2})$,
$s=q'-2(1-q')/n$. Testing the matrix quotient by one fixed coordinate
vector at all vertices gives $q_{\rm mix}\le1$ by the scalar graph.
Thus truncation costs at most $n^{-2}$.
The [matrix graph theorem](../../a57/matrix.md) for $-1<s<q_{\rm mix}$
and the annular comparison give
$$
 \log\Delta_n\le \log P_{\rm mix}+\frac n2\log((1-q')/2)+O(L).
$$
The annular denominator is bounded below by
$1-(1-2/n^2)^n\gg1/n$ and $(1-s)/(q_{\rm mix}-s)\le(n+2)/2$.
For negative $s$ the ball of radius $\sqrt{2/(1-s)}$ suffices by
the cosine formula, since the numerator is then negative.
Average this estimate with weight $N$ and apply (6), (8) and
concavity of the log. This yields
$$
 \log\Delta_n \le n(U+\tfrac12\log(Z/2))+\tau+
                     \frac{nTK}{\ell^2}+O(L^2),
$$
since $Z\asymp L/\sqrt n$. The final substitution of the grid and
profile estimates in [the upper proof](upper.md) gives (1).
