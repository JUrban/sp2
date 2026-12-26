# A finite matrix graph with the heat multiplier

This route starts from the elementary packing problem and uses
neither spherical representation formulas nor asymptotic packing
inputs. Its one-dimensional consequence is [the entropy criterion](entropy.md).
All logarithms are natural. We write $\|\cdot\|$ for the
Hilbert–Schmidt norm of a matrix.

## Finite graph inequality

For a fixed dimension $n$ and period $T$, work on
$\mathbb R^n/T\mathbb Z^n$. Take
$$
 \psi(x)=\sum_{l\in\mathbb Z^n}p_l e^{2\pi i l\cdot x/T},\qquad
 p_l=p_{-l}\ge0,\quad\sum_l p_l<\infty .
$$
Let a finite group of coordinate permutations preserve $p$ and a
finite frequency set $S\subset\mathbb Z^n$. Use any irreducible
real orthogonal action $U$ of this group on $\mathbb R^d$.
Choose positive semidefinite real symmetric matrices $B_l$ on $S$,
not all zero, satisfying $B_{gl}=U_g B_l U_g^T$.
Write $B_l=0$ outside $S$, and put
$$
 (H B)_l=\sum_j p_{l-j} B_j,\qquad
 Q(B)=\sum_l\operatorname{tr} B_l((H B)_l-s B_l).
$$
For $0<s<\psi(0)$ and $Q(B)>0$, any set of $M$ points with
$\psi(x-y)\le s$ on distinct pairs satisfies
$$
 M\le\frac{(\psi(0)-s)\|\sum_l B_l\|^2}{Q(B)}. \tag{1}
$$

Normalize the sum of the traces to one. The sum of matrices is then
$I/d$ by irreducibility, since its eigenspaces are invariant.
Maximize $Q$ over the normalized equivariant positive cone on $S$,
a compact set. It suffices to prove (1) at a maximizer $B$.
Write $\beta=Q(B)>0$ there and $C=HB-sB$.
First variation towards any normalized trial $A$ gives
$\sum_l\operatorname{tr} A_l C_l\le\beta$. The same inequality holds
without equivariance of $A$ by averaging it over the group.
Testing one rank-one matrix at one site gives $C_l\preceq\beta I$
on $S$. Since the sum of $\operatorname{tr}B_l(\beta I-C_l)$
vanishes, each positive semidefinite difference kills the range
of $B_l$. Thus $C_l=\beta I$ on that range, and on its orthogonal
complement the quadratic form of $C_l$ equals that of $(HB)_l$.
It follows that $C_l\succeq0$ on $S$ and also outside, where
$B_l=0$. This variational step avoids any pointwise constraint
on the original trial beyond positivity.

Set $K(x)=\sum_l B_l e^{2\pi i l\cdot x/T}$. Then
$$
 F(x)=(\psi(x)-s)\|K(x)\|^2
     =\sum_{l,j}\operatorname{tr}(C_l B_j)e^{2\pi i(l-j)\cdot x/T}.
$$
Every displayed coefficient is nonnegative, the series is absolutely
convergent, and the constant term is $\beta$. Summing over ordered
pairs of points therefore gives at least $M^2\beta$, by squared
absolute values of the character sums. The same sum is at most
$M F(0)$. This proves (1).

## Passing from a finite graph to an integral trial

Take a measurable compactly supported, square integrable
positive semidefinite matrix function $B:\mathbb R^n\to\mathbb R^{d\times d}$
with the same covariance $B(gx)=U_g B(x) U_g^T$ almost everywhere.
Let $H_t$ be convolution with
$$
 k_t(x)=(4\pi t)^{-n/2} e^{-|x|^2/(4t)},\qquad t>0 .
$$
For $0<s<1$ and
$Q=\int\operatorname{tr} B(x)((H_tB)(x)-sB(x))\,dx>0$ the maximal
density of any equal-ball packing satisfies
$$
 \Delta_n\le \frac{V_n}{(4\pi)^n}
   \left(\frac{-\log s}{t}\right)^{n/2}
   \frac{(1-s)\|\int B\|^2}{Q},
 \qquad V_n=\frac{\pi^{n/2}}{\Gamma(1+n/2)} . \tag{2}
$$

Indeed take the periodization $\psi_T(x)=\sum_j e^{-t|x+Tj|^2}$.
Its Fourier coefficients are $p_l=h^n k_t(hl)$ with $h=2\pi/T$,
by integrating the one-dimensional Gaussian and taking products.
The absolutely convergent series represents $\psi_T$ by Fourier
uniqueness. On the centered cube of side $T$, the terms other than
$j=0$ sum to $o(1)$ as $T\to\infty$ for fixed $t,n$, by bounding
each nonzero shifted coordinate below by $(|j_i|-1/2)T$.
In particular $\psi_T(0)\to1$. For any fixed $r>\sqrt{-\log s/t}$,
distinct points at torus distance at least $r$ satisfy the sign
condition for all sufficiently large $T$.

Use for $B_l$ the integral of $B$ over the centered cube of side $h$
at $hl$. These are finite equivariant trials on a large frequency box.
Their sums equal $\int B$. The normalized quadratic values
$h^{-n}Q(B_\bullet)$ tend to $Q$.
For the diagonal term this follows from $L^2$ convergence of the cell
averages, by continuous approximation and the norm contraction of
averaging. For the other term use uniform continuity of $k_t$ on
bounded sets and $B\in L^1$.

Scale a packing to have minimum center distance $r$.
Any cube of side $T-r$ gives a torus set as above, since a coordinate
that wraps leaves distance at least $r$. Apply (1), multiply by
$V_n(r/2)^n/(T-r)^n$, and let $T\to\infty$.
This bounds the occupied upper density also for expanding balls:
tile by these cubes, first letting the observation radius grow at
fixed $T$. Boundary layers of fixed thickness have vanishing relative
volume. Now decrease $r$ to $\sqrt{-\log s/t}$ to get (2).
