# Packing bound by deterministic finite cell averages

For every sufficiently large integer $n$ we give a finite representation
graph whose packing estimate satisfies
$$
 \log\Delta_n\le -n\Lambda+\alpha(\pi^2 n/6)^{1/3}
                     + O(\log^3 n),\qquad \Lambda=\tfrac12\log(2\pi/e).
 \tag{1}
$$
This is a graph-only statement. The construction builds on the tilted
Airy profiles and the growing grid in [Astra 57's analysis](../../a57/hierarchy.md).
We quantify the remainder, use a grid with explicit half-step zeros
and replace randomization by integration over unit lattice cells.
The corresponding log objective is optimal to $O(\log^3 n)$ over a
larger class than the separated grid, by [the lower bound](lower.md).
No optimality claim about the packing problem is intended.

## Labels and profile

Use the [interlacing grid](grid.md) and its estimates, writing
$L=\log n$, $p=2\lfloor L(L-2\log L)\rfloor+1$, $m=n-2p-1$ and
$\ell=(nT_*)^{1/3}$ with $T_*=\pi^2/6$. Keep the grid index $i$
and use $r(i)$ for the rank, counting from largest to smallest.
Thus $r(k)=1$ and $r(-k)=p$ for the ambient labels, and
$r(k-1)=1$ through $r(-k)=p-1$ for stabilizer labels.
Use the shifts of [the finite formulas](barrier.md),
$$
 h_i=\lambda_{r(i)}+n/2-r(i),\quad
 g_j=\mu_{r(j)}+(n-1)/2-r(j).
$$
Choose each $g_j$ nearest to $m(b_j+1/2)$ on its shifted integer lattice.
For the ambient variables set
$$
 \xi_i=h_i-m(a_i+1/2),\qquad
 C_\lambda=\xi+[-1/2,1/2]^p.
$$

Take a nonnegative $L^2$ normalized Dirichlet profile $f$ supported on
$[0,2L]$, with
$$
 \int tf^2+\int (f')^2=\alpha+O(e^{-L}),\qquad
 \int t^2 f^2=O(1).
$$
For example cut the positive Airy ground state by a continuous linear
cutoff on $[L,L+1]$ and renormalize. The exponential tail follows
as in [the lower proof](lower.md), and the cutoff energy cost follows
by integrating the eigenvalue equation against the state times the
squared cutoff. Put $K=\int (f')^2$, $\tau=\ell\int t f(t)^2\,dt$,
$\phi(t)=\ell^{-1/2}f(t/\ell)$ extended by zero. The distinguished
coordinate is $i=0$ at pole 1. For $i\ne0$ take widths
$w_i=\epsilon\sqrt{m a_i}$ for a sufficiently small fixed
$\epsilon>0$. Use the unit profiles
$$
 \psi_i(z)=w_i^{-1/2}\cos(\pi z/(2w_i))\mathbf1_{|z|\le w_i}.
$$
Define the nonnegative function and finite graph trial by
$$
 V(x)=\sqrt{u_0}\,\phi(\tau-u\cdot x)\prod_{i\ne0}\psi_i(x_i),
 \qquad
 v_\lambda=\left(\int_{C_\lambda} V(x)^2\,dx\right)^{1/2}.
 \tag{2}
$$
Changing variables to $t=\tau-u\cdot x,x_{i\ne0}$ gives
$\int V^2=\sum v_\lambda^2=1$. The density $V^2$ has mean zero and
$$
 \int x_i^2 V^2\ll m a_i\quad(i\ne0),\qquad
 \int x_0^2 V^2\ll \ell^2 +m\sum_{i\ne0} u_i^2 a_i\ll m L.
$$

Every cell meeting the support gives a valid label. Indeed,
$m\min a_i\gg L^2$, so all displacements $|\xi_i|/m$ for $i\ne0$
are at most $c a_i/(10L)$ for large $n$ by choosing $\epsilon$
small in terms of (3) of [the grid proof](grid.md).
The absolute displacement $|\xi_0|$ is
$O(L\ell+\sqrt m\sum\sqrt{a_i}u_i)=O(L\sqrt m)$, also sufficient.
Consequently the interlacing gaps hold with room for any bounded
number of unit moves and for rounding. The last label is positive
because $h_{-k}-m/2\gg L^2$. The support cardinality is at most
$n^{O(p)}$ since all shifted coordinates are polynomially bounded.

## Cost

Use (4) of [the finite proof](barrier.md).
In the Vandermonde ratio cancel factors $h_i^2-h_j^2$ for all
pairs strictly between the two extreme ambient ranks. In rank order
$1<r<s<p$, this factor is at most the stabilizer difference between
ranks $r-1,s$. These are distinct pairs. Each remaining ambient
factor is polynomially bounded and there are $O(p)$ of them.
The remaining denominator differences are at least 1.
The elementary log sum estimates
$$
 \log Q_m(h)=I(h)+O(L),\qquad
 \log Q_{m+1}(g)=I(g)+O(L)
$$
hold by monotonicity on the integration interval, whose endpoint
arguments are between 1 and a fixed power of $n$.
Combining with the prefactors in (4) gives
$$
 \log(D_\lambda/d)
 \le \sum_i I(h_i)-\sum_j I(g_j)-\log m!+O(pL).
$$
Now $I(m(a+1/2))=m(\log m-1+H(a))$ and
$I'(m(a+1/2))=H'(a)$. The shifts of $g_j$ cost $O(pL)$.
Use concavity of $I$ in the ambient terms and
$u\cdot \xi\le\tau+O(pL)$ by (2). Stirling and the cardinality bound
therefore yield
$$
 \log P\le mU+\tau+O(L^3)\le nU+\tau+O(L^3). \tag{3}
$$
Here $U\ge0$ by interlacing, and the lattice sum uses
$P\le|\operatorname{supp}v|\max D_\lambda/d$.

## Exact edge comparison and overlaps

For an edge in direction $i$ let $h'_i$ at the midpoint be the lower
$h_i$ plus $1/2$, and $h'_j=h_j$ on the other coordinates. Then
$$
 J_e\ge F_i(h'/m-1/2,g/m-1/2),
$$
where $F_i$ as a function uses the grid formula with $x=a(1+a)$
and $y=b(1+b)$ at each argument. To see this in [the edge
product](../longer.md), the geometric numerator after removing the
doubling is $\sqrt{(h'_i)^2-m^2/4}\prod_j|(h'_i)^2-g_j^2|$.
The denominator uses a factor $2\sqrt{h_i(h_i+1)}$ bounded by
$2h'_i$ and geometric means bounded by $|h'_i\pm h_j|$.
This gives the assertion.

On an edge take the common integration variable $x$ for the two
cells after recentering at the edge midpoint. By Cauchy–Schwarz
$$
 v_\lambda v_{\lambda+e_i}
 \ge \int_{C_\lambda+e_i/2} W_i(x)\,dx,\qquad
 W_i(x)= V(x-e_i/2)V(x+e_i/2).
$$
Here $e_i$ denotes the coordinate unit vector in the shifted labeling.
The midpoint is $h'=m(a+1/2)+x+\eta$ with each $|\eta_j|\le1/2$.
Put $A_i=\int W_i$. By the squared difference identity and translation
in $H^1$,
$$
 1-A_i\le \frac12\|\partial_i V\|_2^2
  =\frac{K u_i^2}{2\ell^2}
       +\mathbf1_{i\ne0}\frac{\pi^2}{8w_i^2}.
 \tag{4}
$$
The mixed derivative terms vanish by the product coordinates.

The first moments of $W_i$ vanish in the transverse coordinates,
since each corresponding pair product is even. For the remaining
coordinate,
$$
 \left|\int x_0 W_i\right|\ll L u_i^2/\ell. \tag{5}
$$
Indeed the longitudinal integral uses $(\tau-t)$ times the product
$\phi(t-u_i/2)\phi(t+u_i/2)$. Replace that product by the average
of the two squares minus half the squared difference. The integral
against the average is zero by centering. The difference is bounded
in squared norm by $u_i^2 K/\ell^2$, with $|\tau-t|\ll L\ell$ on
its support. The transverse overlaps are at most 1. Finally
$\int x_i^2 W_i\le \int x_i^2 V^2+1/4$ by arithmetic-geometric means.

## Controlling variation on the finite cells

Write $c_{ij}=\partial_{a_j}\log F_i$ and
$d_{ij}=\partial_{b_j}\log F_i$ at the unperturbed grid. Then
$$
 \sum_j |c_{ij}|+\sum_j|d_{ij}|\ll L^2/a_i,\qquad
 |c_{i0}|\ll L^2 .
$$
For the first estimate use the affine difference and sum factors
$a_i-a_j$, $1+a_i+a_j$ and their stabilizer counterparts in
$F_i$. The sum of the reciprocal differences is $O(L^2/a_i)$
by (3) of [the grid estimate](grid.md) and Cauchy–Schwarz.
For the second, $a_0$ is fixed, and if $i\ne0$ only the two
factors with index 0 enter, at distance at least $c/L$ from zero.

All affine numerator factors retain a fixed fraction of their
magnitudes on the cells by the spacing bounds. Taylor's inequality
for their logs costs at most a constant times the squared relative
change. The negative logs of the absolute denominator factors are
convex where their signs do not change, so their tangents suffice.
Only $a_i$ and the stabilizer coordinates enter the numerator.
By the squared reciprocal estimate (3) of the grid proof, the
lower bound $e^u\ge1+u$ yields
$$
 J_e\ge F_i
 \left(1+\sum_j c_{ij}x_j/m
  - O\left(\frac{L^2}{ma_i}+
            \frac{L^2(x_i^2+1)}{m^2a_i^2}\right)\right). \tag{6}
$$
The first error includes both $\eta$ and stabilizer rounding.

Integrate (6) against $W_i$, summing over midpoint cells and counting
each edge twice. All errors below are measured after multiplication
by $n/Z$. The first error term in (6) then costs
$O(L^2\sum_i F_i/(a_iZ))=O(L^3)$ by (2) of the grid proof.
The squared errors for $i\ne0$ have this same bound by the second
moments. For $i=0$ they cost $O(L^3 F_0/Z)=O(L^2)$.
The linear terms cost
$O((L^3/\ell)\sum_i F_i u_i^2/Z)=O(L^3/\ell)$ by (5).
The transverse costs in (4) are $O(\sum_i F_i/(a_i Z))=O(L)$.
We conclude
$$
 q\ge 1-Z-\frac{K}{\ell^2}\sum_i F_i u_i^2 - O(Z L^3/n).
$$

## Packing conclusion

Take as lower bound $q_-$ the right side with a sufficiently large
constant in the error. Then $1-q_-\asymp Z\asymp L/\sqrt n$.
The [finite projection theorem](../longer.md) at
$s=q_- - 2(1-q_-)/n$ gives
$$
 \log\Delta_n\le \log P+\frac n2\log((1-q_-)/2)+O(L).
$$
Indeed the annular denominator tends to 1. The same proof accepts
a Rayleigh lower bound by simplex maximization at the chosen $s$.
Using (3) and $\log(1+x)\le x$ we get
$$
 \log\Delta_n\le n(U+\tfrac12\log(Z/2))+
 \tau+\frac{nTK}{\ell^2}+O(L^3).
$$
Equation (1) of [the grid proof](grid.md) gives
$n(U+\tfrac12\log(Z/2))=-n\Lambda+O(L^2)$ and
$nTK/\ell^2=\ell K+O(1)$.
Now $\tau+\ell K=\alpha\ell+O(1)$ by the profile construction.
This proves (1), including the same statement for the raw graph
objective itself.
