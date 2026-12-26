# A growing number of rows and the exact cube-root coefficient

This extends [the compact optimality result](optimality.md) to a
simultaneous limit. A logarithmic grid of poles suffices. For the
finite representation graph objectives specified here the optimal
natural logarithm is
$$
 -\tfrac12\log(2\pi/e)\,n+\alpha(\pi^2/6)^{1/3}n^{1/3}+o(n^{1/3}),
 \qquad 2.7600304<\alpha(\pi^2/6)^{1/3}<2.7600317 .
 \tag{1}
$$
In particular this gives a purely spherical construction with the
stated asymptotic upper bound for **all** equal-ball packings.
The lower estimate concerns only the stated graph objectives.
The [product-packet theorem](../a55/product.md) eventually gives
a stronger packing bound by other methods.

## Regime and notation

Write $L=\log n$. Use the [averaged graph notation](README.md) with
$p$ ambient rows, $m=n-2p-1$, $d_i=p-i+1/2$, $f_j=p-j$.
For the lower bound the scaled labels at a vertex are
$$
 a_i=(\lambda_i+d_i)/m,\qquad b_j=(\mu_j+f_j)/m.
$$
Require the following conditions on all interlacing tuples.

* $p\le L^3$.
* Every scaled coordinate is between $n^{-5/6}$ and $n^{1/2}$.
* Every successive pair $x>y$ in the interlacing order satisfies
  $x-y\ge L^{-5}x$.

The assertion is for the infimum of $\log P+(n/2)\log((1-q)/2)$
from [the compact proof](optimality.md), with these conditions in
place of the fixed compact set. One may also allow the
[matrix objective](matrix.md), requiring the conditions for all
pairs of ambient and stabilizer weights. Throughout, the notation
$\mathcal P$ in estimates denotes a positive quantity bounded by
a fixed power of $L$, varying from estimate to estimate.

Use $E,U,T,Z,F_i$ and the half-line constant $\alpha$ from
[the compact proof](optimality.md), and put $E_*=-\frac12\log(2\pi/e)$.
The entropy calculation there gives
$$
 E\ge E_*,\qquad E-E_*\longrightarrow0\ \Longrightarrow\
 T\longrightarrow\pi^2/6 .
 \tag{2}
$$
These facts apply also to unrounded real coordinates, which we use
first to construct the upper bound.

## A geometric grid of poles

Take $h=1/L$, $k=\lfloor 4L^2/5\rfloor$, $p=2k+1$.
Use poles $x_i=e^{jh}$ for $-k\le j\le k$ ordered from largest
to smallest. Put
$$
 S=\sum_i\sqrt{x_i},\qquad R_i=\sqrt{x_i}/S .
$$
Choose $y_j$ to be the zeros of $\sum_i R_i/(z-x_i)$.
There is exactly one between each consecutive pair of poles by
strict monotonicity and the endpoint limits. Take
$a_i=A^{-1}(x_i)$ and $b_j=A^{-1}(y_j)$.
For the nearest-pole gap, within $hx_i/4$ of $x_i$ every other
pole is at distance at least $c h\max(x_i,x_l)$ for an absolute
$c>0$. Thus the other terms, after multiplying by $S$, have sum
of magnitudes at most $C p/(h\sqrt{x_i})$. At a zero the term
from $x_i$ cannot be bigger, giving distance at least
$c'hx_i/p$. Hence consecutive interlacing gaps in $a,b$ are at
least a constant times $L^{-3}$ times the larger coordinate, by
factoring the difference of the two values of $A$.
The largest $a_i$ is of order $n^{2/5}$ and the smallest of order
$n^{-4/5}$, leaving room for the sampled displacements.

We claim
$$
 E-E_*=O(n^{-4/5}L),\qquad F_i/Z\le C h a_i.
 \tag{3}
$$
For $0<t<1/4$ use the measures and function $G$ from the
[moment identity](optimality.md#a-moment-identity-for-the-coefficient)
and write
$$
 \xi(t)=\frac{S h G(t)}{\pi\sqrt t}
  =\frac{h}{2\pi}\sum_{j=-k}^k
     \operatorname{sech}((jh-\log t)/2).
$$
Since $d\nu=\pi\sqrt t\,d\rho$, one has
$\int\xi\,d\nu=S h Z$ and $d\rho_G/d\nu=\xi/\int\xi\,d\nu$.

The infinite sum with the same prefactor is
$1+O(e^{-2\pi^2/h})$ uniformly in the translate. Indeed periodize
$\operatorname{sech}(s/2)$ at period $h$. The Fourier coefficients
after multiplying by $h/(2\pi)$ are
$\operatorname{sech}(2\pi^2 l/h)$ for integer $l$ by the beta integral.
Absolute convergence justifies summation. Set $d=e^{-kh}\asymp n^{-4/5}$.
On $d\le t\le1/4$, the two omitted tails are bounded by
$C\sqrt{d/t}$ and $C\sqrt{dt}$ by geometric summation.
Here $\xi$ is bounded below by a positive constant from the terms
with $jh\in[\log t,\log t+1]$. For $t<d$ one has
$\xi\asymp\sqrt{t/d}$ by the same geometric estimates.
Thus $\int\xi\,d\nu\asymp 1$ and
$$
 2(E-E_*)=\log\int\xi\,d\nu-\int\log\xi\,d\nu
 \le\int(\xi-1-\log\xi)\,d\nu=O(d\log(1/d)).
$$
The last estimate uses $O((\xi-1)^2)$ on $[d,1/4]$ and
$O(1+\log(d/t))$ below $d$, where the density of $\nu$ is bounded.
Finally $F_i/Z=x_i/((1+2a_i)S Z)\le C h a_i$, proving (3).

## Sampling the grid

Use the [averaging construction](README.md), solving for the
coordinate with $x_i=1$ in the change of variables
$t=\tau-\sum_i h(a_i)u_i$ where $u_i$ here denotes the centered
ambient displacement. This coordinate, denoted by $i_0$, has
$h(a_{i_0})$ a positive constant. The letter $h$ with an argument
means $\log(1+1/a_i)$ as in the averaged proof.
Use transverse cosine widths $w_i=\sqrt{n a_i}$ for $i\ne i_0$.
Choose a fixed nonnegative normalized compactly supported piecewise
linear function $f$ on the half-line, vanishing at zero. In the
longitudinal direction use $\ell^{-1/2}f(t/\ell)$ for
$\ell=(nT)^{1/3}$ and center at its mean.

Here are uniform error estimates justifying the growing number of
rows. All support displacements satisfy
$|u_i|\le\mathcal P\sqrt{n a_i}$. For the distinguished coordinate
this follows by summing $h(a_i)\sqrt{a_i}=O(1)$ and using
$\ell=O(n^{1/3})$ by (2). The relative variations of scaled labels,
including the integer offsets, are at most
$\mathcal P n^{-1/10}$. Thus the entire support lies in the required
regime. The estimates for dimensions and the lattice sum from the
averaged proof give
$$
 \mathbb E_*\log P\le nU+\ell\int_0^\infty t f(t)^2\,dt+O(\mathcal P).
$$
Indeed the non-exponential Weyl and Stirling factors have log costs
bounded by $\mathcal P$ since there are at most polynomially many
factors in $L$, each bounded above and below by powers of $n$.
The same is true of the lattice-sum estimate using $f(t)\le C_f t$.
The stabilizer Taylor errors are bounded by
$\mathcal P/(n\min b_j)$, and the shifts in the entropy tangents cost
at most $\mathcal P$.

For the angular term take the tangent as in the averaged proof.
The transverse kinetic cost is
$O(\sum_{i\ne i_0} n F_i/(Z w_i^2))=O(\mathcal P)$ by (3).
In direction $i$ the relative log remainder from the affine
numerators is bounded by $\mathcal P/(n a_i)$, since each factor
at the base point has magnitude at least $a_i/\mathcal P$ and
the input displacement has magnitude at most
$\mathcal P\sqrt{a_i/n}$. Its contribution summed with weights
$nF_i/Z$ is $O(\mathcal P)$ again. For the linear error,
$|\partial_{a_{i_0}}\log F_i|\le\mathcal P$ uniformly by the gap
estimate and the fixed size of $a_{i_0}$. The first longitudinal
moment estimate from the averaged proof therefore costs at most
$$
 \mathcal P\,(\ell+\max h(a_i))
 \sum_i(F_i/Z)h(a_i)^2/\ell^2=O(\mathcal P).
$$
All the constants here may depend on $f$. Consequently some
sample gives a graph objective at most
$$
 nE+\ell\int_0^\infty \left(t f(t)^2+f'(t)^2\right)\,dt+O(\mathcal P).
$$
By (2) and (3), $n(E-E_*)=o(n^{1/3})$ and $T\to\pi^2/6$.
Taking the infimum over $f$ proves the upper half of (1).

The [annulus argument](../a34/README.md) applies, even with these
large first coordinates. In fact the row-sum estimate below gives
$q\le1-c/n$ with an absolute $c>0$. Thus $s=q-2(1-q)/n$
has $1-\max(0,2s-1)^n$ bounded below by a positive constant.
The prefactor in the packing bound costs $O(\log n)$.

## Uniform estimates for arbitrary tuples in the regime

We now turn to the lower bound. Let $X_\lambda=\log(D_\lambda/d)$
and evaluate the functions at the actual scaled labels. Uniformly
on the support one has
$$
 X_\lambda=nU+O(\mathcal P),\qquad
 X_{\lambda+\mathbf e_i}-X_\lambda
     =h(a_i)+O(\mathcal P/(n a_i))=(1+o(1))h(a_i).
 \tag{4}
$$
The first estimate is the harmonic and pair product with Stirling
as above. In the successive ratio the main term is the logarithm
of $1+(n-2i-1)/(\lambda_i+1)$ from the row binomial.
The remaining linear factors involving this row have relative
increments at most $\mathcal P/(n a_i)$ by the gap bounds.
These estimates also hold within relative distance $O(L^{-20})$
of any such tuple, where the size and gap bounds continue to hold
up to a factor of two.

For the incident edges in direction $i$ we have
$$
 J_{\pm}=F_i(a\pm\mathbf e_i/(2m),b)
      \left(1+O\left(\frac{\mathcal P}{n^2 a_i^2}\right)\right).
$$
Indeed in the [edge midpoint formula](README.md#1-graph-bound-and-the-first-row)
every arithmetic mean used to replace a geometric mean changes the
denominator by a relative $O(\mathcal P/(n^2a_i^2))$. Each pair of
positive factors differs by at most 2 and is bounded below by
$n a_i/\mathcal P$. Also $|\partial_{a_i}^2 F_i|\le
\mathcal P F_i/a_i^2$ by differentiating the affine-factor products.
Thus $J_++J_-=2F_i+O(\mathcal P F_i/(n^2a_i^2))$.
The positive residues from the [moment identity](optimality.md#a-moment-identity-for-the-coefficient)
give
$$
 Z=\sum_i R_i(1-2\sqrt{A(a_i)}/(1+2a_i))\ge c/n,\qquad
 \frac{F_i}Z\le C\begin{cases}\sqrt{a_i}, & a_i\le1,\\ a_i^2,&a_i>1 .\end{cases}
$$
This uses $1-2\sqrt{A(a)}/(1+2a)\asymp(1+a)^{-2}$.
Combining these estimates and $a_i\ge n^{-5/6}$ gives
$$
 \sum_i \frac{F_i}{n^2a_i^2}\le\mathcal P Z n^{-3/4},
 \qquad 1-\sum_{\nu\sim\lambda}J_{\lambda\nu}
 =Z(1+O(\mathcal P n^{-3/4})).
 \tag{5}
$$
The sum includes every incident edge, using zeros off the support
for graph entries of a trial vector. The chamber conditions ensure
all these neighboring vertices exist in the full graph.

## Lower bound and localization

Normalize $\sum v_\lambda^2=1$, use $\langle\cdot\rangle$ for
its squared-entry average, and put $\bar Z=\langle Z\rangle$ and
$\mathcal E(v)=\sum_{\{\lambda,\nu\}}J_{\lambda\nu}(v_\lambda-v_\nu)^2$.
The row-sum identity (5) gives
$$
 1-q=\bar Z(1+O(\mathcal P n^{-3/4}))+\mathcal E(v).
$$
Hence the graph objective minus $nE_*$ equals
$$
 \log P-\langle X\rangle+n\langle E-E_*\rangle+
 \frac n2\left\langle \frac Z{\bar Z}-1-\log\frac Z{\bar Z}\right\rangle
 +\frac n2\log(1+\mathcal E(v)/\bar Z)+O(\mathcal P n^{1/4}).
 \tag{6}
$$
All displayed terms except the error are nonnegative by (2),
Jensen, and $P\ge\sum v_\lambda^2 e^{X_\lambda}$. For a lower
bound at the asserted scale it suffices to consider the case that
(6) is $O(n^{1/3})$. Then $\mathcal E(v)/\bar Z=O(n^{-2/3})$.
Also $Z/\bar Z\to1$ and $E-E_*\to0$ in probability under the
squared-entry distribution, so $T\to\pi^2/6$ in probability by (2).

As in [the compact lower bound](optimality.md#lower-bound-on-the-graph-value)
put $t_\lambda=\log P+10\log n-X_\lambda$ and truncate to
$w=v\mathbf1_{t\ge0}$. This costs squared mass at most $n^{-10}$
and changes the energy by $O(n^{-5})$ by (5) and Cauchy–Schwarz.
Since $\bar Z\ge c/n$, this suffices even after multiplication
by $n/\bar Z$. The number of available labels is
$\exp(O(\mathcal P))$, so $|\log P|+|X_\lambda|\le n\mathcal P$.
Expanding the last log in (6) and dropping nonnegative terms now
bounds (6) from below by
$$
 \sum_\lambda t_\lambda w_\lambda^2+
 \frac n{2\bar Z}\mathcal E(w)-o(n^{1/3}).
 \tag{7}
$$

Localize in the variables $\log a_i$ at mesh $L^{-20}$.
Use translates of the cosine window
$\cos(\pi u/2)\mathbf1_{|u|\le1}$ with unit spacing in each
rescaled coordinate, taking all products to obtain functions
$\chi_j$ with $\sum_j\chi_j^2=1$. Along an edge in direction $i$,
the sum of the squared differences of these functions is
$O(L^{40}/(n^2a_i^2))$, by the one-dimensional Lipschitz bound
and the sum-of-squares identity in all other coordinates.
The total energy of $\chi_j w$ summed over $j$ differs from
$\mathcal E(w)$ by the sum over edges of
$J_{\lambda\nu}w_\lambda w_\nu\sum_j(\chi_j(\lambda)-\chi_j(\nu))^2$.
Bounding the product of entries by their mean square, and using
(5), this is $O(\mathcal P n^{-3/4}\bar Z)$.
Its contribution to (7) is $o(n^{1/3})$.

Retain only boxes containing a support site at which
$Z/\bar Z=1+o(1)$ and $T=\pi^2/6+o(1)$, with tolerances tending
to zero slowly enough that the retained squared mass tends to one.
Discarded terms in (7) are nonnegative. At any retained box choose
such a representative site. Throughout this box and the adjacent
sites, each $F_i$ differs by a factor $1+o(1)$ from its representative
value, uniformly. In fact there are $O(L^3)$ factors and the relative
change per factor is $O(L^5 L^{-20})$ by the gap bound, plus
$O(\mathcal P n^{-1/6})$ for adjacency. The same relative estimate
applies to $h(a_i)$. Thus take positive lower bounds $f_i$ on
the edges and $h_i$ on the forward increments of $X$ in direction $i$
equal to $1-o(1)$ times the respective representative values $F_i$
and $h(a_i)$. In particular
$$
 W=\sum_i f_i h_i^2=(1+o(1))2\bar Z\,\pi^2/6,\qquad
 \max_i h_i=O(L).
$$

Apply the line argument of the compact proof. In a retained box,
on any line in direction $i$, count indices $k\ge0$ backwards from
the highest site with nonzero localized entry. Formula (4) and the
interval property of each coordinate section give $t_\lambda\ge k h_i$
on occupied sites. Assign a fraction $f_i h_i^2/W$ of the potential
in (7) to this direction. Use the interpolated half-line inequality
there with $A=n f_i/(2\bar Z)$ and $B=f_i h_i^3/W$. To see its
uniformity, write $S$ for the squared norm on the line and $D$
for the sum of squared differences. The energy plus assigned
potential dominates both $AD$ and
$\alpha A^{1/3}B^{2/3}(S-D/6)-BS$. Thus it is at least
$$
 S\frac{\alpha A^{1/3}B^{2/3}-B}
          {1+(\alpha/6)(B/A)^{2/3}} .
$$
Here $B/A=O(L^3/n)$ even for the smallest $f_i$ and
$\sum_i B\le\max_i h_i$. Summing over lines and directions gives
the localized squared mass times at least
$$
 (1-o(1))\alpha n^{1/3}(W/(2\bar Z))^{1/3}-O(L).
$$
Summing over the retained boxes proves the lower half of (1).
As in the compact proof, the several-stabilizer formula loses
at most $2\log|\mathcal M|=O(\mathcal P)$ in this lower estimate
by testing single coordinate vectors. This finishes the proof.
