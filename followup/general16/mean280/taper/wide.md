# A sharp cap bound with both angular and radial slack

[Earlier cap theorem](../../angular/cap/heights.pdf) · [Directional result](direction.pdf) · [Rational constants](wide.py) · [Output](wide.log)

Let $y_i$ be unit vectors in $\mathbb R^{16}$, with weights
$0<w_i\le1$ and $a_i=1-w_i$. Suppose
$$
 2\,y_i\cdot y_j\le1+g(a_i+a_j)/2,\qquad i\ne j,\quad g=1/20.
 \tag{1}
$$
This holds for the directions to neighbors at squared distance $4+x_i$
in a unit ball packing with weights $w_i=(1-x_i/h)_+$,
discarding zero weights, whenever $0<h\le1/5$. Indeed the first bound
is then $2\,y_i\cdot y_j\le\sqrt{1+(x_i+x_j)/4}$.

**Theorem.** For every unit direction $e$,
$$
  \sum_i w_i\left(2(e\cdot y_i)_+^2-13/14\right)_+\le15/7 .
  \tag{2}
$$
Equality occurs only with unit weights on the contributors, and
in exactly the same configurations as at contact. The contributors
are sixteen points over a regular simplex or thirty points over a
regular cross-polytope. Both examples attain equality.

The angle cutoff is $\arccos\sqrt{13/28}>45^\circ$. The earlier
unweighted proof is in Section 4 of the cap paper. The result here
preserves the full strength of that bound for neighbors with varying
radii. It also gives by convexity, for $13/14\le t\le1$,
$$
  \sum_i w_i\left(2(e\cdot y_i)_+^2-t\right)_+
  \le 1+16(1-t)
$$
in the packing case by the [sharp directional theorem](rank.md).
The regular simplex example attains this entire line.

## Setup

Write $a=13/14$, $U=2-a=15/14$ and decompose
$\sqrt2 y_i=X_i+z_i e$ with $X_i\perp e$. Retain only contributors,
so $z_i>\sqrt a$. Write
$$
 u_i=|X_i|^2=2-z_i^2,\quad f_i=U-u_i,\quad
 m=\sum_i w_i,\quad M=\sum_i w_i u_i,\quad H=\sum_i w_i z_i^2.
$$
Assume the left side in (2) is at least $2U$. We have
$H\ge am+2U$. If $u_i=0$ then no other contributor is possible
since $\sqrt{2a}>1+g$, so all $u_i>0$.


Put $P=\sum_i w_i z_i$, $D_z=\sum_i w_i a_i z_i^2$.
Projection and the crude bound $1+g$ on off-diagonal products give
$$
 H^2\le\left|\sum_i w_i z_i\sqrt2 y_i\right|^2
       \le (1+g)P^2+H\le ((1+g)m+1)H.
$$
Hence $M\ge(1-g)m-1$. Also
$P^2\le|\sum_i w_i\sqrt2 y_i|^2\le(1+g)m^2+m$.
For $m\le16$ this gives $gP<\sqrt a$. Use (1) more precisely to get
$$
 H^2\le P^2+H-D_z+gP\sum_i w_i a_i z_i\le (m+1)H
$$
since $z_i>\sqrt a$. Thus $am+2U\le H\le m+1$ when $m\le16$.
In particular $m\ge16$ in all cases.

## A cubic excludes large weighted populations

Let $v_i=X_i/\sqrt{u_i}$ and $q_{ij}=v_i\cdot v_j$.
With $s=1/15$, $c=4/5$, the following height correction holds.
$$
 q_{ij}\le s+\frac{g}{2U}(a_i+a_j)-\frac c2(f_i+f_j)
 \quad(i\ne j).
 \tag{3}
$$
In fact let $\kappa=1+g(a_i+a_j)/2$. The upper bound
$(\kappa-xy)/\sqrt{(2-x^2)(2-y^2)}$ with $x=z_i,y=z_j$
has negative derivative in $x^2$ of magnitude
$$
 \frac{2y/x-\kappa}{2(2-x^2)^{3/2}\sqrt{2-y^2}}
 \ge \frac{1-g}{2U^2}>\frac c2 .
$$
For the inequality the expression increases with $y$ and with $x$.
The derivative in $x$ has the sign of
$(8x^2-4)y-3\kappa x^3$, which is positive. Indeed
$(8x^2-4)/x^3$ attains its minimum on $[\sqrt a,\sqrt2]$ at an
endpoint by differentiation, and both endpoints work even with
$y=\sqrt a$, $\kappa=1+g$. Start at $x=y=\sqrt a$ and integrate in
the two squared heights to get (3).

Set $b=8/15$, $F(t)=(t-s)(t+b)^2$, and define
$$
 B=\sum_i w_i v_i,\qquad A=\sum_i w_i(v_i v_i^\top-sI).
$$
A weighted spherical polynomial sum gives
$$
 \sum_{i,j} w_i w_j F(q_{ij})
 \ge F_0 m^2+\|A\|_F^2+\lambda |B|^2,
 \quad F_0=s(1-b^2),\quad\lambda=b^2-2sb+3/17>0.
 \tag{4}
$$
Here $2b-s=1$. The sum of cubes is at least $(3/17)|B|^2$
by positivity of the degree-three zonal polynomial, or by
projecting the tensors $v_i^{\otimes3}$ onto their trace part.

At the diagonal $F(1)=46F_0$. Off the diagonal, since
$|q_{ij}+b|\le s+b+g/U$, (3) gives
$$
 F(q_{ij})\le \eta(a_i+a_j)/2
    -(c/2)(r_i+r_j)(q_{ij}+b)^2,\quad
 \eta=\frac gU(s+b+g/U)^2<F_0 ,
$$
where $0\le r_i\le f_i$ are chosen with $\sum_i w_i r_i=2U$.
For the negative term use
$$
 \sum_{j\ne i} w_j(q_{ij}+b)^2\ge
 m(s+b^2)-(1+b)^2-\sqrt{1-s}\|A\|_F-2b|B|.
$$
Indeed $v_i^\top A v_i$ is the pairing of $A$ with $v_i v_i^\top-sI$.

Write $V=\sum_i w_i^2$ and $k=2Uc=12/7$. Compare with (4)
and complete the two squares to obtain
$$
 (F_0-\eta)m^2+(\eta m-46 F_0)V+
 k\left[m(s+b^2)-(1+b)^2\right]
 -\frac{k^2}4(1-s+4b^2/\lambda)\le0 .
$$
This is impossible if $m\ge75/2$. Indeed the terms after $V$
already sum to a positive number there. If $\eta m<46 F_0$,
substitute $V\le m$ to give a lower bound. The resulting quadratic
is increasing there and at $75/2$ it is
$11073347/21917700>1/2$. Thus
$$
 16\le m<75/2 .
 \tag{5}
$$
