# The two angular thresholds at the same radial width

[First wide-cap proof](wide.md) · [Directional result](direction.pdf) · [Finite coefficient check](joint.py) · [Output](joint.log)

**Theorem.** For unit vectors $y_i$ of dimension sixteen and
$0<w_i\le1$, put $a_i=1-w_i$. Suppose
$$
 2\,y_i\cdot y_j\le1+g(a_i+a_j)/2,\qquad i\ne j,\quad g=1/15.
$$
For every unit vector $e$,
$$
  \sum_i w_i\left(2(e\cdot y_i)_+^2-13/14\right)_+\le15/7 .
  \tag{1}
$$
The equality cases on the contributors are the same as for
[the first proof](wide.md), namely sixteen contacts over a simplex
or thirty over a cross-polytope. All their weights are one.

In particular for unit ball packings this extends to all widths
$0<h\le4/15$ for the weight $(1-x/h)_+$ at squared distance $4+x$.
By convex interpolation with the [directional result](rank.md) we get
$$
 \sum_i w_i\left(2(e\cdot y_i)_+^2-t\right)_+
 \le1+16(1-t),\qquad 13/14\le t\le1 .
$$
The sixteen contacts over a simplex give equality throughout. The width
$4/15$ is best possible for this **simultaneous** result by taking
$t=1$. At $t=13/14$ alone the obstruction from the cross-polytope
gives only $h\le2/7$. To see this take 30 directions in 15 opposite
pairs of transverse directions over a common height with squared value
$1/2+x/(2(4+x))$. Points at squared radius $4+x$ on these directions
are separated by at least two. The derivative of the left side in (1)
at $x=0$ is $30(1/4-1/(14h))$.

## Necessary conditions for a violation

We keep the notation of [the first proof](wide.md) and give all
changes here. In particular $a=13/14$, $U=15/14$, $s=1/15$,
$\sqrt2 y_i=X_i+z_i e$, $z_i>\sqrt a$ on the contributing set,
$u_i=|X_i|^2=2-z_i^2$ and $v_i=X_i/\sqrt{u_i}$.
Write $m=\sum w_i$, $M=\sum w_i u_i$, $W=\sum w_i/u_i$,
$R=MW-m^2$, $D=\sum w_i a_i/u_i$ and $J=\sum w_i a_i$.
Suppose the left side of (1) is at least $2U$.
The initial projection argument now gives $m>13$. Indeed if $m\le13$
then $g\sqrt{(1+g)m^2+m}<\sqrt a$, which would give $m\ge16$.
There are no zero $u_i$ and $M\ge(1-g)m-1$ as before.

The first cubic in that proof still applies verbatim with the new
$g$. In particular $(1-g)/U^2>4/5$ and the endpoints in the
derivative test still work. With $b=8/15$, $c=4/5$, $k=2Uc$,
$F_0=s(1-b^2)$, $\eta=(g/U)(s+b+g/U)^2$, $\lambda=b^2-2sb+3/17$
we have $m<75/2$ and
$$
 F_0 m(m-46)+k[m(s+b^2)-(1+b)^2]
 -\frac{k^2}4(1-s+4b^2/\lambda)+(46F_0-\eta m)J\le0 .
 \tag{2}
$$
The coefficient of $J$ is positive. Substituting
$J=(8/5)(75/2-m)$ gives a quadratic with positive leading coefficient
and minimum above $.47$. Thus $J<(8/5)(75/2-m)$.

## The full trace inequality

Put
$$
 E=W(m-2-M/U)\ge0,\quad K=\sum w_i^2a_i,\quad
 A=\sum_i w_i(v_i v_i^\top-sI).
$$
For $q_{ij}=v_i\cdot v_j$ set
$$
 l_{ij}=\frac{1+g(a_i+a_j)/2-z_i z_j}{\sqrt{u_i u_j}},
 \qquad
 S=\sum_{i\ne j} w_i w_j(1+q_{ij})(l_{ij}-q_{ij}).
$$
Every summand is nonnegative. Before (7) of the first proof, keep
$\|A\|_F^2$ and keep the diagonal from the radial cost sum, which
saves $2g\sum_i w_i^2 a_i/u_i\ge2gK/U$. Also keep the unused
separation. Indeed the pair excess there is exactly
$$
 |X_i-X_j|^2-2=2\sqrt{u_i u_j}(l_{ij}-q_{ij})-
 (z_i-z_j)^2-g(a_i+a_j).
$$
The coefficient of $l_{ij}-q_{ij}$ in that identity for the trace
is at least $w_i w_j(1+q_{ij})$ by AM-GM.
Thus with $\rho=13/30-(2U-1+g)/(4a)=7/65$ we have
$$
 \rho R+E+\|A\|_F^2+2gK/U+S
 \le (gm-2+g^2J/4)D+(g/2)(WJ-mD).
$$
Set
$$
 \beta=gm-2+g^2J/4,\qquad \alpha=(\beta)_++gJ/2 .
$$
Use $J/U\le D\le J/U+W-m/U$, the second inequality following
by subtracting $D$ from $W$. Also
$W-m/U=(R+2m+UE)/(U(m-2))$.
We obtain
$$
 \left(\rho-\frac{\alpha}{U(m-2)}\right)R+
 \left(1-\frac{\alpha}{m-2}\right)E+\|A\|_F^2+2gK/U+S
 \le T:=\frac1U\left(\beta J+\frac{2m\alpha}{m-2}\right).
 \tag{3}
$$
Both coefficients on the left are positive. For $13<m\le28$,
$\beta+gm/(m-2)<0$ using $J\le m$ and $m/(m-2)\le13/11$,
so $\alpha=gJ/2$ and the coefficients are positive directly.
For $28<m<75/2$ one can bound $m,J$ above by $75/2$ and $m-2$
below by 26.

If $J=0$ the unweighted proof already gives (1) and the equality
cases. Hence assume $J>0$. By (3) we have $m>28$. In particular
$J<16$.
## A second cubic near the cross-polytope

Let $r_i=\sqrt{u_i}$. The sum
$$
 \sum_{i,j}w_i w_j(1+q_{ij})^2
 [r_i r_j q_{ij}+z_i z_j-1-g(a_i+a_j)/2]
 \le4(m-J)
$$
by the pair hypothesis off the diagonal and by $r_i^2+z_i^2=2$
on it. For the lower bound write $V_{1i}=v_i$ and
$V_{2i}=v_i v_i^\top-sI$, and for either $h=1,2$ put
$B_h(t)=\sum_i w_i t_i V_{hi}$. We use $B_h(1)$ for constant arguments.
Since the Gram factors in degrees one and two are $q_{ij}$ and
$q_{ij}^2-s$, and $q_{ij}^3-(3/17)q_{ij}$ gives a positive semidefinite
kernel, the lower bound is the sum of
$$
 \frac2{15}\left(\sum_i w_i r_i\right)^2
 +(1+s)\left[\left(\sum_i w_i z_i\right)^2-m^2-gmJ\right]
 \tag{4}
$$
and, for $h=1,2$ respectively with $(p,d)=(20/17,2),(2,1)$, the terms
$$
 p|B_h(r)|^2+d|B_h(z)|^2
 -d|B_h(1)|^2-dg\langle B_h(1),B_h(a)\rangle .
 \tag{5}
$$
Here $B_h(a)$ uses the list of $a_i$.

For (4) use the weighted variance formula for both squares.
The differences of radii satisfy
$$
 (r_i-r_j)^2\le\frac U4\,\frac{(u_i-u_j)^2}{u_i u_j},\qquad
 (z_i-z_j)^2\le\frac{U^2}{4a}\,\frac{(u_i-u_j)^2}{u_i u_j}.
$$
Thus the total variance loss is at most
$[sU/2+(1+s)U^2/(4a)]R$.
Using $M\le U(m-2)$ the part before this loss is at least
$$
 4m+\frac{m(m-30)}{15}-g(1+s)mJ .
$$

For (5) let $b_i'=(r_i+z_i)/2$, with weighted mean $\bar b$.
Then $.95<\bar b\le1$. Indeed the concave function
$(\sqrt u+\sqrt{2-u})/2$ is at least $.707+.272u$ by the two
endpoints, and $M/m\ge1-g-1/28$. Also
$$
 |b_i'-b_j'|\le .09\,\frac{|u_i-u_j|}{\sqrt{u_i u_j}} .
$$
For this, the factor in question is
$(r_i r_j/2)|1/(r_i+r_j)-1/(z_i+z_j)|$. If the difference
is nonnegative, with $t=r_i+r_j$ it is at most
$t(1-t/(2\sqrt2))/8\le\sqrt2/16$. If negative the magnitude
is at most $(U/4)(1/\sqrt a-1/\sqrt U)<.09$
using $\sqrt{a/U}>.91$ and $\sqrt U<1.04$.
The variance identity and $|V_{hi}|\le1$ give
$$
 |B_h(b')-\bar b B_h(1)|\le .09\sqrt R .
$$
By Cauchy the first two terms of (5) sum to at least
$k'|B_h(b')|^2$ where $k'=4pd/(p+d)$. With
$|B_h(a)|\le J$, (5) is bounded below by
$$
 -\frac{(.18k'\sqrt R+dgJ)^2}{4(.95^2 k'-d)}
$$
by completing the square in $|B_h(1)|$. Including the loss from
(4), the total loss is at most
$.52 R+.07J\sqrt R+.008J^2\le.60 R+.024J^2$.
The bound on the cubic sum now gives
$$
 Z:=\frac{m(m-30)}{15}+(4-g(1+s)m)J-.024 J^2\le .60 R .
 \tag{6}
$$

## Restricting the two scalar parameters

By (3) and (6),
$$
 Z\left[U\rho(m-2)-\alpha\right]
 -.60\left[\beta J(m-2)+2m\alpha\right]\le0 .
 \tag{7}
$$
In fact this forces $30-m>2J/3$. The following small polynomial
computations are in [joint.py](joint.py). Each polynomial has degree
at most four before substitution.

* For $m\ge30$ write $m=30+7.5x/(1+x+y)$,
  $J=12y/(1+x+y)$, so $x\ge0,y>0$ by (2). Here
  $\alpha=gJ/2+\beta$. Multiply the left side of (7) by
  $(1+x+y)^6$. All 27 nonconstant coefficients are positive and
  the constant is zero.
* For $0<30-m\le2J/3$, substitute $m=30-2Jr/3,\ J=16t$
  with $0<r\le1,\ 0<t<1$. Check both choices
  $\alpha=gJ/2$ and $\alpha=gJ/2+\beta$. The result in the tensor
  Bernstein basis of degree four on the unit square is positive
  at every index with positive second index and zero for the rest.
  Equivalently set $r=x/(1+x),t=y/(1+y)$, multiply by
  $(1+x)^4(1+y)^4$ and inspect the coefficients. At $r=1$ the
  terms of degree four in $x$ give the check.

Thus neither region can occur. Put $\delta=30-m>2J/3$. We have
$\beta=g(-\delta+J/60)<0$. Then
$$
 T/J\le(g/U)(14/13-39\delta/40)
 \le .068(1-.9\delta).
$$
The first upper bound forces $\delta<10/9$ and the second comparison
holds at both ends of this interval. In particular $J<5/3$.
## A matching excludes the rest

At these parameters (3) implies
$$
 .105 R+.99 E+\|A\|_F^2+(2g/U)K+S
 \le .068(1-.9\delta)J .
 \tag{8}
$$
In particular $R\le.65J$, $E\le.07J$ and $\|A\|_F<.17$, using
$J<1.5\delta$ and $\delta(1-.9\delta)\le5/18$.
Moreover
$$
 0\le W-m=\frac{R+UE+m\delta/14}{U(m-2)}\le .12\delta .
$$
Thus $W\le30$ and $W/m\le1.005$. The Cauchy bound
$|mD-WJ|\le\sqrt{RWD}$ from the first proof now gives $D\le1.2J$.
Indeed $v=D/J$ satisfies $v\le1.005+\sqrt{.65\cdot30v}/28$,
which fails for $v\ge1.2$.

For each $i$ there is at most one $j\ne i$ with $q_{ij}<-.76$.
Two such neighbors have mutual product at least
$2(.76)^2-1>s+g/U$, impossible by (3) of the first proof.
Let a prime on a sum mean that the diagonal and these matching
pairs are omitted. For the quantity
$$
 Q=\sum_{i,j}' w_i a_i w_j q_{ij}^2
$$
we have
$$
 Q\ge (m/15-\|A\|_F-1)J-K
 \ge (.83-\delta/15)J-K .
 \tag{9}
$$
Indeed the whole second moment in row $i$ is at least
$m/15-\|A\|_F$, the missing diagonal costs $w_i$ and the
possible partner costs at most one.

To bound $Q$ above, use
$q^2\le l^2+6.34(1+q)(l-q)$ for $l\ge q\ge-.76$,
since $-(q+l)\le 1.52\le6.34(1+q)$.
Thus
$$
 Q\le\sum_{i,j}w_i a_i w_j l_{ij}^2+6.34S .
$$
Put $b_*=\sum_i w_i z_i^2/(u_i W)=2-m/W\in[1,1.005]$.
In the numerator of $l_{ij}$ split
$$
 b_*-z_i z_j\quad\text{and}\quad
 g(a_i+a_j)/2-(b_*-1).
$$
The squared norm of the first part with weights
$w_i a_i w_j/(u_i u_j)$ is at most
$$
 \sum_{i,j}\frac{w_i w_j}{u_i u_j}(b_*-z_i z_j)^2
 = 2b_*\sum_{i<j}\frac{w_i w_j}{u_i u_j}(z_i-z_j)^2
 \le .55 R .
$$
For the second, drop the nonpositive cross term and bound $a_i$
by one as needed. Its squared norm is at most
$$
 (g^2/2)(WD+D^2)+(W-m)^2D/W\le .087 J .
$$
Here $D\le1.2J\le2$. By the two-term inequality for squares with
multipliers $8/5,8/3$,
$$
 Q+K\le .88R+.232J+6.34 S+K
 \le [.232+8.4\cdot .068(1-.9\delta)] J
$$
using (8). This contradicts (9) for every $\delta\ge0$. All
stretched cases are therefore excluded. This proves (1).

## Arithmetic

All decimals in the proof are rational. From this directory use
`python -IB joint.py | diff -u joint.log -`
with SymPy available and shell pipe failure detection enabled.
The computation checks scalar comparisons and the two polynomial
regions. No packing data or search is used.
