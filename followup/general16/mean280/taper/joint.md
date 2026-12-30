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
