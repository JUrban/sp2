# Audit of both detours at 96f6341

I found a local error in the [tilt and domain argument](../lead/spectral/README.md#tilt-and-domain). The pole bound survives with the following replacement. None of the parameters need to change.

For $w=s+iy$ in the extension $-2b\le s<0$, the assertion $\Re\zeta^2\le0$ fails at $y=0$. In fact $a$ is real there. Use the following split instead.

* If $|y|\le.01$, then $|v|\le\cosh(.01\pi)/461$ and $|a|^2\ge |v|^{-2}-1>460^2$.
* Otherwise $\tanh(\pi|y|)>\tan(2\pi b)\ge |\tan(\pi s)|$. Hence $|\Im v|>|\Re v|$, giving $\Re\zeta^2<0$ and $|\Im a|\ge1$.

Thus $|a\pm iB|\ge 1-B>r_B$ throughout the extension. The removable points of each reciprocal are clear from $1/(a\pm iB)=v/(R\pm iBv)$. On the Cauchy disks of radius $.05$ centered up to height $1.9$, one can simply use $|v|\le\cosh(1.95\pi)/461<1/2$, so $|a|>\sqrt3$ there. This also covers both sides of both edges. At the two infinite ends, $a^2\to-1$ uniformly, which suffices for the limiting maximum principle even without choosing a sign.

## Topology

On the open strip $0<s<1$, $\Re\zeta>0$. The imaginary-axis values of $a$ away from the original edges require $\zeta\in(0,1]$ real, which gives just the slits. The poles $a=\pm iB$ are on the removed bank intervals. On the folded region $|a|<.6$ we can take $\zeta=\sqrt{1+a^2}$ with positive real part and $v=1/\zeta$. Then $|Av|>1$ and $\Re v>0$. The two roots of $\xi^2-2iAv\xi-1=0$ have moduli with product one, neither on the unit circle. The inner root has positive imaginary part, giving a unique upper preimage with $0<s<1$ and analytic dependence on $a$. The only ambiguity among these $a$ values with the same $w$ is the sign $a\leftrightarrow -a$. For $X>0$ the two upper cuts are disjoint, since both have $\Re a=X>0$ and opposite signs of $\Im a$. On $X=0$ they glue to the original slit up to $V=.55$, with each remaining straight ray carrying two boundary values.

At $a=0$ the inverse $w(a)$ is analytic with $w(a)-w(0)$ of order two. Its derivative vanishes only there on these pieces, by differentiation of the sine equation. This creates a corner between the two distinct images of the initial polygonal segments. At $V=.55$ each side joins the straight bank from its own side. Thus the deleted set is a pair of conjugate notches attached to the top and bottom on truncation at any height greater than $2.4$. Equivalently one can split along the entire midline, cancel the auxiliary integrals on the uncut central segment, and keep both bank integrals above and below it. In this alternative proof of Cauchy's formula, a real evaluation point on the auxiliary dividing line is handled by a limit from nearby real points after the cancellation. The boundary integrands are bounded locally for fixed $m$ and the closing arcs vanish. All the deleted points have $|\Im w|\ge Y_0$, since throughout either deleted polygon $X\le.72V$ gives $P>0$ and $|\zeta|\le1$.

## Exact polygon check

[polygon.py](polygon.py) checks (1) and (3) of the detour proof, every pole distance, the slope factor and the bound on $U$ independently of floating point. For (1) set $p=2(V^2-X^2)-(V^2+X^2)^2=PV^2$. The polynomial tested for height is
$$
 .99999\,p(1+p/2)Q-1.24XV ,
$$
divided exactly by $V^2$ on the initial segment. The offset test uses $\pi>3.14$. For (3) start with $.99999 Q^2-16.8 XV^2$, and clear one squared distance at a time. Every denominator is positive by a separate check, using $(V+B)^2\ge(V-B)^2$. On each linear segment parametrized by $t\in[0,1]$ we prove positivity by recursive interval halving and the nonnegative Bernstein basis. For $f=\sum_{j=0}^k f_j t^j$ the coefficients in that basis are $\sum_{j=0}^i\binom{i}{j} f_j/\binom{k}{j}$. At most five intervals suffice per test per segment. The original [bank.py](../lead/spectral/bank.py) also replayed with 683 intervals and the reported gains.
