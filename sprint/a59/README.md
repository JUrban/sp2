# Audit of both detours at 96f6341

The only error I found at 96f6341 was the imaginary-axis estimate at low heights on the left extension. Commit bf2648b already fixes this in the [tilt and domain argument](../lead/spectral/README.md#tilt-and-domain). Its split at height 1.5 works. Below is a second proof using a smaller height. None of the parameters need to change.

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

## Off-axis estimates

The [integer interval calculation](bounds.py) checks the scalar estimates by the fixed-point operations from [a52](../a52/enclose.py). The midline threshold margins are positive for both heights. The lower bank coefficient $C_-$ exceeds the two chosen values by more than $4.68\cdot10^{-8}$ and $9.43\cdot10^{-8}$ respectively. In the geometry argument the lower bound on $P$ follows already from $r\le.72$, $V\le.55$. The upper height follows directly from $\cosh^2(2.4\pi)>483^2/.69+1$. The inverse angle formula uses $|u|<1/2$ from the strip and the real part of $1+a^2$ is $Q>0$.

For $\xi=e^{i\pi W}$, the argument of $(1+\xi)/(1-\xi)$ has tangent $2\Im\xi/(1-|\xi|^2)$, positive and at most $2T/(1-T^2)$ with $T=.0011$, below the decrement from $\pi/2$. This term is even in $u$, and its second derivative is bounded by $2\pi^2T(1+T^2)/(1-T^2)^2$. The stated positive quadratic improvement of the full angle follows. The numerator of $x'$ is $1+t^2-\pi(2Y^2+1/2)t$, giving the stated midline derivative bound. For the modulus, the remaining derivative has real part $-2\pi(1+t^2)\Im\xi/|1-\xi^2|^2$, hence is negative. Integration of the two-sided logarithmic derivative handles both signs of $u$.

For the curvature estimate, write $q=(2W-1)\xi$ or $q=-\xi$. In either case
$$
 |(\log(1+q)-q)''|\le |q q''|/(1-|q|)+|q'|^2/(1-|q|)^2 .
$$
The linear terms after subtraction of $2(W+i/\pi)\xi$ leave $\Re(-2i\xi/\pi)=2t\cos(\pi u)/\pi$. The derivative of the remaining $D$ error is $2i\pi W\xi^3/(1-\xi^2)$. These give $|E''|<.007696$. Evenness follows from $|1/\bar z-i|=|z-i|/|z|$ and the real part of the reflection formula for $D$. The modulus quotient coefficient is less than $.450914$. In particular the loss using $.008$ and $.451$ is bounded above by
$$
 \left(.004+\frac{.451^2}{2(1-(.451\cdot.04)^2)}\right)u^2<.106u^2\qquad (u\ne0).
$$
For the tilt, $\Re\zeta\le A/\cosh(\pi Y)$ follows by $\cosh^2(\pi Y)\ge1+\cos(\pi u)$. Each pole term has real part $X/(X^2+(V\pm B)^2)$, so exactly the tested inequality (3) after multiplication by $X$ covers this loss. The case $X=0$ has $u=0$ and exact cancellation of the rational real parts.

## Packet transfer

I checked [packet.md](../lead/spectral/packet.md) using the Fourier estimates of [a37](../a37/product.md) as input. For product and quartic parameters $2.070\le D_0\le2.105$ the stated lower bounds for $\gamma,\delta$ hold directly by expansion. The $\sigma\ge1$ part uses $D_0>2\cdot1.01$. For the mixed Gaussian integral put $S=(X_i+X_k)/2-X_j$ and $V=X_i-X_k$. Completing the square gives
$$
 \left(\frac2{\sigma R}\right)^m
 K_{L(1+D/R)/2}(V)K_{2\sigma/R}(S)
 \exp(2\pi i\sigma D\langle S,V\rangle/R).
$$
Since $L(1+D/R)=\sigma/R=\Re z$, the sign is correct with linearity in the first slot and coefficients $\overline{u_i}u_k$. Both the mixed overlap and the $F$ Gram formula follow. For the $H$ Gram calculation the $x$ integral has width $\sigma^2$ and frequency $\sigma(P-G/2)$. It gives $\sigma^{-2m} K_{\sigma^2/4}(G)K_1(P-G/2)$ in modulus. Passing to the geometric mean of the width-one factors leaves $K_{(\sigma^2-1)/4}(G)$, including its negative width inside the circle. Combining with $K_\gamma$ yields $K_\delta$ as claimed.

The short Schur cost is at most $10(1+e^{-.002m})\cdot2(1+L^m)<30$ in the given units because $L<.233$. The quartic short cost is at most $(5+e^{-.006m})\cdot2(1+L^m)<11$. For the long part the two path directions have positive matrix
$$
 S_2=\operatorname{diag}(1,L)-\frac{1}{4\kappa}\binom{-1}L(-1,L),\qquad
 \det S_2=Lh/\kappa .
$$
The half turn preserves the selected endpoint weight $|u_ju_k|^2$. The two residuals average to $(h/\kappa)G$. Thus the new cutoff is $.45(h/\kappa)^2$ exactly. The comparison $\kappa\ge\kappa_0$ uses $2(.99)(.9)(1.53)>2(2.331-1)+.01$ inside the unit circle. Outside, $\kappa/h\le\kappa_0/h_0$ follows from $C(g-g_0)\le g_0\delta$ via $1.2\cdot.23 < (2.070-1-.005)/2$. The other cases are automatic. The old radial proof applies at the *same translated center* for each new summand since its estimates are uniform over all centers. No estimate of the new $\kappa$ from above is needed. The factor $\sigma^{-2m}$ cancels after squaring the mixed identity. Finally $L/R=\sigma-\Im z$ and $A_z^*=\overline{A_z}$, so the spectral radius argument is valid for complex weights and gives the claimed constants. Every step allows odd $n$.
