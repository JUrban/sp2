# Optional maximal slope for the prescribed slit

The [bank and descent proof](slit.md) allows a slightly larger $b$ if the bank function uses the entire height-dependent allowance of the [optimal slit argument](../a14/optimal.md). For $Y_0\ge2$ write $A=\cosh(\pi Y_0)$,
$$
 Y(\theta)=\pi^{-1}\operatorname{arcosh}(A/\cos\theta),
 \qquad c_* = \frac4\pi\int_0^{\pi/2} C(Y(\theta))\cos^2\theta\,d\theta .
$$
Here $C$ is defined in [the bank estimate](slit.md#sharp-bank-coefficient-for-this-u). The optimality proof applies at every $Y_0\ge2$ by the formulas there, with maximal slope $\pi c_* /(2A^2)$ for the prescribed strip, cuts and boundary data. Given $0<c\le c_*$, one can retain $b=\pi c/(2A^2)$ and all the bank, central rectangle, tail, vertical descent and curvature conclusions of [slit.md](slit.md) by modifying $U$ alone. The following coefficients are within $2\cdot10^{-8}$ of $c_*$ by [directed checks](optimal.py).

| $Y_0$ | Admissible $c$ | Lower bound on packet ratio |
|---:|---:|---:|
| 2 | .31125012 | 1.89198 |
| 2.1055 | .31274184 | 2.00009 |
| 2.2238 | .31406243 | 2.121510 |
| 2.4 | .31549500 | 2.30251 |
| 2.49543 | .31606567 | 2.400563 |
| 2.5 | .31609003 | 2.405258 |
| 3.082 | .31777875 | 3.002132 |
| 3.7 | .31820142 | 3.632686 |

## The tilted function

Let $k(\theta)=\cos\theta\, C(Y(\theta))$ for $|\theta|<\pi/2$, zero at the endpoints, with odd reflection across the imaginary diameter. Use
$$
 Q(z)=\frac1{2\pi}\int_{-\pi}^{\pi} k(\theta)
 \frac{e^{i\theta}+z}{e^{i\theta}-z}\,d\theta,\qquad
 j=\frac{\sin(\pi w)/A}{1+\sqrt{1-(\sin(\pi w)/A)^2}},\qquad
 U(w)=\frac{c}{c_* A}Q(j).
$$
The Poisson formula gives $|\Re U|\le1/(\pi A)<.0012$. The imaginary diameter has $\Re Q=0$, so $\Re U$ has the sign of $\Re j$, hence of $\Re\sin(\pi w)$ by the identity $\sin(\pi w)/A=2j/(1+j^2)$. In particular $\Re U\le0$ on the left displaced edge and $\Re U=0$ on the right. On both banks $\Re U=(c/c_*)C(Y)/\cosh(\pi Y)$, as required. Boundary values exist at every finite height, including the branch point. Indeed $k$ is real analytic away from the imaginary diameter endpoints, so locally subtract a holomorphic function with these real parts on the circle, then reflect across that arc to continue $Q$ there. The reflection for the real part alone follows by harmonic reflection with zero continuous boundary values, and a harmonic conjugate locally supplies the continuation.

The Taylor series of $Q$ is real and odd with initial term $c_*z$. Its other coefficients have magnitude below $.009$. In fact for odd $n\ge3$ subtract $\cos\theta/\pi$ from $k$ to bound the coefficient by
$$
 \frac4\pi\int_0^{\pi/2} (1/\pi-C(Y(\theta)))\cos\theta\, |\cos(n\theta)|\,d\theta <.009
$$
using $.31<C\le1/\pi$, orthogonality and Cauchy–Schwarz. Thus for $r=|j|\le.11$,
$$
 \left|\frac{Q'(j)}{c_*}-1\right|\le\frac{.009}{.31}\frac{3r^2}{(1-r^2)^2}<.1r^2
$$
when $r>0$, with equality to zero at zero. This applies up to absolute height $1.5$ since $r\le56/(267\cdot1.977)$. Therefore the original bounds $|U'|\le60b$ on this range and $|U'|\le3b$ up to absolute height $.501$ persist after multiplying the derivative formula by $Q'(j)/c_*$. On the real line $u=\sin^2(\pi s)$ gives
$$
 |U'(s)|\le b\frac{(1-u/2)(1+.1u/A^2)}{1-u/A^2}\le b.
$$
The sign of $U'(s)$ remains the same, $U'(0)=b$, and $-U'(s)\ge.9b$ if $1-s\in[0,10^{-4}]$.

The original proof needs only $|\Re U|<.0012$ for the long verticals, tails and bank integrals. In the central derivative estimate replace the Cauchy bound by $|U'|\le2\cdot.0012/.05$ from the first Fourier coefficient of $\Re U$ on the circle of radius $.05$. This retains $|F_x'|\le16$. All the stated conclusions follow with the same constants.

## Checking the slope

For completeness the quadrature uses the composite midpoint rule for
$$
 g(\theta)=\cos^2\theta\,(C(Y(\theta))-.31),\qquad 0\le\theta\le\pi/2.
$$
At the final endpoint put $g=0$. From the derivative identity in [slit.md](slit.md),
$$
 C'=\pi\tanh(\pi Y) C-B,\qquad
 B=\frac{1+t^2-\pi(2Y^2+1/2)t}{1-2Yt},\qquad t=e^{-\pi Y}.
$$
Hence $0<C'<.05$ as $B\ge1-\pi(2Y^2+1/2)t>.95$. Also $B<1.01$ and
$$
 |B'|\le\frac{2\pi t^2+4\pi Yt+\pi^2(2Y^2+1/2)t+1.01\cdot2\pi Yt}{1-2Yt}<.25
$$
by monotonicity from $Y=2$. This gives $|C''|\le\pi/267^2+.05\pi+.25<.5$. Since
$$
 Y'=\frac{\tan\theta}{\pi\tanh(\pi Y)},\qquad
 Y''=\frac{\sec^2\theta-\tan^2\theta/\sinh^2(\pi Y)}{\pi\tanh(\pi Y)},
$$
one has $|g''|\le.018+5\cdot.05/3+.5/9<.16$ in the interior, sufficient by continuity for the midpoint estimate even on the last cell. The composite midpoint error after multiplication by $4/\pi$ is below $.033/N^2$ for $N$ cells. The script uses $N=4096$, replaces $C$ by $C_-$ at the midpoints with an extra error $\le1.02\cdot10^{-11}$, and adds the constant $.31$ exactly.
