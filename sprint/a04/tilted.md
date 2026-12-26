# A tilted reconstruction and a strict one-sided exclusion

Use the notation and equation numbers of Peng–Wu, `../../papers/pengwu-sprint.txt`. Write $p=2/\pi$, $T=1/p$ and $R(t)=t^m f(t)$. The following consequence uses the saddle and energy estimates of that paper. It is an asymptotic proof with unspecified positive constants.

**Claim.** Along any sequence of normalized crossing pairs with $m\to\infty$ and a uniform exponential cancellation estimate (59) on a fixed closed interval $I$ of positive heights and its reflection, we have $\limsup q<p$. In particular this holds uniformly for all normalized finite weighted point sets by [weighted.md](weighted.md). A hypothesized subsequence $q\to p$ would satisfy the estimate on $10.5\le |Y|\le13$ by the same interpolation as in the lead proof, absorbing polynomial factors and using the enlarged-gap dichotomy.

## Proof

By Peng–Wu Proposition 1 it suffices to exclude a sequence with $q\to p$. Take a fixed tilt $\psi$ as in §§12–15 for this arc, with $\psi(0)=0$, $\psi'(0)=1$. Changing the endpoints of the interval in §12 just requires choosing a positive interior height and reflecting it. The rational profile is negative away from the intervals, and the same divergent positive bump forces the desired positive derivative. Fix $\tau>0$ as there and take $\varepsilon>0$ small enough for the subsequent estimates. Put
$$
 D_\varepsilon=D+\varepsilon\psi,\quad F_x=D_\varepsilon-xZ,
 \quad s(x)=s_{\varepsilon,x},\quad x_*=p-\varepsilon^{3/4},
 \quad A=(1/2+\tau)\varepsilon^2.
$$
Here $s(x)$ denotes the real saddle of (77), strictly increasing on $0\le x\le x_*$. The only use of geometry in Peng–Wu §§12–15 was (59). The same proof now gives

* the absolute integral of $W(w)e^{m(D(1-w)+\varepsilon\psi(w))}f(Z(1-w))$ on $\Re w=-\varepsilon$ is $\le e^{-mA}$ by (69)–(74),
* on $\Re w=1$ the absolute integrals of the subtracted constant and of the $x>x_*$ part of the dual transform are each $\le e^{-mA}$ by (65), (75),
* by (74)–(80) and the uniform positive prefactor for the fixed tilt,
$$
 \int_{[0,x_*]} e^{mF_x(s(x))}\,d\nu(x)\le e^{-mA}.
$$
For the last bound absorb $O(\sqrt m)$ into the spare exponential margin in (74). Equations (75) and (80) hold with either choice of endpoint assignments.

Since $s(0)=-\varepsilon+O(\varepsilon^2)$ and $F_0(s(0))=-\varepsilon^2/2+O(\varepsilon^3)$, continuity in $x$ for fixed sufficiently small $\varepsilon$ implies $\nu([0,x_0])\le e^{-m\tau\varepsilon^2/2}$ for some fixed $x_0>0$. Thus the proof of (43)–(44), which uses (42) as input, implies exponential smallness of $R$ on every compact subinterval of $(p,T)$. To be precise, shrink $x_0$ if needed so that $x_0<P(u)$ for the compact set of real $u$ in question. The tail $t\le t_2$ for some fixed $p<t_2<1$ follows as in §7. The tail $t\ge t_3$ follows from (9) for every fixed $t_3>T$, since $q\to p$. A neighborhood of $T$ remains.

## The pole near zero

For small fixed $0<c<1/2$ and real $|u|\le c\varepsilon$ take
$$
 H(w)=W(w)e^{m(D(1-w)+\varepsilon\psi(w))} f(Z(1-w))
     =W(w)e^{mD_\varepsilon(w)}G(Z(w))
        - W(w)e^{m(D(1-w)+\varepsilon\psi(w))}.
$$
Then $H(u)=W(u)e^{mD_\varepsilon(u)}R(1/Z(u))$. Apply Cauchy's formula as in §6 on the strip $-\varepsilon\le\Re w\le1$ with integrand $H(w)/(w-u)$. The horizontal contributions vanish as there by the Gaussian window and the bounded tilt. The bounds above, with a fixed factor depending only on $\varepsilon,c$, handle the left contour, the subtracted term on the right, and $x>x_*$ on the right. For each low energy $x$ on the right contour shift the individual integral of $W(w)e^{mF_x(w)}/(w-u)$ to $\Re w=s(x)-1/m$ if $s(x)<u$, and to $\Re w=s(x)+1/m$ otherwise. Both lines are in the analytic enlargement for large $m$. The denominator has modulus at least $1/m$. The global vertical maximum at the saddle from §15 and bounded horizontal derivative of the phase on the enlarged strip give an absolute estimate $O(m)e^{mF_x(s(x))}$ for the shifted integral. The original integrals are absolutely convergent by the same bounds as in (64), and the shifts are measurable in $x$. Integrating gives
$$
 H(u)= W(u)\!\int_{s(x)<u,\ 0\le x\le x_*}\!e^{mF_x(u)}d\nu(x)+O_\varepsilon(m)e^{-mA}.
$$

On the residue range $0\le x\le P_\varepsilon(u)=O(\varepsilon)$, one has
$-\varepsilon+O(\varepsilon^2)\le s(x)<u$ and $F_x''=1+O(\varepsilon)$ on the intervening segment. Taylor expansion at $s(x)$ gives, uniformly,
$$
 F_x(u)-F_x(s(x))\le (1/2+O(\varepsilon))(1+c+O(\varepsilon))^2\varepsilon^2.
$$
Also $D_\varepsilon(u)=u^2/2+\varepsilon u+O(\varepsilon^3)\ge-(c+O(\varepsilon))\varepsilon^2$. Choose $c$ small enough that $(1+c)^2/2+c<1/2+\tau/2$, then fix $\varepsilon$ sufficiently small. Dividing by $W(u)e^{mD_\varepsilon(u)}$ now yields $R(1/Z(u))\le e^{-m\tau\varepsilon^2/4}$ for large $m$, since $W$ is positive and bounded below on this real interval. Finally $Z'(0)=p>0$, so $1/Z(u)$ covers a fixed open neighborhood of $T$. Combine with the preceding compact and tail estimates. This contradicts $\sup_{t>0} R(t)=1$.

## Real operator consequence

There is a fixed $p'<p$ such that for every sufficiently large dimension $2m$ and every finite $r$-separated family, $q=\pi r^2/m$,
$$
 \sum_{i\ne j}u_i u_j e^{-\pi t\|X_i-X_j\|^2}
 \le (p'/(qt))^m\sum_i u_i^2 \qquad(t>0)
$$
for all real $u$. Indeed pass to absolute values, normalize the weights, and apply the exclusion to the rescaled crossing pair of Tanaka Proposition 3.2. The singleton and one-nonzero-weight cases are immediate. For periodic packings one can now take increasing finite boxes and $t\downarrow0$ as in the lead argument.
