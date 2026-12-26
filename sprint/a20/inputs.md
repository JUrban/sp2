# Check of the two Peng–Wu inputs

The audit takes Propositions 1 and 2 of Peng–Wu as given. Here is an additional derivation along the lines of their §§3–7, using the unperturbed estimates in the audited files. Neither packet cancellation nor the strict gap estimate enters this verification.

Take any sequence of normalized positive crossing pairs with $m\to\infty$ as in §§1–2 of [Peng–Wu, *Sphere packing and a strict asymptotic bound for the Hermite constant*](https://zenodo.org/records/25408059). Thus $f,G$ are Laplace transforms with kernel $e^{-mzx}$ of nonnegative Borel measures $\mu,\nu$ on $[0,\infty)$, finite transforms at all positive real arguments, $\mu$ supported on $[q,\infty)$ with $q>0$, $G(z)=z^{-m}(1+f(1/z))$ and $\sup_{t>0}t^mf(t)=1$. All transforms are holomorphic in the right half-plane by domination at smaller positive real arguments. Writing $R(t)=t^mf(t)$ we have $f(t)\le t^{-m}$, $G(t)\le 1+t^{-m}$, and $R(t)\le e^{-mI_+(qt)}$ by extracting decay past $1/q$. Bounds written $e^{o(m)}$ mean upper exponential rate at most zero.

Use $Z,D,P,W,B,s_x,A$ as in the main proof. Put $\Phi_x=D-xZ$. The unperturbed part of [the descent argument](../a12/descent.md) gives
$$
 \Re\Phi_x(s_x+iy)\le \Phi_x(s_x)=-B(x)\qquad(0\le x\le p).
$$
This includes $x=p$ by continuity. For fixed $b<p$, $0<b$, on $[0,b]$ the real drop is at least $(1-s_b)\min(y^2,1)/2000$ and $\Phi_x''(s_x)\ge(1-s_b)/1000$. On all contour shifts below $W$ absorbs polynomial growth for each fixed $m$, using the derivative bounds for the phases and the lower bounds for $\Re Z$ on the crossing strip.

## Proposition 2

With all lines oriented upward write
$$
 K(y)=\frac{1}{2\pi i}\int_{\Re w=1} W(w)e^{m\Phi_y(w)}\,dw .
$$
For each fixed $b$ as above, $K(y)\ge c_b m^{-1/2}e^{-mB(y)}$ for all $0\le y\le b$ eventually. Indeed, shift to $s_y$ and scale the imaginary part by $\sqrt m$. After extracting the exponential and $m^{-1/2}$ the limit is $W(s_y)/\sqrt{2\pi\Phi_y''(s_y)}$, uniformly bounded below by a positive constant. Bounded third derivatives give uniform convergence on compact rescaled intervals, the drop controls the tails and conjugation gives reality.

Fix $C\ge1$. Integrate
$$
 e^{mD(w)}G(Z(w)/C)
 =C^m e^{mD(1-w)}(1+f(CZ(1-w)))
$$
against $W(w)\,dw/(2\pi i)$ on $\Re w=1$. The left integral is $\int K(x/C)\,d\nu(x)$ by $A^m G(A/C)\le A^m+C^m$. Keep the constant term on this line at cost $O(C^m)$. Move the $f$ term to $\Re w=0$ where the absolute integrand without $W$ is bounded by $C^m A^m(CA)^{-m}=1$. Thus
$$
 \left|\int K(x/C)\,d\nu(x)\right|\le O(C^m).
$$
Write $L(u)=\int_{[u,1]}(ex)^{-m}\,d\nu(x)$ for $p\le u\le1$. On $u<x\le1$ the absolute right-line integrand for $K(x/C)$ without $W$ is bounded by $C^m(ex)^{-m}$. For $x>1$ its integral against $\nu$ is at most $2C^m$, since for $a=A/C$ one has
$$
 a^m\int_{[1,\infty)} e^{-m a x}\,d\nu(x)\le 2.
$$
For $a\le1$ use $a^m G(a)$, and for $a>1$ use $(ae^{1-a})^m G(1)$. Consequently, whenever $u/C<p$, the positive lower bound with $b=u/C$ gives
$$
 \int_{[0,u]}e^{-m(\log C+B(x/C))}\,d\nu(x)
 \le O_{u,C}(\sqrt m)\,(1+L(u)).
 \tag{A}
$$

Take a fixed integer $N$ large enough that $h=(1-p)/N$ has $p-2h>1/2$. For $u=1,1-h,\ldots,p+h$ use $C=(u+h)/p$ in (A). On $[u-h,u]$ we have $0<p-x/C\le2h$. By $B(y)-1-\log y\le3(p-y)^{3/2}$ there for $y=x/C$,
$$
 1+L(u-h)\le (1+O_h(\sqrt m)e^{9mh^{3/2}})(1+L(u)).
$$
The starting value $L(1)\le G(1)\le2$ and the fixed finite number of steps give upper rate at most $9(1-p)\sqrt h$ for $1+L(p)$. Send $N$ to infinity after taking this upper rate. Finally apply (A) at $u=p$ with each fixed $C>1$. Since $B$ is increasing, the upper rate of $\int_{[0,p]}e^{-mB(x)}\,d\nu(x)$ is at most $\log C$. Sending $C$ down to 1 proves Proposition 2.

## Proposition 1

Take $u$ in any fixed compact interval inside $(0,1)$. Apply Cauchy's formula between $\Re w=0$ and $\Re w=1$ to
$$
 W(w)e^{mD(1-w)}f(Z(1-w))
 = W(w)e^{mD(w)}G(Z(w))-W(w)e^{mD(1-w)} .
$$
On the left boundary the first expression costs $O(1)$ after division by $w-u$ and integration. On the right boundary both the subtracted term and the part of the transform with $x>p$ cost at most $e^{o(m)}$ by the preceding estimates. For $x\le p$ shift the individual integral of $W(w)e^{m\Phi_x(w)}/(w-u)$ to $s_x-1/m$ if $s_x<u$ and to $s_x+1/m$ otherwise. This includes $x=p$ where the new line is to the right of 1. Only the entire window, analytic phase and pole are involved. A uniform horizontal derivative bound and the vertical maximum give $O(m)e^{-mB(x)}$ on the shifted integral. No lower curvature bound at $x=p$ is needed. The shifted integrals depend measurably on $x$ and Proposition 2 controls their total absolute cost by $e^{o(m)}$. The residues occur exactly for $x<P(u)$. Dividing by $W(u)e^{mD(u)}$ yields, uniformly on the compact interval,
$$
 R(1/Z(u))=\int_{[0,P(u))} e^{-mxZ(u)}\,d\nu(x)+O\big(e^{-mD(u)+o(m)}\big).
$$

If $q\ge p+\gamma$ along a subsequence for some fixed $\gamma>0$, choose $0<a<3/4$ with $Z(a)<p+\gamma$. At $u=a$ the left side is exponentially small by the support bound. Since $D(a)>0$, the integral is exponentially small too. For $a\le u\le3/4$ the same low part only decreases. On $P(a)\le x<P(u)$,
$$
 -xZ(u)\le -xZ(s_x)=-B(x)-D(s_x)\le -B(x)-D(a).
$$
Proposition 2 controls that part, giving uniform exponential smallness throughout the interval. For $t\ge1/Z(a)$ use the same support bound. For $t\le1/Z(3/4)=t_2<1$ use $R(t)\le G(1/t_2)=t_2^m+R(t_2)$. This contradicts the normalized supremum and proves Proposition 1.
