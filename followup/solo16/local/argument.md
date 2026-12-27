# Propagating even distances

Use the [modular kernel and localization](../modular.pdf), minimum distance two, $k=f/f(0)$ and $h=k*\mu-1$ with $\mu$ the counting measure of the centers. The auxiliary functions in this note are fixed, independent of any packing.

**Claim.** There is $\epsilon>0$ such that if every pair at distance at most 32 has squared distance within $\epsilon$ of $2\mathbb Z$, the packing has upper density at most $\pi^8/(8!\,16)$. The sharp periodic equality cases and stability assertion are as in the modular paper. The case of exact even squared distances to radius 32 uses only the Fourier kernel, elementary geometry and the equality analysis there. The extension to positive tolerance uses the local volume identity as well.

## Kernel estimates

Use the formula $k(\sqrt s)=-(4/\pi)\sin(\pi s/2)\int K(t)e^{-\pi s t}dt$ for $s>2$, integrating over $0<t<\infty$.

For $t\le1/4$ use the real $U,V$ in the proof of Theorem 3 of the modular paper, evaluated at $-1/2+i/(4t)$, with $p=e^{-\pi/(4t)}\le .044$. Then $V\le8p$ by the series for $\theta_2^4$ and $U>.95$ by bounding the absolute real and imaginary parts of $\theta_4$ by $1+2p^4/(1-p^4)$ and $2p/(1-p^8)$, with the real part at least one. Thus $V-U\arctan(V/U)\le V^3/(3U^2)$ gives $K(t)\le220t^6p$.

For $t\ge1/4$ instead take $b=U+iV$ and $c=U-iV$ at $1/2+it$, with $a=2iV$. Then $p=e^{-\pi t}<.456$, and $V\ge8p(1-p^2-p^6/(1-p^6))^4>2.9p$. The logarithm of $c/b$ is $-2i\alpha$ with $\alpha=\arg b\in(0,\pi)$. Substitution gives $K(t)=(U(\pi-\alpha)+V)/(V^2|b|^2)\le(\pi+1)/V^3\le .2e^{3\pi t}$.

Consequently $|k(r)|\le C r^{-15/2}e^{-\pi r}$ for $r\ge T$, using $C=24,14,9,4$ at $T=5.6,6,8,32$ respectively. For the first integral extend to all positive $t$ and replace $t^6$ by the mean of $\sqrt{2r}\,t^{13/2}$ and $t^{11/2}/\sqrt{2r}$. The integrals of $t^{n-1/2}e^{-\pi/(4t)-\pi r^2 t}$ equal
\[
 \frac{e^{-\pi r}}{r(2r)^n}\sum_{j=0}^n\frac{(n+j)!}{j!(n-j)!(2\pi r)^j}.
\]
Differentiate the Gaussian identity at $n=0$, or integrate by parts. The second integral uses $.2e^{-\pi(r^2-3)/4}/(\pi(r^2-3))$. After dividing by $r^{-15/2}e^{-\pi r}$ both bounds decrease for $r\ge5$.

Any ball of radius $t$ contains at most $M(t)=18(1+t^2/2)^8$ points of a packing. Indeed sum the translates of $(1-|x|^2/2)_+$ centered at packing points. The sum is at most one by the variance identity and separation. For centers in the ball at least half the mass of each translate is within radius $\sqrt{t^2+2}$ by using the inward half-ball. Integrate and use the exact mass $2^8\operatorname{vol}(B_1)/9$.

Put $\kappa(r)=Cr^{-15/2}e^{-\pi r}$. By layer integration $\sum_{|p-z|\ge T}|k(p-z)|\le\int_T^\infty (-\kappa'(r))M(r)dr$. The bounds for $T=5.6,6,8$ are $.41,.11,.001$. At $T=32$ we even have
\[
 \int_{32}^\infty (-\kappa'(r)) M(r) M(r+29) dr < .00015 .
\]
Bound each count ratio by $(r/T)^{16}$ and the remaining positive power by its exponential upper bound at $T$. The comparisons are checked by [fractions](bounds.py) and [ball arithmetic](cross.py).

## Shortening a pair

First assume all squared distances even up to distance strictly below 32. For any center $y$ with a non-even squared distance to another center take a nearest such center $x$. Put $d=|y-x|\ge32$ and $u=(y-x)/d$. There must be a point with $h<-.030$ within $22.4$ of $x$.

Suppose otherwise. Put $b=5.6$. The ball of radius $b$ centered at $x+bu$ contains a center $z$ in its interior, by the first tail estimate. Write $v=z-x$. Then $|v|<2b$, $u\cdot v>|v|^2/(2b)$, so $z$ and $w=x+2v$ are strictly closer to $y$ than $x$. If $w$ is occupied we have a contradiction by the second difference of squared norm, since $|v|^2$ is even.

All centers within eight of $w$ have even squared distance from it. Indeed their distances to $x,z$ are below 32, so use the same second difference. The last short tail estimate and $k(0)=1,k(\sqrt2)=1/32,k(\sqrt{2j})=0$ for $j\ge2$ require at least 32 occupied neighbors of $w$ at squared distance two. The rank estimate for vectors with nonpositive mutual inner products forces exactly sixteen antipodal pairs forming a frame. Choose a vector $a$ of this frame with $u\cdot a\ge1/\sqrt8$.

For $m=1,3$ set $t=x+ma$. Every center within eight of $t$ has even squared distance to $t$. Indeed $t$ is an integral affine combination of $x,z,w+a$, with their mutual squared distances even. Each of the three is within $4b$ of $t$. For $w+a$ this uses $|2v|<4b$ and $|2v-2a|\le2|v-bu|+2|bu-a|<4b$. Thus the rest follows from $4b+8<32$. Apply the same frame argument first at $x+a$, then at $x+3a$. At the first point $x$ is one of the neighbors and forces its opposite $x+2a$ to be occupied. At the second point this forces $x+4a$ to be occupied. Both new centers are closer to $y$ than $x$, since $d/\sqrt8>4$ and $|a|^2=2$. This gives the same contradiction using the second difference.

## Global estimate

On a period torus take a maximal six-separated set $Z$ where $h\le-.025$, and use periodic lifts. For fixed $y$ any non-even partner within $r$ forces a point of $Z$ within $r+29$ by the previous argument. Thus the number of ordered non-even pairs at distance at most $r$ per period is at most $|Z|M(r+29)M(r)$. The sum of all positive off-diagonal terms is at most $.00015|Z|$. On the other hand $u=r_0*(\mu-dx/16)$ with $r_0*r_0=k$ satisfies $\int u^2\ge .025^2 |Z|/1.11$ by Bessel's inequality applied to translates of $r_0$. Their Gram matrix has absolute row sums at most $1.11$ by the tail estimate at six. The identity
\[
 \operatorname{vol}(\text{torus})-16\#Y=256\left(\int u^2-\sum_{p\ne q} k(p-q)\right)
\]
proves the exact version, with strict surplus if $Z$ is nonempty. The sum is per period. At equality the shortening argument forces global evenness.

## Tolerance

Use the localization proof of the modular paper with fixed range 32 and tolerance tending to zero. The compactness argument for a gain at each bad point still works, because $u=0$ would give $h=0$ and hence global evenness by shortening. The separated test points of $Z$ must lie within a fixed neighborhood of the bad set by continuity and compactness (choose the bad threshold small). For the smooth cutoff $w$ of the paper take $w=\omega^2$ with $\omega=1$ there. Bessel applied to $\omega u$ now gives $\int w u^2\ge(.025-O(1/H))^2|Z|/1.11$ since $r_0$ is Schwartz and $u$ uniformly bounded. Use half this energy.

For any fixed distance limit $R$ and any $\eta>0$, all sufficiently close approximations have the following property. Any positive contribution greater than $\eta$ at distance $d\le R$ must have $d\ge32$ (when 32 is included in the hypothesis), and one of the test points within $d+29$ of the first endpoint. Otherwise pass to a local limit with a non-even pair. The limit has even squared distances strictly below 32, so the strict test $h<-.030$ there persists in the approximations, yielding the desired test point by maximality. Thus the same pair integral bounds this part by $.00015|Z|$. The remaining positive terms are uniformly small per center as $R$ grows and $\eta$ shrinks, by Schwartz decay and separation. First choose $H$ large and fixed, then $R$ large and $\eta$ small, then the tolerance small. Only $O(H^{16} B)$ centers receive nonzero weight. This gives the needed error $o(1)H^{16}B$ with $B$ the bad point count. The other half of the energy gives the gain at bad points just as before.
