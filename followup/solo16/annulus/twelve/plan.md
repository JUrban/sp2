# Towards the squared cutoff 12

These are research notes. Unit balls throughout. The only permitted positive squared distances below 12 are 4,6,8,10. See [the two-shell bound](../six/six.pdf) and [reflection at squared cutoff 16](../annulus.pdf). The goal is number density 1/16. This would still leave unrestricted sphere packing open.

## A sharper cost

Use $n,m,\delta,C,B,Z,A,\ell,\kappa$ from the two-shell bound. Write $L=m-61440-\kappa(C-B)-\ell(Z-A)$. At each center let $U$ count the unpaired contacts. I get
\[
  U\le 19\delta,\qquad
  L\le 24.65\delta,\qquad
  L\le 3.03\text{ if }\delta=1 .
\]
In fact $U=1$ whenever $\delta=1$.

The contact identity gives
\[
 \mathcal D+\mu U\le n\delta+\sum_{\rm ordered}R(-3-t)
\]
where the sum is over products $-3-t$ with $0<t<1$, $\mathcal D=\sum_{j=1}^7 b_j\|S_j\|^2$ and $\mu=R(-4)>452$. Products in $(-3,-2)$ omitted here are unfavorable. In each row the sum of $t$ is at most $\sqrt{8k(k+1)}-3k$ when there are $k$ terms.

* If $\delta=1$, the negative product bound of the paper gives $t\le7/40$. Then $R(-3-t)\le\mu t/4$, so $\mathcal D+339U\le4319$ and $U\le12$. For $v$ in $[-127/40,-2]\cup\{-1,0,1,2\}$,
\[
   P_5(v/4)-.38P_3(v/4)\ge-.034.
\]
Only unpaired contacts contribute to odd moments. Thus $\|S_5\|^2\ge(.62-.034(U-1))U$ by positive semidefiniteness in degree three. Since $b_5>1324$, this excludes $5\le U\le12$. As in the paper the unpaired graph has no triangle, so when $U=3$ we could complete two of the steps by their opposites and the third would violate the moment bound for $Q$. This leaves $U=1$ and the paper gives $L\le136103/45000$.

* If $\delta<230$ then $t\le.58$. Repeat the proof for $u,v$ with product less than $-3.58$, $h=u+v$, $r=|h|^2$ in $(0,.84)$. For $w\ne u,v$ any positive $h\cdot w$ is 1 or 2. At $r<1/4$ use $J(z)=z(z+2)(z+1)^2$ for $z=h\cdot w/\sqrt r$. The sum is at most $2J(1/4)$. On $[1/4,.84]$ use $J(z)=F(\sqrt r\,z)$ for $F(x)=x(x-1)(x-2)(x+1.84)(x+.75)^2$, with upper bound $2F(r/2)$ since $1.84>2\sqrt{.84}$. In both ranges the harmonic lower bound exceeds the upper bound even at $n=4090,\delta=230$ (divide the comparison by $n$). Thus $R(-3-t)\le .525\mu t$ and the row total of $t$ is at most $.93$ even for $k=1$. Hence $U\le19\delta$. This follows from $U\le n$ if $\delta\ge230$.

* For $2\le\delta<230$ take
\[
 R_6(v)=\tfrac34(v+3)v(v^2-1)(v^2-4),\qquad \beta=.00275 .
\]
Here the coefficient in degree zero is one and $R_6(4)+R_6(-4)=4320$. In the two-shell polynomial bound replace $f$ by $f_* = f-\beta R_6$. The blocks in degrees 1 through 6 remain positive definite. The degree zero bound changes by the exact subtraction $\beta n^2$ in the lower bound. The upper bound changes by subtracting $\beta\cdot4320 n$ since $p_*=f_*(-4)>0$, $f_*\le0$ on $[-3,-2]$ and $f_*(-3-t)\le p_*t$ on $[0,.58]$, and the nonnegative and $-1$ values of interest are unchanged. Both the original and modified bounds here discard the extra unpaired penalty. In the notation of the paper this gives
\[
 L/\delta\le q+s_0/\delta-\beta(4320-\delta)
\]
whose maximum on $[2,230]$ is at an endpoint by convexity. At $\delta\ge230$ simply use $q+s_0/\delta$ from the paper.

## The next Fourier pair

In the notation of Section 2 of the reflection proof, $F_1$ is the old pair normalized at length two. Try $F_2$ with
\[
 u=ab/c^2,\quad P=u^2+2u/9+1/126,\quad R=u/6+11/540,
 \qquad\Phi_*=P\Phi,\quad \psi_*=P\psi-R/(abc).
\]
The predicted physical normalization is $4194304/\pi$ with
\[
 F_2(0)=243200/21,\quad F_2(\sqrt2)=17540/21,\quad
 F_2(2)=368/9,\quad F_2(\sqrt6)=1,\quad G_2(0)/16=5242880/21.
\]
This gives exact balance using the first two shell counts. On $s>6$ squared radius the sign factor is $-\sin(\pi s/2)$, opposite to $F_1$. Try $F=F_2+.71 F_1$. Then numerically $F(\sqrt s)\le .43 H(\sqrt s)$ on $s\ge16$, and the large *negative* part on $12<s<14$ can compensate the large positive part on $14<s<16$. Need rigorous envelopes.

## Reflection with variable angular polynomial

For $s\ge16$ use the old transfer with $\lambda$ very close to one and weights $c H W$, $c$ slightly above $.43/.979$. Count each previous exceptional pair at the intermediate point if the new pair there is exceptional. Only count the second image when the intermediate squared distance is even. When it drops into $(12,16)$ there will be incoming charges, computed from the old $W$ and $H$. There are no incoming charges in the other direction in this scheme.

For $12<s<16$ use a polynomial $P_s(z)$ of degree seven in the contact projection $z$. Its spherical mean should exceed $F(\sqrt s)/H(\sqrt s)$ by a small positive margin to pay for angular errors. It must lie below minus the incoming weight divided by $H$ up to $z=(s-8)/(2\sqrt s)$, i.e. for steps with intermediate squared distance at least 12. The remaining possible projections are isolated. At intermediate squared distance $j=4,6,8,10$ the projection is $z=(s+4-j)/(2\sqrt s)$. Charge $H P_s(z)$ plus incoming terms at that step to the intermediate center. There the reversed step determines the initial center.

* For $j\le8$ the reversed step is unpaired. At $j=10$ any nonintegral product forces $\delta>0$ at the intermediate center by [the local theorem](../ten/ten.pdf). For a paired step the two endpoint squared distances are $s,28-s$, so **add the two signed charges** before taking an upper bound. The numerical search suggests a cost around 8 per deficient center after using an upper bound around 6.1 million on the number of partners at $j=10$ and dividing by 4320. For unpaired steps separate bounds at each of the four distances suffice.
* For angular errors use the comparison on auxiliary spheres as in [the cutoff 14 argument](../short/short.pdf) with angular cosine at least $\sqrt{5/6}$. Cauchy--Schwarz in the seven moments gives a squared error bound, to combine with the positive margin by Young's inequality. Optimize the margins as a function of $s$.
* Prove all arithmetic by rational or interval computations. The low interval has to cover both its endpoints in the limit. The older restriction below 14 was necessary to avoid a reflection loop at 14. The signed charge and the intermediate-center test are meant to resolve it. The ultimate aim is to retain a strict margin for compactness and positive tolerance.
