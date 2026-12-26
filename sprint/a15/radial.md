# A finite spherical-code estimate for the packet argument

In dimension $N=n+1=2m+1$ with $m\ge10^{24}$, a spherical code with inner products at most $c\in[0,.93]$ has size bounded by
$$
 \exp\big(m(2H(u)+10^{-7})\big),
 \qquad u=\tfrac12\left(1/\sqrt{1-c^2}-1\right),\qquad
 H(t)=(1+t)\log(1+t)-t\log t.
$$
Here $H(0)=0$. This gives an explicit uniform remainder in the hemisphere-lift step of [the packet proof](../a04/packets.md).

Take $a=10^{-9}$ and $k=\lceil N(u+a)\rceil$. Then $2\le k<N$ since $u<.87$. Let $s$ be the largest root of the Jacobi polynomial with parameters $((N-1)/2,(N-3)/2)$ and degree $k$. By the [Sturm estimate](../../notes/jacobi-local.md#explicit-sturm-estimate-and-rate), with $\lambda=k(k+N-1)$,
$$
 0<\xi-s<\left(\frac{27\pi^2}{A_0\xi+B_0}\right)^{1/3},
 \quad A_0=4\lambda+N^2-2N,\quad B_0=2N-4,
$$
where $\xi\in(0,1)$ is the positive zero of $Q(t)=4\lambda+2N-1-B_0t-A_0 t^2$. We have
$$
 Q(c)\ge 4N^2 a(1-c^2)-4N>\tfrac12 a N^2
$$
by $4u(1+u)(1-c^2)=c^2$ and $\lambda\ge N^2(u(1+u)+a)-N$. Since $|Q'|\le20N^2$ on $[0,1]$, it follows that $\xi-c>a/50$. Now
$$
 \frac{27\pi^2}{A_0\xi+B_0}\le\frac{27000}{N^2a}< (a/50)^3.
$$
Consequently $s>c$. By the [spherical polynomial argument](../../weighted/README.md#1-spherical-polynomial-and-averaging-inequality), summing $F(t)=(t-s)p(t)^2$ gives a size bound
$$
 M_{N,k}=\binom{N+k-1}{k}+\binom{N+k-2}{k-1}\le 2\exp(N H(k/N)).
$$
The positivity proof works for all $s\in(0,1)$ and the last bound follows from the binomial theorem applied at cell probability $k/(N+k)$. Since $H$ is increasing and concave, $H(k/N)\le H(u)+H(2a)$ and $H(2a)<4.3\cdot10^{-8}$. This proves the claimed finite bound.

In [the packet proof](../a04/packets.md) at $q\ge.6366$, $0<L\le4$, the lifted code has $c=\max(0,1-.3183/L)\le.93$. Its two finite radial meshes, checked by [the packet script](../a04/check.py), each have at most $40000$ cells. Thus the first Gaussian sum in (1) there is at most
$$
 1+40000\exp[-m(.01\cdot .15-10^{-7})]\le 2
$$
and the second at most
$$
 M(40000+2)\exp[-m(.0938-10^{-7})]\le M e^{-.0936m}.
$$
This makes the packet estimate at $D\ge3.96$ effective for $m\ge10^{24}$.
