# Local Jacobi estimates at the largest zero

Let $n\ge4$, $k\ge1$, and $K=P_k^{((n-1)/2,(n-3)/2)}$. Write $s$ for its largest zero and $p(t)=K(t)/(t-s)$. On a neighborhood of $s$ define

$$\psi(t)=\frac{p(t)^2(1-t^2)^{(n-3)/2}}{p(s)^2(1-s^2)^{(n-3)/2}}.$$

All the Jacobi roots are simple and lie in $(-1,1)$. Put $A=1-s^2$, $T=1+ns$, $\lambda=k(k+n-1)$ and, writing $r$ for the other roots, set $S_j=\sum_{r\ne s}(s-r)^{-j}$ for $j\ge1$.

## Exact derivative and moment identities

The Jacobi equation in these parameters is

$$(1-t^2)K''-(1+nt)K'+\lambda K=0.$$

At $s$, use $K'(s)=p(s)$ and $K''(s)=2p'(s)$. Differentiating the equation once and using $K'''(s)=3p''(s)$ gives

$$2A p'(s)=T p(s),\qquad
3A p''(s)=2(1+(n+2)s)p'(s)-(\lambda-n)p(s).$$

Thus the first two inverse-gap moments are

$$S_1=\frac{T}{2A},\qquad
S_2=\frac{4(\lambda-n)A-(1+ns)(1+(n+8)s)}{12A^2}.$$

Here $S_2=S_1^2-p''(s)/p(s)$ follows from the factorization of $p$. In particular $S_2\ge0$, with no numerical estimates needed. Since $\psi(s)=1$, we obtain

$$
\begin{aligned}
(\log\psi)'(s)&=\frac{1+3s}{A},\\
(\log\psi)''(s)&=-2S_2-\frac{(n-3)(1+s^2)}{A^2},\\
\psi''(s)&=-2S_2+\frac{4-n+6s+(12-n)s^2}{A^2}.
\end{aligned}
$$

Differentiating the Jacobi equation twice gives another finite identity if needed for a cubic error bound:

$$\frac{p'''(s)}{p(s)}=\frac{3(1+(n+4)s)(S_1^2-S_2)-2(\lambda-2n-2)S_1}{4A},
\qquad 2S_3=\frac{p'''(s)}{p(s)}-S_1^3+3S_1S_2.$$

## A finite bound on the local shape

Suppose $h$ is real with $|s|+|h|\le b<1$, and set $\eta=|h|\sqrt{S_2}$. If $\eta<1$, no other root occurs between $s$ and $s+h$. Then

$$
\begin{aligned}
\frac{1+3s}{A}h-h^2\left(\frac{S_2}{1-\eta}+\frac{(n-3)(1+b^2)}{2(1-b^2)^2}\right)
&\le\log\psi(s+h)\\
&\le\frac{1+3s}{A}h.
\end{aligned}
$$

Indeed, the logarithm of the polynomial factor is $2\sum_{r\ne s}\log(1+h/(s-r))$. For each term the argument increment has magnitude at most $\eta$, and $\log(1+x)-x$ lies between $-x^2/[2(1-\eta)]$ and zero. The remaining logarithm, $(n-3)\log(1-t^2)/2$, is concave with second derivative $-(n-3)(1+t^2)/(1-t^2)^2$. The linear terms combine to the displayed logarithmic derivative. If $h\ge0$, replace $S_2/(1-\eta)$ by $S_2$ without any restriction on $\eta$, since $\log(1+x)\ge x-x^2/2$ for all $x\ge0$.

If a second-order enclosure is preferable, under the same $\eta<1$ condition one has

$$\left|\log\psi(s+h)-\frac{1+3s}{A}h+\left(S_2+\frac{(n-3)(1+s^2)}{2A^2}\right)h^2\right|
\le |h|^3\left(\frac{2S_3}{3(1-\eta)}+\frac{(n-3)b(3+b^2)}{3(1-b^2)^3}\right).$$

The first term is the logarithm power-series remainder. The second follows from the bound on the weight's third derivative. One can use $S_3\le S_2^{3/2}$ in place of its exact value. For a finite certificate, if $s$ is enclosed in an interval, the displayed rational identities can first be bounded on that interval using exact arithmetic. Only the exponential step from $\log\psi$ to $\psi$ then requires a further enclosure.

## Elementary asymptotic argument by the Riccati equation

Suppose $k/n\to\gamma>0$ and $s\to\sigma<1/2$. For fixed $t\in(\sigma,1)$, set $L=K'(t)/K(t)=\sum_r(t-r)^{-1}$, now summing over all the roots. The differential equation gives

$$(1-t^2)L^2-(1+nt)L+\lambda=(1-t^2)\sum_r(t-r)^{-2}.$$

Completing the square on the left shows

$$4\lambda(1-t^2)-(1+nt)^2\le4(1-t^2)^2\frac{k}{(t-s)^2}.$$

After division by $n^2$, the right side tends to zero. This proves $t^2\ge 4\gamma(1+\gamma)(1-t^2)$ for every such $t$. In particular $\sigma$ is positive, since otherwise one could choose a sufficiently small positive $t$. Letting $t$ decrease to $\sigma$, and applying $S_2\ge0$ from the exact identity for the reverse inequality, gives

$$\sigma^2=\frac{4\gamma(1+\gamma)}{1+4\gamma(1+\gamma)},\qquad S_2/n^2\longrightarrow 0.$$

For fixed $M$, $|h|\le M/n$ now yields $\eta=o(1)$ and $h^2S_2=o(1)$ uniformly, while the logarithmic linear term and the weight's quadratic term are $O(1/n)$. Thus $\psi(s+h)\to1$ uniformly on this scale. The argument in fact needs only $\sigma<1$.

## Explicit Sturm estimate and rate

For $k\ge2$ the largest zero is positive. For example, the monic degree-two polynomial with the same Jacobi parameters is $t^2+2t/(n+2)-1/(n+2)$, whose largest zero is positive, and the zeros of consecutive degrees interlace. To bound $S_2$ in terms of $n,k$ alone, eliminate the first-derivative term from the differential equation by multiplying $K$ by the positive function $\exp(\frac12\int -(1+nt)/(1-t^2)\,dt)$ on $(-1,1)$. The resulting function $u$ satisfies

$$u''+\frac{N(t)}{4(1-t^2)^2}u=0,\qquad
N(t)=C-B_0t-A_0t^2,$$

where

$$C=4\lambda+2n-1,\qquad B_0=2n-4,\qquad A_0=4\lambda+n^2-2n.$$

Let $\xi$ be the positive root of $N$. It lies below one since $N(1)=-(n-3)(n+1)<0$. Also $s<\xi$, because the exact moment identity gives

$$N(s)=12A^2 S_2+6nA+12sT>0.$$

Set $q=\xi-s$ and $D_0=A_0(\xi+s)+B_0$. On $[s,s+2q/3]$ we have $N(t)=(\xi-t)(A_0(\xi+t)+B_0)\ge q D_0/3$ and $(1-t^2)^2\le A^2$. The coefficient of $u$ is therefore at least $\mu^2=qD_0/(12A^2)$. A solution vanishing at $s$ and positive through the rest of that interval cannot have interval length at least $\pi/\mu$. To check this, integrate the Wronskian against $\sin(\mu(t-s))$ from $s$ to $s+\pi/\mu$. The integrated differential equation gives a nonpositive value, while the boundary term at the right endpoint is $\mu u(s+\pi/\mu)>0$. As $s$ is the largest root, choose the sign of $u$ to be positive on its right. We obtain the finite inequalities

$$
q^3<\frac{27\pi^2 A^2}{D_0},\qquad
S_2\le\frac{qD_0}{12A^2}
<\frac{(27\pi^2)^{1/3}(2A_0\xi+B_0)^{2/3}}{12(1-\xi^2)^{4/3}}.
$$

In particular, $q<(27\pi^2/(A_0\xi+B_0))^{1/3}$. Thus $\xi$ gives an explicit upper bracket for $s$, with a lower bracket obtained by subtracting this radius. For $k/n$ tending to a positive constant, $\xi$ tends to the positive value of $\sigma$ above and $A_0=\Theta(n^2)$. It follows that $S_2=O(n^{4/3})$, all other roots are at distance at least $1/\sqrt{S_2}$ from $s$, and the local estimate strengthens to $\psi(s+h)=1+O_M(n^{-2/3})$ uniformly for $|h|\le M/n$.
