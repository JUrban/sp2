# A shorter arc estimate for the complex Gaussian sum

We use the wave packets and half-strip interpolation of [Tanaka, §§2–3](https://hexagonmath.org/pdf/2612.05232v1). A positive-definite comparison for two reflected copies saves a factor two in the threshold on the auxiliary Gaussian parameter. We also change the interpolation constants. The following explicit version is intended for use in the tilted contour argument.

Write $n=2m$, allowing half-integral $m$, $p=2/\pi$, $T=\pi/2$. For a periodic packing with minimum separation $r$, let $f(z)$ denote the per-center sum of $\exp(-\pi z\|v\|^2)$ over nonzero displacements, averaged over one period. Write $q=\pi r^2/m$ and normalize by scaling so that $\sup_{t>0}t^m f(t)=1$. This normalization is justified in the main proof. Set
$$
 Z(w)=\frac{w}{1-w}\cot(Tw),\qquad
 Z(1+iY)=\tanh(TY)(1/Y+i).
$$

**Claim.** For all sufficiently large $n$, if $q\ge p-10^{-40}$ then
$$
 (\Re z)^m |f(z)|\le e^{-10^{-36}m}
 \quad\text{for}\quad
 |z-Z(1+iY)|\le10^{-30},\qquad 10.5\le |Y|\le13 .
$$

## The two-copy inequality

Fix a nonempty finite subset $X$ of $N$ centers. Put $K_z(v)=\exp(-\pi z\|v\|^2)$ and $S(z)=\sum_{ij}K_z(X_i-X_j)$. Let $M$ be the least number at least one such that for every $c>0$ and all nonnegative real weights,
$$
 \sum_{ij}u_i u_j K_c(X_i-X_j)\le M(1+c^{-m})\|u\|_2^2.
$$
It is at most $N$. For any two isometric copies $U,V$ of this same set,
$$
 \sum_{kl}u_k v_l K_c(U_k-V_l)\le M(1+c^{-m})\|u\|_2\|v\|_2.
$$
Indeed, the Gaussian is positive definite, so apply Cauchy–Schwarz in the positive semidefinite form on the disjoint union of the index sets, allowing coincident sites. Each diagonal block has the original energy bound. In particular the factor is at most $2M$ as soon as $c\ge1$.

## The unit circle

Take $a,b>0$ with $a^2+b^2=1$, write $D=b/a\ge 2+\sqrt5$ and $\ell=(1-b)/a$. Write $v_{ik}=X_i-X_k,\ u_{ik}=(X_i+X_k)/2,\ c_{ik}=K_{\ell/2}(v_{ik})$ and
$$
 \phi_{t,v,u}(w)=K_t(w-v)e^{2\pi i\langle u,w\rangle},\quad
 F=\sum_j\phi_{\ell/2,0,X_j},\qquad H=\sum_{ik}c_{ik}\phi_{D/2,v_{ik},u_{ik}}.
$$
Direct Gaussian integration gives
$$
 \int H\overline F=(2a)^m\sum_j\left|\sum_i K_{a+ib}(X_i-X_j)\right|^2
 \ge (2a)^m |S(a+ib)|^2/N.
$$
Indeed the combined width is $(D+\ell)/2=1/(2a)$ and the center is $bv_{ik}$. Integrating gives the phase $2\pi b\langle u_{ik}-X_j,v_{ik}\rangle$ (the conjugate convention gives the same squared modulus), the factor $K_{2a}(u_{ik}-X_j)$ and, including $c_{ik}$, the factor $K_{a/2}(v_{ik})$ since $\ell(1+b)=a$.

We have $\|F\|^2=\ell^{-m}S(1/\ell)\le2MN\ell^{-m}$. For the $ik,jl$ overlap in $H$, let $P=X_i-X_j,\ Q=X_k-X_l$. The absolute integral of the two packets in the sense of the modulus of their inner product, without their coefficients, is
$$
 D^{-m} K_{D/4}(P-Q)K_{1/D}((P+Q)/2)
 \le D^{-m}K_{(D-1/D)/4}(P-Q)\frac{K_{1/D}(P)+K_{1/D}(Q)}2 .
$$
This follows by the parallelogram law and arithmetic–geometric mean. The two terms sum equally by interchanging $i,k$ and $j,l$. Use the two-copy bound with copies $X_i-X_k$ and $X_j-X_l$ indexed by $k,l$, weights $c_{ik},c_{jl}$ and parameter $(D-1/D)/4\ge1$. With $r_i^2=\sum_k c_{ik}^2$ we obtain
$$
 \|H\|^2\le2M D^{-m}\sum_{ij}K_{1/D}(P)r_i r_j
 \le 2M^2(1+D^{-m})\sum_i r_i^2
 \le 8M^3N\ell^{-m}.
$$
Cauchy–Schwarz for the packet inner product therefore gives
$$
 [2(1-b)]^{m/2}|S(a+ib)|\le 2MN.
$$
