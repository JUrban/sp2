# A Laguerre packet on the unit circle

**Theorem.** In dimension $n=2m$ with $m\ge10^{24}$ let $X_i$ be a
finite family with $|X_i-X_j|^2\ge .6366$ for $i\ne j$. Write
$|v|^2=(\pi/m)\|v\|^2$, $K_c(v)=e^{-mc|v|^2}$ and
$A_z(i,j)=K_z(X_i-X_j)$. Suppose $\|A_c\|_{2\to2}\le M(1+c^{-m})$
for every real $c>0$, with $M\ge1$. On the unit circle $z=a+ib$,
$a,b>0$, we have
$$
 |z-i|^m\|A_z\|_{2\to2}\le 10M\qquad (D=b/a\ge 2.1215).
$$
This uses the three-row code estimate at one angle and the one-row
estimate at a second angle. With the classical KL estimate alone the
same proof gives $D\ge2.135$. All scalar checks for this note are in
[check.py](check.py).

The main idea is to change the spectral distribution in the
[auxiliary shear](../a33/shear.md). Its mean squared radius stays
unchanged. A high power of the squared radius in the density gives a
Laguerre polynomial in the $H$ norm, with stronger decay in the range
where summing over four points is expensive. A reciprocal density in
the $F$ norm preserves the mixed overlap and costs a constant.

## The spectral distribution

Let $D_0=2.1215$ or $2.135$, $c=(D_0-1)/2$, $\delta=(D-D_0)/2\ge0$,
$\ell=\sqrt{1+D^2}-D$, $k=\lfloor .999999m\rfloor$,
$\alpha=k/m$ and $s=c/(1+\alpha)$. For ordinary Euclidean variables
$y$ let $p_t(y)=t^{-m}K_{1/t}(y)$. Define a probability density
$$
 p(y)=p_s(y)\frac{\Gamma(m)}{\Gamma(m+k)}
                 (\pi\|y\|^2/s)^k,
 \qquad \psi(v)=\int p(y)e^{2\pi i\langle y,v\rangle}\,dy .
$$
Polar integration gives
$$
 \int \frac{p_c^2}{p}
 =\frac{\Gamma(m+k)\Gamma(m-k)}{\Gamma(m)^2}
   (1+\alpha)^{-m-k}(1-\alpha)^{-m+k}\le 1000. \tag{1}
$$
Indeed $2/c-1/s=(1-\alpha)/c>0$, and Stirling's bounds give at most
$(1-\alpha^2)^{-1/2}\exp(1/(12(m+k))+1/(12(m-k)))$.
Use $.999998<\alpha\le .999999$ throughout. All densities are used
only up to sets of measure zero.

Writing $R=|v|^2$ we have $|\psi|\le1$ and
$$
 \begin{split}
 |\psi(v)|&\le m e^{-mcR} \quad(0\le R\le .45),\\
 |\psi(v)|&\le m e^{10^{-6}m} (2 e c R)^{-m/2} e^{-mcR/4}
                       \quad(R>0). \tag{2}
 \end{split}
$$
To prove both estimates use
$$
 \frac{\Gamma(m+k)}{\Gamma(m)\Gamma(k+1)}\psi(v)
 =[z^k](1-z)^{-m}\exp(-msR/(1-z)).
$$
This follows by integrating $p_s(y)\exp(z\pi\|y\|^2/s)$ against the
Fourier phase, absolutely for $|z|<1$. The gamma quotient is at least
$e^{mH(\alpha)}/m$ by Stirling's bounds, where
$H(x)=(1+x)\log(1+x)-x\log x$. For the coefficient estimate on
$|z|=r$, put $d=|1-z|^2$. The logarithm of the bound for $|\psi|/m$
divided by $m$ is at most the maximum of
$$
 -H(\alpha)-\alpha\log r-\tfrac12\log d
             -\tfrac12sR(1+(1-r^2)/d).
$$
For $r=\alpha/(1+\alpha)$ and $R\le .45$ this is largest at $z=r$,
since $(1-r^2)sR\le (1-r)^2$ by $3c\cdot .45<1$. Its value is
$-cR$. For $r^2=\alpha/(1+\alpha)$ maximize over all $d>0$, obtaining
$d=(1-r^2)sR$ and the upper bound
$$
 -\tfrac12(1+sR+\log(cR)+\alpha\log(1+1/\alpha)).
$$
Now $s\ge c/2$ and $\alpha\log(1+1/\alpha)\ge\log2-2\cdot10^{-6}$
by the derivative bound $.7$. This proves (2).

## Packet identities

Let $e_v$ be Hilbert space unit vectors with
$\langle e_v,e_w\rangle=K_\delta(v-w)$, available by Gaussian
positivity, including $\delta=0$. Put $V=X_i-X_k$ and define
$$
 F_j(x,y)=K_{\ell/2}(x)e^{2\pi i\langle X_j,x\rangle}
            \frac{p_c(y)}{\sqrt{p(y)}} e_0,
$$
$$
 H_{ik}(x,y)=K_{\ell/2}(V)K_{1/2}(x-V)
 e^{\pi i\langle X_i+X_k,x\rangle}
 \sqrt{p(y)} e^{2\pi i\langle y,x-V\rangle} e_{x-V}.
$$
For complex $u$ let $v=A_z u$, $F=\sum_j |v_j|^2 F_j$,
$H=\sum_{ik}\overline{u_i}u_k H_{ik}$. In the mixed integral the
$y$ variable and vector product supply $K_{c+\delta}(x-V)$, giving
total width $D/2$ on $x-V$. Thus by [the packet
identity](../a33/shear.md#proof) and (1),
$$
 \langle H,F\rangle=(2a)^m\|v\|_4^4,\qquad
 \|F\|^2\le2000M\ell^{-m}\|v\|_4^4.
$$
Indeed the $F$ Gram matrix is $\ell^{-m} A_{1/\ell}\int p_c^2/p$.

For an array $\left(\begin{smallmatrix}i&j\\k&l\end{smallmatrix}\right)$
put $P=X_i-X_j$, $G=X_i-X_j-X_k+X_l$, $R=|G|^2$ and
$$
 E_C=C R+\tfrac12(|P|^2+|G-P|^2)+\tfrac\ell2(|V|^2+|G-V|^2).
$$
The absolute overlap $|\langle H_{ik},H_{jl}\rangle|$ is
$|\psi(G)|e^{-mE_\delta}$. In fact $y$ supplies $\psi(-G)$,
the vectors supply $K_\delta(G)$, and the $x$ integral without the
two coefficients has modulus $K_{1/4}(G)K_1(P-G/2)$.

We bound $\|H\|^2$ by summing these absolute overlaps with weights
$|u_i u_j u_k u_l|$. On $R\le.45$ the matrices in $k,l$ with entries
$|\psi(G)|1_{R\le.45}$ for fixed $i,j$ have row and column sums at
most $1+e^{-.009m}$ by (2) and the radial estimates below. Replace
the geometric mean of $K_1(P)$ and $K_1(G-P)$ by their arithmetic
mean and exchange the two rows. With
$r_i^2=|u_i|^2\sum_k |u_k|^2 K_\ell(X_i-X_k)$, Schur's test bounds
the short part by
$$
 (1+e^{-.009m})r^\top A_1 r\le3M^2\ell^{-m}\|u\|_4^4.
$$
The identical estimate with $K_C(G)$ on the full array costs at most
$8M^3\min(C,1)^{-m}\ell^{-m}\|u\|_4^4$ for $C>0$, by the translated
Gaussian comparison. This comparison uses positivity on two copies,
one translated, and Cauchy–Schwarz.

## A continuous mixture on the long part

For $t>0$ put $C=\delta+c/4+t$ and denote by $S(t)$ the sum of
$e^{-mE_C}|u_i u_j u_k u_l|$ on $R>.45$. The second bound of (2) and
the gamma integral for $R^{-m/2}$ bound the long part by
$$
 m^2e^{10^{-6}m}\int_0^\infty(t/c)^{m/2} S(t)\,\frac{dt}t . \tag{3}
$$
Here $(m/(2e))^{m/2}/\Gamma(m/2)\le m$. We use units of
$M^3\ell^{-m}\|u\|_4^4$ for the next bounds.

* For $t\le.001$ the full-array bound gives
  $(t/c)^{m/2}S(t)\le 8(.31)^m(t/.001)^{m/2}$ in these units,
  since $\sqrt{.001/c}/(c/4)<.31$.
* For $t\ge4$ retain $C=1$ in the full-array bound and extract
  $e^{-.45m(t-1)}$. As $\frac12\log(t/c)-.45(t-1)$ is below $-.35$
  at 4 and its derivative is at most $-.325$ thereafter, this gives
  $8e^{-.35m-.325m(t-4)}$.
* For $.001\le t\le4$ we prove the bound $8e^{-1.5\cdot10^{-6}m}$
  below.

Integrating these bounds in (3) gives a total below one unit for all
$m\ge10^{24}$. Thus $\|H\|^2\le4M^3\ell^{-m}\|u\|_4^4$. The
Cauchy–Schwarz bound on $\langle H,F\rangle$ and
$2a\ell=|z-i|^2$ now give $|z-i|^m\|A_z\|_{4\to4}\le8000^{1/4}M$.
The norm of $A_z^*=\overline{A_z}$ is the same. Bounding the spectral
radius of $A_z^* A_z$ by its induced $4\to4$ norm proves the theorem.
