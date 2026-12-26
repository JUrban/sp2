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

## The middle range of the mixture

Write
$$
 h=C+(1+\ell)/4,\qquad \kappa=h+(1+\ell)/4.
$$
Use the [opposite residuals](../a38/shear.md#four-point-sum) from
Astra 38. Average the weights arithmetically to $|u_j u_k|^2$ and
$|u_i u_l|^2$, which give equal sums by exchanging rows. Retain the
former. Completing a square gives $E_C=U+\kappa|R_l|^2$ with
$$
 U=|P|^2+\ell |V|^2-\frac{|P+\ell V|^2}{4\kappa},
 \qquad R_l=G-\frac{P+\ell V}{2\kappa}.
$$
The half turn $(i,j,k,l)\mapsto(l,k,j,i)$ preserves the weights, $G$
and $E_C$ while taking $P,V$ to $G-P,G-V$. Thus the corresponding
residual $R_i$ satisfies $(R_i+R_l)/2=(h/\kappa)G$. Paying a factor
two permits restricting the $l$ sum to
$|R_l|^2\ge .45(h/\kappa)^2$. For fixed $i,j,k$ this is a sum over
a translate of $X_l$. We will prove, for all centers $p$,
$$
 (t/c)^{m/2}(\kappa/h)^m
 \sum_{|X_l-p|^2\ge.45(h/\kappa)^2} K_\kappa(X_l-p)
 \le e^{-1.5\cdot10^{-6}m}. \tag{4}
$$
This suffices since the [Gaussian path bound](../a14/duplicate.md#two-tools)
gives $\sum_{ijk}|u_j u_k|^2 e^{-mU}\le
4M^2 (\ell h/\kappa)^{-m}\|u\|_4^4$. Indeed the matrix $S$ of $U$
in successive differences $-P,V$ has $0\prec S\preceq
\operatorname{diag}(1,\ell)\preceq I$ and $\det S=\ell h/\kappa$.
Introducing the Gaussian shift $(I-S)^{1/2}g$ as in that proof gives
two translated unit Gaussian operators between endpoint vectors
$(|u_j|^2)_j$. Their norms cost $(2M)^2$ and the remaining Gaussian
integral is $(\det S)^{-m}$.

For fixed $t$, both $h$ and $\kappa$ increase with $D$, since
$-1<\ell'(D)<0$ and $\delta'(D)=1/2$. Also $\kappa/h$ decreases.
It therefore suffices to prove (4) at $D=D_0$, where
$$
 h=h_0+t,\quad h_0=(1+\ell+c)/4,\qquad
 \kappa=\kappa_0+t,\quad \kappa_0=h_0+(1+\ell)/4<1.
$$

## Radial estimates and scalar verification

Write $N_p(y)$ for the count up to squared scaled radius $y$. We use
the following cap bounds $N_p(y)\le4m e^{m(1+\epsilon)}y^m$ for
$y\ge x$. At the first radius we also have $N_p(.337)\le e^{.013m}$.

| $x$ | $\epsilon$ | use |
|---|---|---|
| .337 | .1003 | both |
| .40  | .03553 | both |
| .52  | .00898 | both |
| .583 | .00745 | $D_0=2.135$ |
| .65 | .00241 | $D_0=2.1215$ |
| .75 | .00036 | $D_0=2.1215$ |

For the first four use the [finite classical bound](../a15/radial.md)
at cosine $1-.3183/x$ by hemisphere lift. At $x$ the count is at most
$\exp(m(1+\epsilon+\log x))$. For the final two rows use the
[one- and three-row bounds](../a38/shear.md#nine-finite-spherical-codes)
at radius $\sigma x$ with $\sigma=.6366/.6366197$. The errors
$.002376$ and $.000328$ increase by at most $-\log\sigma$ for cap
averaging. In each case the extension to $y\ge x$ follows by choosing
a random cap of the lifted sphere of squared radius $y$ contained in
a ball of the certified squared radius $x'$ ($x$ or $\sigma x$).
Its measure is at least $(x'/y)^m/(4m)$, and projection to the original
space contracts distances. This is [the cap argument](../a26/README.md#1-two-radial-bounds).

The short bound used after (2) follows immediately. Up to radius
squared $.15$ there is at most one point. From $.15$ to $.337$ use
$N_p(.337)\le e^{.013m}$ and $K_{.56}$ evaluated at $.15$. On
$[.337,.40]$ and $[.40,.45]$, with corresponding cap errors,
$1+\epsilon+\log y-.56y<-.01$ at the upper endpoint and therefore
throughout. For clarity, the estimate on any $[x,Y]$ from a cap bound
with $\lambda>0$ is
$$
 \sum_{x\le |X_l-p|^2\le Y}K_\lambda(X_l-p)
 \le 4m(1+m\lambda Y)
 \exp\left(m\sup_{x\le y\le Y}
   (1+\epsilon+\log y-\lambda y)\right).
$$
This is partial summation, bounding the terminal term and integrating
$m\lambda e^{-m\lambda y}N_p(y)$. The extra factor $m$ in (2) is
harmless since $\log(10^9m^5)<10^{-7}m$.

For (4) the first part up to $.337$ costs at most the exponential
with exponent per $m$
$$
 \tfrac12\log(t/c)+\log(\kappa/h)+.013-.45 h^2/\kappa<-.03.
$$
On successive finite cap intervals $[x,Y]$ use the same summation
estimate at $\lambda=\kappa<5$. The exponent including the prefactors
on the left of (4), apart from $4m(1+m\kappa Y)$, is at most
$$
 \tfrac12\log(t/c)-\log h+\epsilon-I_-(\kappa Y)<-.0002,
 \quad I_-(z)=
 \begin{cases} z-1-\log z&0<z<1,\\0&z\ge1.\end{cases}
$$
These inequalities are checked on 4000 intervals $[a,b]$ of width
$.001$. For the first put $t=b$ inside $\log(t/c)$ and $t=a$ in the
remaining terms since $\kappa/h$ decreases and $h^2/\kappa$ increases.
For the second use $t=a$ in $-\log h$ and $t=b$ elsewhere.

On the final infinite interval the radial sum is bounded by
$4m(2m+2)\kappa^{-m} e^{m\epsilon}$, integrating the cap majorant
from zero and using $\int_0^\infty m e^{m(1+\log v-v)}dv\le 2m+2$.
The exponent including the factors in (4) apart from $4m(2m+2)$ is
$$
 \tfrac12\log(t/c)-\log(h_0+t)+\epsilon
 \le -\tfrac12\log(4ch_0)+\epsilon<-2\cdot10^{-6}.
$$
This completes (4), including the polynomial costs. The scalar checks
use 160-bit Arb intervals with assertions enabled. To reproduce them
from the repository root, run

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 8 venv/bin/python -B sprint/a42/check.py
~~~
