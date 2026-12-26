# A lower threshold for the stationary spectral packet method

The [quartic packet](quartic.md) attains $D=2.09$. Here is an
obstruction at **$D=2.02728$** for the continuous absolute-overlap
estimate underlying this method. It applies to arbitrary auxiliary
spectral densities and even coherent mixtures of packet widths. The
argument uses a slit in the parameter of a Gaussian transform. A
single real Gaussian test gives a weaker threshold below $2$.

## General form of the obstruction

Let $n=2m$, $1\le D\le D_*=2.02728$, $\ell=\sqrt{1+D^2}-D$,
$K_t(x)=e^{-\pi t\|x\|^2}$ and $p_t=t^{-m}K_{1/t}$. Consider a
measure space with measurable width $s$ and frequency $y\in\mathbb R^n$,
and complex functions $f,g$ on this space. Assume
$$
 s\ge1,\qquad
 \int \overline f g K_{s/2}(x)e^{2\pi i\langle y,x\rangle}
       = K_{D/2}(x)\qquad(x\in\mathbb R^n). \tag{1}
$$
Integrals without differentials are over the given measure space. Set
$$
 J=\int |f|^2,\quad L=\int |g|^2,\qquad
 B(A,G)=\int |g|^2 p_s(A) K_{s/4}(G)e^{2\pi i\langle y,G\rangle}.
$$
The indices $A,G$ are the midpoint and displacement differences of
the two packet pairs. These definitions are exactly the mixed
identity and the $H$ Gram integral with the common phase and two
$\ell$ coefficients stripped off. For instance the basic spectral
construction takes $s=1$, Lebesgue measure in $y$, $g=\sqrt p$,
$f=p_{(D-1)/2}/\sqrt p$. Define
$$
 T=\int_{\mathbb R^n}\int_{\mathbb R^n}
 |B(A,G)| K_{\ell/4}(G)\,dA\,dG .
$$
Then
$$
 \boxed{\ J\max(L,T)\ \ge\ e^{.0000047m}.\ } \tag{2}
$$
Thus the bounds $JL,JT\le e^{o(m)}$ cannot both hold in this
range. No bound of this kind on a packing exponent itself is
asserted. A discrete argument using more information than
continuous absolute integrals may avoid (2).

To identify $T$, write $X_i,X_j,X_k,X_l$ for the four points, so
$G=X_i-X_j-X_k+X_l$, $A=(X_i-X_j+X_k-X_l)/2$ and let
$V=(X_i+X_j-X_k-X_l)/2$. The full overlap in absolute value is
$$
 |B(A,G)| K_{\ell/4}(G) K_\ell(V).
$$
Fixing $X_i$, the map from the other three points to $A,G,V$ has
absolute determinant one. Hence its full Lebesgue integral is
$\ell^{-m} T$. Any positive Gaussian majorant built by paying the
full determinant for each term has cost at least this integral.
On the slice $G=0$ the integral of $B(A,0)$ in $A$ is $L$.
The full diagonal gives $B(0,0)=L$ when $s=1$.

## The Gaussian transform

Write $r=(1+\ell(D_*))/4$, $c=(D_*-1)/2$, where
$\ell(D)=\sqrt{1+D^2}-D$. Let
$$
 b=\frac{s-1+\ell(D)-\ell(D_*)}{4}\ge0,\qquad
 P(w)=w^m\int |g|^2 p_{w+b}(y)\quad(\Re w>0)
$$
using principal powers. We may assume $J,L$ finite and positive.
Then $P$ is analytic and $|P|\le L$ since $|w/(w+b)|\le1$ and
$\Re(1/(w+b))>0$. Fourier integration gives a second bound
$$
 |P(w)|\le T|w|^m\qquad(\Re w=r).
$$
Indeed $w^{-m}P(w)$ is the integral of $B(A,G)$ multiplied by
$K_{\ell/4+w-r}(G)$, using $\int p_s(A)dA=1$.
These calculations are justified by absolute integrability, for
instance $|B(A,G)|\le K_{1/4}(G)\int|g|^2 p_s(A)$.

At $x=.6207$ put $v=2x-1/2+(\ell(D)-\ell(D_*))/2>0$. Integrate
(1) against $K_v$ in ordinary Euclidean coordinates and apply
Cauchy–Schwarz. This gives
$$
 (v+D/2)^{-2m}
 =\left|\int\overline f g\,p_{2(x+b)}(y)\right|^2
 \le J\int |g|^2 [4(x+b)]^{-m}p_{x+b}(y)
 \le J(4x^2)^{-m} P(x).
$$
Since $D+\ell(D)\le D_*+\ell(D_*)$, we have $v+D/2\le2x+c$.
Consequently
$$
 JP(x)\ge (1+c/(2x))^{-2m}. \tag{3}
$$
For comparison, taking $x=r$ in the constant-width case $D=D_*$
and using only the line bound gives the base
$r/(r+c/2)^2=4(1+\ell(D_*))/(1+D_*^2)$. This test can equally
be used with any chosen $D_*$ between 1 and 2.02728.

## A slit estimate with an explicit Green potential

Remove the segment $w=r+i a\cos\theta$, $a=.636$,
$0\le\theta\le\pi$ from the right half-plane. With the coefficients
$f_j$ of [green.py](green.py), independent of the functions in (1),
define
$$
 F(t)=\sum_{j=0}^{17}f_j\cos(2jt),\qquad
 U(w)=\frac1\pi\int_0^\pi F(t)
       \log\left|\frac{w+r-ia\cos t}{w-r-ia\cos t}\right|dt .
$$
This bounded real harmonic function off the slit has zero boundary
values on the imaginary axis and tends to zero at infinity. Its
two boundary values on the slit agree, and include continuous values
at the endpoints. We use the verified inequalities
$$
 \begin{split}
 U(r+ia\cos\theta)+\log |r+ia\cos\theta|&<2\cdot10^{-7},\\
 U(x)-2\log(1+c/(2x))&>4.9\cdot10^{-6}. \tag{4}
 \end{split}
$$
By the maximum principle for the subharmonic function
$m^{-1}\log(|P(w)|/\max(L,T))+U(w)$, the first inequality in (4)
bounds it above by $2\cdot10^{-7}$ in the slit domain. At the
imaginary axis and infinity one only needs $|P|\le L$ and the
limits of $U$. Evaluating at $x$ and using (3) and the second
inequality of (4) proves (2).

Here are details of the verification. For $z$ outside the vertical
segment $i[-a,a]$ let $u$ be the solution of
$(u+u^{-1})/2=z/(ia)$ with $|u|<1$. In $\Re z>0$ it is
$i a/(z+\sqrt{z^2+a^2})$ with the principal square root. Then
$$
 \frac1\pi\int_0^\pi F(t)\log|z-ia\cos t|dt
 = f_0\log\frac{a}{2|u|}-\sum_{j=1}^{17}
    \frac{f_j}{2j}\Re u^{2j}.
$$
Factor $z-ia\cos t=ia(1-ue^{it})(1-ue^{-it})/(2u)$ and use the log
series. On the slit take $u=e^{\pm i\theta}$ by continuity, or by
the $L^1$ boundary limit of the logarithm series. The formula gives
the stated continuity also at the endpoints.

Let $E(\theta)$ denote the first left side in (4). It is even about
$\pi/2$. By the cosine formula on the slit and differentiation under
the integral for the mirror segment,
$$
 |E''(\theta)|\le \sum 2j|f_j|+
 \sum |f_j|\left(\frac a{2r}+\frac{a^2}{4r^2}\right)
       +\frac a r+\frac{a^2}{r^2}<20.
$$
The script checks $E<10^{-8}$ on $8193$ equally spaced nodes of
$[0,\pi/2]$. Linear interpolation costs at most
$20(\pi/(2\cdot8192))^2/8<10^{-7}$. The check at $x$ is direct.
The coefficients were found by [Chebyshev collocation](greenfit.py),
which is not an input to the verification.

## Other widths

The same argument allows all $s\ge\tau$ for $0<\tau\le1$ when
$D\le D_*-(1-\tau)$. Use a shifted Gaussian parameter and put
$$
 b=(s-\tau)/4+\max(0,(\tau+\ell(D))/4-r),\qquad
 \epsilon=\max(0,r-(\tau+\ell(D))/4).
$$
Then $b\ge0$, $b+r=(s+\ell(D))/4+\epsilon$, so the line bound holds
with the extra factor $K_\epsilon(G)$ in the integral. Take
$v=2x-\tau/2+2\max(0,(\tau+\ell(D))/4-r)$.
If $\epsilon>0$ then $v+D/2=2x+(D-\tau)/2\le2x+c$.
Otherwise use $D+\ell(D)\le D_*+\ell(D_*)$ as before.
For a single fixed $s<1$, the diagonal cost $J B(0,0)=JL s^{-m}$
is already exponential, since (1) at zero implies $JL\ge1$.

To replay the directed checks from the root use

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 8 venv/bin/python -B sprint/a42/green.py
~~~
