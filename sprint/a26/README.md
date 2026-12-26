# Completing the square and counting caps in the packet estimate

**Update.** The [three-row refinement](three.md) reaches $D=3.87318$
for $q\ge.6366197$ and $D=3.87331$ for $q\ge.6366$. Using the
[sharper gamma conversion](../a32/improvements.md), it gives an
added exponent of $2.5980\cdot10^{-11}$ bits per dimension from
$n=2\cdot10^{24}$ and $2.6131\cdot10^{-11}$ from $n=10^{27}$.

For the referee checks see [the audit](audit.md). Here is a
stronger packet estimate. It combines [Astra 04's angular triangle](../a04/angle.md)
and [Astra 13's operator argument](../a13/packets.md) with an exact
completion of the square and a spherical cap bound. At the specific
cap angle I use the finite one-row construction of
[OpenAI, Chapter 2](https://cdn.openai.com/pdf/ten-proofs-oai.pdf#page=51),
as derived by [Astra 23](../a23/path.md). I include the finite argument
below. A simpler option uses only the same classical spherical bound
as [the original packets](../a04/packets.md).

**Theorem.** For any nonempty finite $r$-separated family $X_i$ in
$\mathbb R^n$, $n=2m\ge2\cdot10^{24}$, set $q=\pi r^2/m$,
$K_z(x)=e^{-\pi z\|x\|^2}$, $A_z=(K_z(X_i-X_j))_{ij}$.
Suppose $M\ge1$ controls the real Gaussian forms as in
[the lead comparison](../lead/exponent/arc.md). For $z=a+ib$ with
$a,b>0$, $\rho=|z|$, $D=b/a$ and $1\le\rho\le D$,
$$
 [2(\rho-b)]^{m/2}\|A_z\|_{2\to2}\le3M
 \tag{1}
$$
under any row of the table. The height $Y_0$ guarantees
$Y_0-1/(4Y_0)>D_{\min}$ for the [slit method](../a14/slit.md).

| cap input | $q_{\min}$ | $D_{\min}$ | $Y_0$ | $\delta$ |
|---|---:|---:|---:|---:|
| classical | .6366 | 3.904 | 3.96702 | .00745 |
| one row | .6366 | 3.88188 | 3.94525 | .00215 |
| one row | .6366197 | 3.88175 | 3.94512 | .002119 |

The last row suffices for normalized finite families in the
[localized contour proof](../lead/exponent/finite.md). With this
substitution the added term over $\tfrac12\log_2(2\pi/e)$ exceeds
$2.4303\cdot10^{-11}$ bits per dimension for all $n\ge2\cdot10^{24}$,
and $2.4734\cdot10^{-11}$ for $n\ge10^{27}$, as detailed below.

## 1. Two radial bounds

Write $|x|_*^2=\pi\|x\|^2/m$ with corresponding inner product.
For centers in a ball $|X_j-p|_*^2\le R$ denote their count by $N_p(R)$.
The hemisphere lift and [finite classical bound](../a15/radial.md) give
$$
 N_p(R)\le e^{m(B(R)+10^{-7})},\qquad
 B(R)=2H\left(\frac{(1-\sigma^2)^{-1/2}-1}2\right),
 \quad \sigma=\max(0,1-.3183/R)
 \tag{2}
$$
for $0<R\le4$, where $H(t)=(1+t)\log(1+t)-t\log t$, $H(0)=0$.
In particular, for $C\ge.905$ and $\kappa\ge1.098$ uniformly in $p$,
$$
 \sum_{|X_j-p|_*^2\le.65} K_C(X_j-p)\le2,\qquad
 \sum_{.09\le|X_j-p|_*^2\le.693} K_\kappa(X_j-p)\le e^{-.092m}.
 \tag{3}
$$
Indeed at most one center has energy $\le.15$. On the $.0001$ grids
covering $[.15,.65]$ and $[.09,.693]$ the upper and lower endpoints
$R,l$ of each cell satisfy respectively $B(R)<.89l$ and
$B(R)<1.098l-.098$ by [the rational check](check.py). The cell counts
are 5,000 and 6,030.

For each row of the table there is $R_0<.693$ such that
$$
 N_p(R_0)\le e^{m(1+\log R_0+\delta)}.
 \tag{4}
$$
For the first row take $R_0=.583$ and apply (2) directly. For the other
rows take $s=.5400396$ and $R_0=q_{\min}/(2(1-s))$. The lifted code
has cosine at most $s$. Section 4 proves the necessary estimate for
that code.

For $R\ge R_0$ lift the centers in the ball of squared scaled radius
$R$ to the sphere of that radius in dimension $2m+1$. Choose a random
unit axis and keep the cap where the normalized coordinate along it
is at least $d=\sqrt{1-R_0/R}$. This cap lies in the ball of squared
scaled radius $R_0$ about the point at scaled distance $\sqrt R\,d$
along the axis. Orthogonal projection to the original space contracts
distances and maps these lifted centers to their originals, so the cap
contains at most the right side of (4). Its probability at any fixed
point is at least
$$
 \tfrac12\int_d^1(1-t^2)^{m-1}\,dt
 \ge \tfrac12\int_d^1t(1-t^2)^{m-1}\,dt
 = (R_0/R)^m/(4m).
$$
Averaging therefore gives
$$
 N_p(R)\le4m e^{m(1+\delta)}R^m \qquad(R\ge R_0).
$$
Integrate using $K_\kappa(x)=\int_{|x|_*^2}^\infty m\kappa e^{-m\kappa R}\,dR$.
With $y=\kappa R$ this yields
$$
 \sum_{|X_j-p|_*^2\ge R_0} K_\kappa(X_j-p)
 \le 4m(2m+2) e^{m\delta}\kappa^{-m}. \tag{5}
$$
In fact $\int_0^\infty m e^{m(1+\log y-y)}\,dy\le2m+2$
by the maximum at 1 and derivative of $1+\log y-y$ at most $-1/2$
for $y\ge2$. The power $R^m$ from the cap probability exactly matches
the Gaussian integral.

## 2. Packet identity and triangle estimate

Put
$$
 \ell=(\rho-b)/a,\quad L=\rho\ell,\quad t=\rho/D,\quad
 C=\rho(D-1/D)/4,\quad
 c=C+(t+L)/4=\rho\sqrt{1+D^2}/4,\quad
 \kappa=c+(t+L)/4 .
$$
Thus $L\le t\le1$. In all three rows,
$$
 C>.905,\quad \kappa>1.098,\quad
 \log c>\delta+5\cdot10^{-7},\quad
 \log(\kappa/c)<.092,\quad
 (t+L)/(4c\kappa)<.089. \tag{6}
$$
These are endpoint checks at $\rho=1$. At this scale $t,L$ decrease
with $D$ while $c,\kappa$ increase. For the last monotonicity use
$4\kappa=2\sqrt{1+D^2}-D+1/D$. Increasing $\rho$ scales all five
parameters by the same factor. In particular (3), (5), (6) imply
$$
 \sum_{|X_j-p|_*^2\ge.09} K_\kappa(X_j-p)\le2(c/\kappa)^m,
 \tag{7}
$$
using $\log(4m(2m+2))<5\cdot10^{-7}m$.

For complex $u$, $v=A_z u$, take [the weighted packets](audit.md#real-operator-and-overlaps).
They satisfy
$$
 \langle H,F\rangle=(2a/\rho)^m\|v\|_4^4,\qquad
 \|F\|^2\le2M\ell^{-m}\|v\|_4^4,\qquad
 \|H\|^2\le D^{-m}\sum_{ijkl}|u_i u_j u_k u_l|e^{-mE}.
$$
With $P=X_i-X_j$, $V=X_i-X_k$,
$G=X_i-X_j-X_k+X_l$, the exponent is
$$
 E=C|G|_*^2+\tfrac t2(|P|_*^2+|G-P|_*^2)
             +\tfrac L2(|V|_*^2+|G-V|_*^2)
   =c|G|_*^2+t|P-G/2|_*^2+L|V-G/2|_*^2.
$$
Completing the square in $G$ gives
$$
 E=U+\kappa |R|_*^2,\quad
 R=G-(tP+LV)/(2\kappa),\quad
 U=t|P|_*^2+L|V|_*^2-\frac{|tP+LV|_*^2}{4\kappa}.
 \tag{8}
$$
In particular this identity holds for each ordered quadruple before
averaging. Write $U=t'|P|_*^2+L'|V|_*^2-2h\langle P,V\rangle_*$.
Then
$$
 t'=t-t^2/(4\kappa),\quad L'=L-L^2/(4\kappa),\quad h=tL/(4\kappa),\quad
 \Delta=t'L'-h^2=tL c/\kappa>0.
$$
Both $t'+h,L'+h$ are positive and at most $t$. The first is immediate
from $L\le t$, and the second follows from $L/(4\kappa)<1$.

For any nonnegative $w$ and $0<\lambda\le1$ the angular triangle
estimate is
$$
 \sum_{ijk} w_j w_k e^{-m\lambda U}
 \le4 M^2(\lambda^2\Delta)^{-m}\|w\|_2^2 . \tag{9}
$$
Here are the details for $\lambda=1$, with the general case obtained by
multiplying $t',L',h$ by $\lambda$. Set $d=t'+h$, $e=L'+h$. Integrate
$K_d(P)K_e(V)\exp(2\pi\sqrt h\langle g,P+V\rangle)$ against the
probability density $\exp(-\pi\|g\|^2)$. The result is $e^{-mU}$
by the Gaussian integral. For fixed $g$ each of the two matrices acting
on $w$ is a translated Gaussian times a scalar. For example the $d$
matrix has entries
$$
 K_d(P-\sqrt h\,g/d)\exp(\pi h\|g\|^2/d).
$$
Its operator norm is at most $2M d^{-m}\exp(\pi h\|g\|^2/d)$ by the
two-copy comparison, since $d\le1$. Apply Cauchy–Schwarz in $i$
and integrate, using $de(1-h/d-h/e)=\Delta>0$ to obtain (9).

## 3. The two parts of the sum

On $|G|_*^2\le.65$ use the same [Schur estimate as in the
audit](audit.md#four-corners-and-summation), replacing $.67$ by $.65$
and using (3). Explicitly, average the two exponentials with parameters
$t$ on $P$ and $G-P$ and exchange rows of the array $\left(\begin{smallmatrix} i&j\\ k&l\end{smallmatrix}\right)$.
For fixed $i,j$ the kernel in $k,l$ from $G$ has row and column sums
at most two. The other factors give vectors with squared norms
$r_i^2=|u_i|^2\sum_k |u_k|^2 K_L(X_i-X_k)$ and its $j$ analogue,
where $r_i$ denotes the norm. This part is at most
$$
 2D^{-m}r^\top A_t r
 \le8 M^2(DtL)^{-m}\|u\|_4^4 .
$$

On $|G|_*^2>.65$ replace $|u_i u_j u_k u_l|$ by the arithmetic mean
of $|u_j u_k|^2$ and $|u_i u_l|^2$. Both sums coincide because row
exchange $(i,j,k,l)\mapsto(k,l,i,j)$ preserves $E$ and $|G|$.
Retain the first and let $w_j=|u_j|^2$. In (8) the unweighted index
$l$ appears only as a translate of $X_l$ in $R$.

* On $|R|_*^2\ge.09$ sum in $l$ by (7), then use (9) at $\lambda=1$.
  The factor $(c/\kappa)^m$ cancels the determinant loss. Including
  $D^{-m}$ this part costs at most $8M^2 (DtL)^{-m}\|u\|_4^4$.
* On $|R|_*^2<.09$ there is at most one $l$. By Cauchy–Schwarz,
  $|tP+LV|_*^2\le(t+L)(t|P|_*^2+L|V|_*^2)$, so (8) gives
  $|G-R|_*^2\le(t+L)U/(4c\kappa)$. Hence
  $U>(\sqrt{.65}-.3)^2/.089>2.87$. Extract $e^{-.3\cdot2.87m}$
  and use (9) at $\lambda=.7$. The loss is covered because
  $.3\cdot2.87+2\log(.7)>.14>\log(\kappa/c)$.
  This costs at most $4M^2(DtL)^{-m}\|u\|_4^4$.

Consequently
$\|H\|^2\le20M^2(\rho^2\ell)^{-m}\|u\|_4^4$ since $DtL=\rho^2\ell$.
The mixed identity and Cauchy–Schwarz give
$$
 [2a\ell]^{m/2}\|A_z\|_{4\to4}\le40^{1/4}M^{3/4}.
$$
As $A_z$ is symmetric, $A_z^\ast$ has the same $4\to4$ norm, so
the spectral radius bound on $A_z^\ast A_z$ proves (1).

## 4. One-row cap estimate

This section proves (4) for the last two rows. Set $N=2m+1$, $a_0=.10565$,
$b_0=.005$, $s=.5400396$, $J=\lfloor b_0N\rfloor$. For a code in
$S^{N-1}$ of off-diagonal cosine at most $s$, we show
$$
 \#\mathrm{code}\le
 \exp\big(m(2H(a_0)-2H(b_0)+10^{-9})\big). \tag{10}
$$
The entropy comparison to (4) is checked for both values of $q_{\min}$.

Use the construction in [Astra 23's finite path inequality](../a23/path.md#finite-path-inequality).
Take the interval $I$ of the last $10^4$ consecutive degrees ending at
$\lfloor a_0N\rfloor$. Put $V_i$ equal to the real degree-$i$ spherical
harmonics in dimension $N$ with probability inner product, $D_i=\dim V_i$.
The tangent spaces $E_x$ are degree-$J$ harmonics on the unit sphere of
$x^\perp$, of common dimension $d$. For $u=t x+\sqrt{1-t^2}\,\xi$ the maps
$$
 \phi_{i,x}Y(u)=p_{i-J}(t)(1-t^2)^{J/2}Y(\xi)
$$
are isometries from $E_x$ to $V_i$, using the orthonormal polynomials
with positive leading coefficients for the coordinate measure multiplied
by $(1-t^2)^J$. Indeed the harmonics extend homogeneously to polynomials,
and against any lower degree monomial the tangential integral vanishes
unless the tangential degree is $J+2k$ for $k\ge0$. The remaining
polynomial test in the modified measure then has degree $<i-J$.

For neighboring degrees let $M_{ij}:\mathbb R^N\otimes V_i\to V_j$
be coordinate multiplication followed by orthogonal projection.
The addition formula shows that $M_{ij}M_{ij'}^*$ is zero for $j\ne j'$
and $g_{ij}$ times identity otherwise. Indeed the kernel before projection
is $tD_iG_i(t)$ at the pairwise cosine $t$, with $G_i$ the normalized
Gegenbauer polynomial. The two coefficients in the projection kernel
basis $D_jG_j$ are
$$
 g_{i,i+1}=(i+1)/(N+2i),\qquad
 g_{i+1,i}=(i+N-2)/(2i+N-2).
$$
Thus $C_{ij}=M_{ij}^*/\sqrt{g_{ij}}$ are isometric with orthogonal
ranges for fixed $i$. The normalized Gegenbauer recurrence in dimension
$N+2J$ in the radial coordinate yields
$$
 C_{ij}^*(x\otimes\phi_{i,x}Y)=\sqrt{p_{ij}}\,\phi_{j,x}Y,\qquad
 p_{ij}=\alpha_{\min(i,j)}^2/g_{ij},\quad
 \alpha_i^2=\frac{(i-J+1)(i+J+N-2)}{(2i+N-2)(2i+N)} .
$$
The equalities $g_{ij}D_j=g_{ji}D_i$ give $p_{ij}D_i=p_{ji}D_j$.
For the symmetric path matrix $B$ of these degrees, with zero nonedge
entries, the edge entries are
$$
 B_{i,i+1}=\sqrt{p_{i,i+1}p_{i+1,i}}
 =\frac{Q_i-J(J+N-3)}{\sqrt{Q_i(2i+N-2)(2i+N)}},
 \qquad Q_i=(i+1)(i+N-2).
$$
Use the positive trial vector $v_i=\sin(\pi r/10001)$ where $r$ is
the index in $I$ starting at 1. The minimum of $(Bv)_j/v_j$ is at
least twice the smallest edge times $\cos(\pi/10001)$, exceeding
$s+5\cdot10^{-8}$. For a scalar check with $\epsilon=10^{-15}$, use
$$
 (a_0-\epsilon)(1+a_0-\epsilon)\le Q_i/N^2\le a_0(1+a_0),\qquad
 \cos(\pi/10001)>1-5/10^8 .
$$

Here is the trace argument directly on the code. Put $V=\bigoplus_{i\in I}V_i$,
$w_i=\sqrt{D_i}v_i$, and define the isometry $\Psi_x:E_x\to V$ by
components $\sqrt{w_i/\sum_j w_j}\,\phi_{i,x}$. Let $P_x=\Psi_x\Psi_x^*$.
Write $q_j=(Bv)_j/v_j=\sum_{i\sim j}p_{ij}w_i/w_j$. The map
$U:V\to\mathbb R^N\otimes V$ with blocks
$\sqrt{p_{ij}w_i/(q_j w_j)}\,C_{ij}$ on edges and zero elsewhere is
isometric, by orthogonality and the displayed sum for $q_j$.
It satisfies $U^*(x\otimes P_x)=\operatorname{diag}(\sqrt{q_j})P_x$.
For a code of size $K$, using Hilbert–Schmidt norms and
$\operatorname{tr}(P_xP_y)\ge0$, we obtain
$$
 \begin{aligned}
 (1-s)Kd
 &\ge\sum_{x,y}(\langle x,y\rangle-s)\operatorname{tr}(P_xP_y)\\
 &=\left\|\sum_x x\otimes P_x\right\|^2-s\left\|\sum_x P_x\right\|^2\\
 &\ge 5\cdot10^{-8}\left\|\sum_x P_x\right\|^2
 \ge 5\cdot10^{-8}(Kd)^2/\sum_i D_i .
 \end{aligned}
$$
The penultimate inequality applies the contraction $U^*$ on the output
factor. The last uses the trace $Kd$. This proves the needed code
bound without any asymptotic spectral approximation.

Finally $D_i\le\binom{N+i}i\le e^{NH(a_0)}$, and
$d\ge\binom{N+J-4}J\ge e^{(N-4)H(J/(N-4))}/(2N)$ by the harmonic
dimension formula and the binomial mass at its mode. The last entropy
exponent is at least $NH(b_0)-10$ since $H(b_0)<1$ and
$H'(t)<6$ for $t\ge b_0-1/N$. Hence
$$
 K\le 10^{20}N^2 e^{2m(H(a_0)-H(b_0))}.
$$
The logarithm of the prefactor is $<10^{-9}m$ throughout the specified
range, proving (10).

## 5. Substitution and replay

For the last row put $Y_0=3.94512$ in
[the localized contour theorem](../lead/exponent/finite.md) at commit
b32ddd7. In its notation $3.43044\cdot10^{-11}<b<3.43045\cdot10^{-11}$,
$5.85\cdot10^{-6}<\rho=\sqrt b<5.86\cdot10^{-6}$,
$\tau=mb^2>1176$, $71\rho<\eta<.018$, and
$q_0>(2/\pi)(1-b)>.6366197$. Thus (1) at $\rho=1$ in packet notation
gives the requisite ray bound, including all arbitrarily large heights.
Subtracting the unit diagonal costs at most 1 after normalization.

The slit estimates there hold for $Y_0\ge3.7$ and $b<2\cdot10^{-10}$.
For the localized proof the lower bounds on $\tau$ and $mb^{3/2}$
only improve, with $mb^{3/2}>2\cdot10^8$. Its small-height estimates
still have $.036+36000\rho<1$ and $20462b<\rho$, while the bound
$W(s)\ge b^2/4$ increases. The new $\eta$ lies within the same
Taylor range. Thus that proof applies with the updated parameters.
Since $(17+\tfrac12\log\tau)/\tau$ decreases, the displayed gains in
the introduction use only the two lower dimension endpoints.
Alternatively, the [earlier finite slit proof](../a15/slit.md) with
$\eta=100\rho$ gives $2.4730\cdot10^{-11}$ from $n\ge2\cdot10^{28}$,
since $mb^{5/2}\ge\log m$ there.

Run from the root with

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 8 venv/bin/python sprint/a26/check.py
~~~

This checks the scalar reductions in this note and the audit with exact
integer or rational bounds. After binary reduction, upper logarithms use
the first 25 positive terms of $2\operatorname{atanh}(t)$ for $0\le t\le1/3$
with upward rounding at each operation and a geometric tail. Lower bounds
use positive partial sums. The angle constants use Machin's formula and
the exponential series. The analytic proofs are not formally verified.
