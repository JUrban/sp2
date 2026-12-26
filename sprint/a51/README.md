# Finite Laguerre packet audit
See also the [rescaled quartic correction](quartic.md), which reaches $2.089$ or $2.104$ with classical caps alone.

**Result.** Both unit-circle estimates in the [Laguerre packet proof](../a42/laguerre.md)
at commit `1d43c6b` hold for all integers $n=2m\ge 2\cdot10^{14}$,
including odd $n$. Thus if $|x|^2=(\pi/m)\|x\|^2$,
$|X_i-X_j|^2\ge .6366$ for $i\ne j$ and
$\|A_c\|_{2\to2}\le M(1+c^{-m})$ for all $c>0$, with $M\ge1$ and
$A_z(i,j)=\exp(-m z|X_i-X_j|^2)$, then
$$
 |z-i|^m \|A_z\|_{2\to2}\le 10M
 \qquad(|z|=1,\ \Re z,\Im z>0,\ \Im z/\Re z\ge D_0).
$$
Here $D_0=2.135$ with the classical spherical harmonic bound alone, and
$D_0=2.1215$ using also two finite orthogonal-group code bounds.
The [original uniform Sturm estimate](../a15/radial.md) does not give
this dimension range as written. The argument below bypasses the zero
estimate entirely. The main changes are the cap proofs, the spectral
width in the finite grid and an independent scalar check by concavity.

Run the directed Arb checks from the root with

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 11 venv/bin/python -B sprint/a51/check.py
~~~

## Classical codes at four angles

Write $N=n+1$, $q=.6366$, $w=30000$, $\epsilon=10^{-9}$,
$H(a)=(1+a)\log(1+a)-a\log a$. In $S^{N-1}$ the code size at
off-diagonal cosine $\le u=1-q/(2R)$ is at most
$\exp(m(1+\log R+e))$ at each of these pairs.

| $R$ | $e$ |
|---:|---:|
| .337 | .1003 |
| .40  | .03553 |
| .52  | .00898 |
| .583 | .00745 |

For clarity, let $G_i$ be the Gegenbauer polynomial in dimension $N$
normalized at $1$, $d_i$ the dimension of harmonics of degree $i$, and
$g_i=\sqrt{d_i}G_i$. By the spherical harmonic addition theorem each
$g_i(\langle x,y\rangle)$ is a positive semidefinite kernel and the
$g_i$ are orthonormal for the law of the first coordinate of the
uniform probability on $S^{N-1}$. In this basis multiplication by the
coordinate $t$ is tridiagonal with zero diagonal and edges
$$
 \beta_i=\sqrt{\frac{(i+1)(i+N-2)}{(2i+N)(2i+N-2)}}
 \qquad(i\leftrightarrow i+1)
$$
by the Gegenbauer recurrence. Put
$$
 a=\frac{(1-u^2)^{-1/2}-1}{2}+10^{-8},\qquad t_0=a-2\cdot10^{-10}.
$$
Use the last $w$ degrees through $\lfloor aN\rfloor$. On every
internal edge, both factors in the numerator divided by $N$ are at
least $t_0,1+t_0$ respectively, since $(w+2)/N<2\cdot10^{-10}$.
By [check.py](check.py),
$$
 2\cos(\pi/(w+1))\,\beta_i\ge
 2(1-5/w^2)\frac{\sqrt{t_0(1+t_0)}}{1+2a}>u+\epsilon.
$$
Write $v_i=\sin(\pi j/(w+1))$ on the interval with index $j$
starting at 1, and zero outside. Thus with $p=\sum_i v_i g_i$ the
polynomial $(t-u-\epsilon)p(t)$ has nonnegative coefficients in
the $g_i$ basis by the sine recurrence.

For a code of size $K$, sum $(t-u)p(t)^2$ over all ordered pairs.
The sum is at most $K(1-u)p(1)^2$. It is at least
$\epsilon K^2\sum_i v_i^2$ by positivity of the product of the
preceding kernel with $p$, and of $p^2-\sum_i v_i^2$. For the
latter, a feature map for $p^2$ may be centered by subtracting its
spherical average, since the integral in either argument is the
constant $\sum_i v_i^2$. Cauchy–Schwarz gives
$$
 K\le\epsilon^{-1}\sum_{i\text{ in interval}} d_i
 \le \epsilon^{-1}w\exp(NH(a)).
$$
The last inequality uses $d_i\le\binom{N+i}i$ and the binomial theorem.
The prefactor including $e^{H(a)}$ costs less than $e^{m\epsilon}$
and the script verifies $2H(a)+\epsilon<1+\log R+e$ in each case.

## The two additional caps

Use the finite proof in [three.md, §§1–3](../a26/three.md) at
$u=1-.6366197/(2R)$ with $r=1,3$ rows, retaining $w=30000$ and
$\epsilon=10^{-9}$. The $(a,b)$ in [check.py](check.py) are from
[the opposite-corner estimates](../a38/check.py). We include the
rescaling $\sigma=.6366/.6366197$ in the errors in this table.

| $R$ | $e$ | $r$ | certified spectral excess over $u$ |
|---:|---:|---:|---:|
| .65 | .00241 | 1 | $>1.96\cdot10^{-7}$ |
| .75 | .00036 | 3 | $>2.60\cdot10^{-9}$ |

Here are details on the use and audit of that finite proof.

* Take $\mu_i=\lfloor b_iN\rfloor$ and let $\lambda_i$ independently
  range over the last $w$ integers ending at $\lfloor a_iN\rfloor$.
  The script checks $a_i-b_i,b_i-a_{i+1},b_i-2b_{i+1}>\eta$ where
  applicable, and $b_r>5\cdot10^{-7}+\eta$, for $\eta=3.01\cdot10^{-10}$.
  Since $(2w+10)/N<\eta$, all required row gaps exceed 3, including
  the gap to row $r+1$ of weight 0. For the compressed Casimir
  proof the uncompressed eigenvalues are
  $\lambda_i-i+1,-\lambda_i-N+i+1,-r$ (the last once) and the
  compressed ones are $\mu_i-i,-\mu_i-N+i+1$. Indeed the vector
  product adds or removes a box in a positive row or adds a last
  row, and after compression only the reverse moves in the first
  $r$ rows survive branching. This also applies when $N$ is even,
  since all nonzero rows occur far below the ranks. The cofactor
  formula therefore gives the same residue products as in that proof.
* Divide the eigenvalues by $N$. Starting from
  $(a,-1-a,0)$ and $(b,-1-b)$ each absolute difference changes by
  less than $\eta$ on the entire grid. Subtract $\eta$ from every
  numerator factor and add it to every denominator factor, giving
  positive lower bounds $p_i^\pm$ in both orientations. The sine
  product vector bounds the symmetric grid eigenvalue below by
  $2(1-5/w^2)\sum_i\sqrt{p_i^+p_i^-}$, giving the last column.
  In the trace argument the Perron eigenvalue of the directed
  matrix dominates this symmetric eigenvalue by arithmetic averaging
  of the reversed edges with Perron ratios. The edge blocks give
  an isometry by orthogonality of inequivalent tensor summands in
  each output component and the left Perron equation on each input.
  Thus (2) of [three.md](../a26/three.md) applies with $\epsilon$.
* The Weyl dimension bounds remain
  $\dim V_\lambda\le e^{N\sum_i H(a_i)}$ and
  $\dim E_\mu\ge e^{N\sum_i H(b_i)-72}/(8(2N)^3)$.
  In the product of harmonic dimensions each lower-row pair
  correction is at least $1/2$ because $\mu_i\ge2\mu_j$ for $i<j$.
  Each denominator harmonic dimension dominates
  $\binom{N-2i-1+\mu_i}{\mu_i}$, whose binomial mass at the
  mode gives an entropy exponent at least
  $(N-2i-1)H(b_i-1/N)\ge NH(b_i)-24$ and a divisor at most $2N$.
  Here $H(b_i)<1$, $H'(5\cdot10^{-7})<15$.
  The offset $N-2m=1$, the dimension factors, $w^r$ and
  $\epsilon^{-1}$ cost at most $10^{80}N^3< e^{\epsilon m}$.
  The script checks
  $2\sum_i(H(a_i)-H(b_i))+\epsilon-\log\sigma<1+\log R+e$.

Consequently any ball of squared scaled radius $\sigma R$ contains
at most $\exp(m(1+\log(\sigma R)+e))$ points by hemisphere lift.
The classical rows have this same statement with $\sigma=1$.
For any $y\ge R$ lift the ball of squared radius $y$ and take a
uniformly oriented cap of cosine $d=\sqrt{1-\sigma R/y}$. Its
probability is at least
$\tfrac12\int_d^1 t(1-t^2)^{m-1}dt=(\sigma R/y)^m/(4m)$, and
it projects into a ball of squared radius $\sigma R$. Averaging gives
$$
 N_p(y)\le 4m\exp(m(1+\log y+e))\qquad(y\ge R)
$$
at every row and center $p$. At $.337$ the direct bound is
$N_p(.337)<e^{.013m}$.

## Audit of the Laguerre estimates and identities

Use the notation of [the spectral distribution](../a42/laguerre.md#the-spectral-distribution).
Here $D=\Im z/\Re z$, $\ell=\sqrt{1+D^2}-D$,
$c=(D_0-1)/2$, $\delta=(D-D_0)/2\ge0$, $k=\lfloor .999999m\rfloor$,
$\alpha=k/m$, $s=c/(1+\alpha)$. At the new cutoff
$.999998<\alpha\le.999999$, so in particular $m-k\ge10^8$.
Polar integration reduces the two density normalizations to gamma
integrals. For $p_c^2/p$, the residual exponential has positive rate
$(1-\alpha)/c$ in $\pi\|y\|^2$. The Stirling upper and lower
bounds with log error in $[0,1/(12x)]$ give
$$
 \int p_c^2/p\le (1-\alpha^2)^{-1/2}
 \exp(1/(6m(1-\alpha)))<1000,
 \quad
 \frac{\Gamma(m+k)e^{-mH(\alpha)}}{\Gamma(m)\Gamma(k+1)}
 \ge \frac{\exp(-1/(6m\alpha))}{\sqrt{4\pi m}}>1/m.
$$
The second bound uses $\Gamma(k+1)=k\Gamma(k)$ and
$\alpha(1+\alpha)\le2$. The endpoint checks are in the script and
the inequalities improve as $m$ increases using the same fixed bounds
on $\alpha$.

The Fourier coefficient identity for $\psi$ follows by differentiating
a Gaussian of complex width $(1-z)/s$ inside $|z|<1$.
At Cauchy radius $r$ the only terms depending on $d=|1-z|^2$ in
the exponent per $m$ are
$-\frac12\log d-(1-r^2)sR/(2d)$ for $R=|v|^2$.
They increase up to $d=(1-r^2)sR$ and decrease thereafter, with
monotone decrease at $R=0$. At $r=\alpha/(1+\alpha)$ this critical
value is at most $(1-r)^2$ for $R\le.45$, since $3c\cdot .45<1$.
Evaluation at $d=(1-r)^2$ gives $|\psi|\le m e^{-mcR}$.
For $r^2=\alpha/(1+\alpha)$ evaluation at the unconstrained maximum
for $R>0$ gives exponent
$-(1+sR+\log(cR)+\alpha\log(1+1/\alpha))/2$.
The derivative of $x\log(1+1/x)$ is positive and below $.7$ for
$.999998\le x\le1$, so $s\ge c/2$ gives precisely (2) there.
Also $|\psi|\le1$ by normalization.

In [the packet identities](../a42/laguerre.md#packet-identities) take
the Gaussian feature map $e_w$ in a probability $L^2$ space by Fourier
phases (constant at $\delta=0$). This is continuous, and the density
bounds give square integrability. With the convention linear in the
first slot the mixed $y$ and feature factors give
$K_{c+\delta}(x-V)$. Write $a=\Re z$, $b=\Im z$, $V=X_i-X_k$,
$T=(X_i+X_k)/2-X_j$. Completing the $x$ integral gives
$$
 (2a)^m K_{\ell/2+D\ell/(2(D+\ell))}(V)
 K_{2a}(T)\exp(2\pi i b\langle T,V\rangle)
 =(2a)^m \overline{A_z(i,j)}A_z(k,j),
$$
since $D+\ell=1/a$, $D/(D+\ell)=b$ and
$\ell(1+b)=a$. Summing gives $(2a)^m\|A_z u\|_4^4$.
For $F$, the Gram matrix is $\ell^{-m} A_{1/\ell}\int p_c^2/p$,
giving the factor $2000 M\ell^{-m}$ on $\|A_z u\|_4^4$.
For $H$ use $P=X_i-X_j$, $G=X_i-X_j-X_k+X_l$.
The $x$ integral before its two coefficients gives in modulus
$K_{1/4}(G)K_1(P-G/2)$ and the other variables give
$|\psi(G)|K_\delta(G)$. Thus the remaining cost is the sum of
$|u_i u_j u_k u_l||\psi(G)|e^{-m E_\delta}$ with
$$
 E_C=C|G|^2+\tfrac12(|P|^2+|G-P|^2)+\tfrac\ell2(|V|^2+|G-V|^2).
$$

For $|G|^2\le.45$ the Schur cost on $k,l$ at fixed $i,j$ is at
most $1+e^{-.009m}$. Indeed a ball of squared radius $.15$ has at
most one point. From $.15$ to $.337$ use $N_p(.337)<e^{.013m}$.
For the remaining intervals $.337,.40,.45$, partial summation on
any $[x,Y]$ with a cap error $e$ at $x$ gives
$$
 \sum_{x\le |X_l-p|^2\le Y}K_\lambda(X_l-p)\le
 4m(1+m\lambda Y)
 \exp\left(m\sup_{x\le y\le Y}(1+e+\log y-\lambda y)\right).
$$
This follows by bounding the terminal term and integrating
$m\lambda e^{-m\lambda y}N_p(y)$. With $\lambda=.56<c$ the
supremum is at $Y$ and below $-.01$ for both intervals. This
absorbs also the extra factor $m$ from (2).

To apply Schur, replace the geometric mean of the two width-1
factors by their arithmetic mean, then exchange the two rows,
which changes $G$ to $-G$. This leaves the bound
$(1+e^{-.009m})r^\top A_1 r$, where
$r_i^2=|u_i|^2\sum_k |u_k|^2 K_\ell(X_i-X_k)$.
It costs at most $3M^2\ell^{-m}\|u\|_4^4$ since $\ell<.225$.
For the full array with exponent $E_C$ alone, the matrix in $k,l$
is a translated Gaussian of norm at most
$2M\min(C,1)^{-m}$ by the positive semidefinite Gram matrix on two
copies, one translated. This gives
$8M^3\min(C,1)^{-m}\ell^{-m}\|u\|_4^4$.

## Long part and independent radial verification

For $t>0$ take $C=\delta+c/4+t$ and sum $e^{-mE_C}$ with the
absolute weights above on $|G|^2>.45$, denoting the result by $S(t)$.
The identity
$\int_0^\infty t^{m/2} e^{-mtR}\,dt/t=\Gamma(m/2)/(mR)^{m/2}$
and $(m/(2e))^{m/2}/\Gamma(m/2)\le m$ give the bound
$$
 m^2e^{10^{-6}m}\int_0^\infty (t/c)^{m/2} S(t)\,dt/t.
$$
Measure the integrand before $dt/t$ in units of
$M^3\ell^{-m}\|u\|_4^4$. At $0<t\le.001$ the full array gives
$8(.31)^m(t/.001)^{m/2}$ by the scalar check. At $t\ge4$ retain
$C=1$ and extract $e^{-.45m(t-1)}$. The resulting exponent per $m$
is below $-.35$ at 4 and its derivative is at most $-.325$.

In the middle interval use
$h=C+(1+\ell)/4$, $\kappa=h+(1+\ell)/4$.
Averaging the absolute weights to $|u_j u_k|^2$ by row exchange
and completing the square gives
$$
 E_C=U+\kappa|R_l|^2,\qquad
 U=|P|^2+\ell|V|^2-|P+\ell V|^2/(4\kappa),\qquad
 R_l=G-(P+\ell V)/(2\kappa).
$$
The half turn preserves the full exponent and weights, and
$R_l$ and the turned residual average to $(h/\kappa)G$.
A factor two therefore permits retaining $|R_l|^2\ge.45(h/\kappa)^2$
before dropping the condition on $G$. For the sum over $i,j,k$
of $e^{-mU}|u_j u_k|^2$, the matrix $B$ of $U$ on $(-P,V)$ is a
rank-one subtraction from $\operatorname{diag}(1,\ell)$ with
determinant $\ell h/\kappa$, hence $0\prec B\preceq I$. For
$Z=(-P,V)$ in ordinary coordinates write
$$
 e^{-\pi Z^\top BZ}=
 \mathbb E\left[e^{-\pi\|Z-W\|^2}e^{\pi\|W\|^2}\right],\qquad
 W=(I-B)^{1/2}g
$$
where $g$ has density $e^{-\pi\|g\|^2}$ in dimension $2n$ and
the matrices act on the two blocks. Each of the two translated
unit Gaussian operators costs $2M$, leaving
$\mathbb E e^{\pi\|W\|^2}=(\det B)^{-m}$ and the endpoint
factor $\|u\|_4^4$. Thus we need only bound
$$
 (t/c)^{m/2}(\kappa/h)^m
 \sum_{|X_l-p|^2\ge.45(h/\kappa)^2}K_\kappa(X_l-p)
 \le e^{-1.5\cdot10^{-6}m}
$$
uniformly in $p$. Increasing $D$ increases both $h,\kappa$ and
decreases $\kappa/h$, so use $D=D_0$. Write $h=h_0+t$,
$\kappa=k_0+t$, with $h_0=(1+\ell+c)/4$, $k_0=h_0+(1+\ell)/4$.
Define
$$
 B_0(t)=\tfrac12\log(t/c)+\log(\kappa/h).
$$
For squared radii up to $.337$ the exponent per $m$ is at most
$B_0(t)+.013-.45 h^2/\kappa$. For each finite interval ending at
$Y$ with preceding cap error $e$, the partial summation bound
has exponent apart from polynomial factors at most
$$
 \begin{cases}
 B_0(t)+1+e+\log Y-\kappa Y,&\kappa Y\le1,\\
 \tfrac12\log(t/c)-\log h+e,&\kappa Y\ge1 .
 \end{cases}
$$
Here $Y(h_0+k_0)<1$ for every such $Y$, so the second case starts
at $t=1/Y-k_0>h_0$, beyond the maximum at $t=h_0$. Its value is
at most that of the first formula at the transition.

The first formulas are concave. Indeed
$t^2 B_0''=-1/2+(t/h)^2-(t/\kappa)^2<0$, since
$t/h-t/\kappa\le(k_0-h_0)/(4h_0)<1/4$ and the sum of those two
ratios is below 2. Also $h^2/\kappa$ is convex. For any one of these
concave functions $f$, the tangent upper bound
$f(p)+4|f'(p)|$ holds on $0<t\le4$ at every $0<p\le4$.
The script chooses $p$ by bisection and checks this upper bound
directly, independently of bisection accuracy. The resulting bounds
are $-.03$ for the first range and $-.0002$ for all finite cap
intervals. On the final infinite interval the cap integral enlarged
to all positive integration radii gives a prefactor $4m(2m+2)$,
using $\int_0^\infty m e^{m(1+\log v-v)}dv\le2m+2$
by the derivative bound on $v\ge2$. The exponent is at most
$-\tfrac12\log(4ch_0)+e$. The savings are greater than
$.00042535$ and $.0000028092$ at $2.135$ and $2.1215$ respectively.

All polynomial costs in this radial bound together are below
$10^9m^5<e^{10^{-7}m}$ since $\kappa<5$. This proves the claimed
radial bound. The resulting middle integrand costs at most
$8e^{-1.5\cdot10^{-6}m}$ in the indicated units. Integration on
the three ranges multiplies their respective endpoint bounds by
at most $2/m,\log(4000),1/(4\cdot .325m)$.
Even after $m^2 e^{10^{-6}m}$ the total is below one unit.
Thus $\|H\|^2\le4M^3\ell^{-m}\|u\|_4^4$.
Cauchy–Schwarz in the mixed identity gives the claimed estimate
in $4\to4$ with $8000^{1/4}<10$ by $2a\ell=|z-i|^2$.
Since $A_z^*=\overline{A_z}$, the spectral radius of $A_z^* A_z$
is at most $\|A_z\|_{4\to4}^2$, proving the result.

## Sharper thresholds using the same packet

The proof above and [check.py](check.py) also give three variants.
In each case use the classical rows through $.52$. Every new
nonclassical cap uses the same $w,\eta,\epsilon,\sigma$ and the
same dimension and residue estimates, with its own vectors specified
in the script.

| $D_0$ | subsequent cap inputs | final saving above $2\cdot10^{-6}$ |
|---:|---|---:|
| 2.13424 | classical $.583$ | $>2.33\cdot10^{-6}$ |
| 2.12471 | one row at $.6920375$, error $.00215$ | $>3.69\cdot10^{-6}$ |
| 2.12112 | $.65,.75$ and five more three-row caps below | $>2.93\cdot10^{-7}$ |

The one-row variant takes $(a,b)=(.10565,.005)$ from
[the path proof](../a26/README.md#4-one-row-cap-estimate). The
additional three-row caps are as follows.

| $R$ | $e$ |
|---:|---:|
| .80 | .000206 |
| .82 | .000167 |
| .828 | .000154 |
| .831 | .0001495 |
| .832 | .000148 |

For $D_0=2.12112$ the finite cap intervals now use the same upper
bound $-2\cdot10^{-6}$ as the infinite interval. The tangent tests
remain valid since $Y(h_0+k_0)<1$ even at $.832$, and all the radial
prefactors together are still below $10^9m^5$. Thus the bound on
the middle integrand and the rest of the proof apply without change.
