# Audit of the weighted packet input

**Verdict.** I found no gap in the two-direction packet bound in
[Astra 04](../a04/packets.md) at commit 7d9d06c, including its variable-width
operator form. It holds for every integer $n=2m\ge2\cdot10^{24}$, including
odd dimensions, under $q\ge.6366$. This uses [Astra 15's explicit code
estimate](../a15/radial.md), [Astra 13's weighted identity](../a13/packets.md),
and the [lead packet argument](../lead/exponent/arc.md). The separate
half-strip claim in the last reference is asymptotic. The finite application
uses the unit circle directly and does not require that half-strip claim.

I also checked the [angular modification](../a04/angle.md) through
c266f4b. It is effective at the same dimension threshold. See the [new
cap argument](README.md) for lower ratios. The analytic steps below are
human-reviewed. [check.py](check.py) independently verifies the radial,
shift, derivative and interpolation constants with rational bounds.

## Real operator and overlaps

Use $K_z(x)=e^{-\pi z\|x\|^2}$ and let $A_z$ be its displacement matrix.
The defining real inequality for $M$ on nonnegative weights implies the
operator bound on complex vectors by entrywise domination of quadratic
forms and the Hermitian spectral theorem. For two copies, their mixed
bilinear form is bounded by the geometric mean of the unmixed forms,
by positivity of the Fourier transform. This works even for overlapping
copies and implies the mixed operator bound by duality. In the radial
tail argument put $y_i=X_i-p$, $v_i=K_{a/2}(y_i)$. Then
$$
 v^\top A_{a/2}v=\sum_{ij}v_i^2v_j^2 e^{\pi a\langle y_i,y_j\rangle}
 \ge \|v\|_2^4+\pi a\left\|\sum_i v_i^2y_i\right\|^2 .
$$
This gives the stated uniform shifted bound after cancellation.

For $z=a+ib$, $\rho=|z|$, $D=b/a$, define $\ell=(\rho-b)/a$.
Apply the packet definitions of the lead proof at $z/\rho$ to
$Y_i=\sqrt\rho X_i$. For $u$ complex and $v=A_z u$, multiply the
$F_j$ coefficient by $|v_j|^2$ and the $H_{ik}$ coefficient by
$\bar u_i u_k$. The width in the mixed integral is
$(D+\ell)/2=\rho/(2a)$ and the center is $(b/\rho)(Y_i-Y_k)$.
The phase is
$$
 \pi i b\big(\|X_i-X_j\|^2-\|X_k-X_j\|^2\big).
$$
The Fourier Gaussian contributes parameter $2a/\rho$ on the difference
between midpoint and $Y_j$. Completing the square and including the
$H$ coefficient gives parameter $\ell(1+b/\rho)/2=a/(2\rho)$
on $Y_i-Y_k$. Thus the remaining sum at each $j$ is
$\overline{v_j}v_j$, giving
$$
 \langle H,F\rangle=(2a/\rho)^m\|v\|_4^4,\qquad
 \|F\|^2=\ell^{-m}\langle |v|^2,A_{\rho/\ell}|v|^2\rangle
 \le 2M\ell^{-m}\|v\|_4^4
$$
when $\rho\ge1$. There is no sign choice involving $u$ after taking
absolute values in the $H$ norm.

Write $P=X_i-X_j$, $Q=X_k-X_l$, $V=X_i-X_k$, $W=X_j-X_l$,
$G=P-Q=V-W$, and $|x|_*^2=\pi\|x\|^2/m$. Denote
$$
 t=\rho/D,\quad L=\rho\ell,\quad C=\rho(D-1/D)/4 .
$$
The $H$ overlap gives $D^{-m}$ from the combined width, and Gaussian
parameters $\rho D/4$ on $G$ and $t$ on $(P+Q)/2$. The parallelogram
identity and the two packet coefficients therefore give the absolute
summand $D^{-m}|u_i u_j u_k u_l|e^{-mE}$ with
$$
 E=C|G|_*^2+\tfrac t2(|P|_*^2+|Q|_*^2)+\tfrac L2(|V|_*^2+|W|_*^2).
$$
These are precisely the scaled parameters in Astra 04.

## Uniform radial bounds

The upper-hemisphere lift of the ball of squared scaled radius $R$ has
pair distances at least the original distances. Normalizing gives an
$(n+1)$-dimensional spherical code with maximum off-diagonal cosine
at most $\max(0,1-q/(2R))$. For $R\le4$ this is below $.93$.
Here are details of the finite code estimate with $N=2m+1$.

* The Gegenbauer endpoint kernel $K_k$ in the [polynomial proof](../../weighted/README.md)
  reproduces evaluation at 1 for degree $\le k$ and is orthogonal to
  degrees $<k$ in $(1-t)d\mu(t)$. Thus it is the claimed Jacobi
  polynomial up to positive scaling. At its largest zero $s$,
  $K_k(t)/(t-s)$ reproduces evaluation at $s$ through degree $k-1$
  up to a positive constant, by orthogonality and $K'_k(s)>0$.
  The coefficients in the Jacobi basis $K_j$ are positive by interlacing.
  Their Gegenbauer coefficients are nonnegative by the addition formula.
  Hence $K_k(t)^2/(t-s)$ is positive definite with positive constant
  coefficient $K_k(1)/(1-s)$ by reproduction. Its off-diagonal sign
  holds for every code cosine $\le s<1$. Summation gives the code
  bound $K_k(1)$ without the later restriction $s<1/2$.
* For the [Sturm estimate](../../notes/jacobi-local.md), the monic
  degree-two polynomial has the stated positive root. Interlacing gives
  $s>0$ for $k\ge2$. The Jacobi differential equation has the coefficient
  $-(1+Nt)$ before the first derivative and eigenvalue $\lambda=k(k+N-1)$.
  Its derivative at $s$ gives
  $12(1-s^2)^2\sum_{r\ne s}(s-r)^{-2}
   =4(\lambda-N)(1-s^2)-(1+Ns)(1+(N+8)s)$.
  Eliminating the first derivative gives the numerator $Q(t)$ stated in
  the finite lemma. Substitution gives $Q(s)>0$, so $s<\xi$.
  With $d=\xi-s$, on $[s,s+2d/3]$ the transformed coefficient is
  at least $d(A_0\xi+B_0)/12$. Integrating against the sine of
  that frequency's square root up to its first positive zero proves
  the stated cubic bound by the endpoint Wronskian sign.
* Write $u=((1-c^2)^{-1/2}-1)/2$ for the target cosine $c$ and
  $\alpha=10^{-9}$. Taking $k=\lceil N(u+\alpha)\rceil$ gives
  $2\le k<N$ since $u<.87$. Then
  $\lambda\ge N^2(u(1+u)+\alpha)-N$ and
  $Q(c)\ge4N^2\alpha(1-c^2)-4N>\alpha N^2/2$.
  From $|Q'|\le20N^2$ we have $\xi-c>\alpha/50$.
  Since $A_0>N^2/2$ and $\pi^2<10$, the cube of the Sturm radius
  is at most $27000/(N^2\alpha)<(\alpha/50)^3$. Thus $s>c$.
  For $H(t)=(1+t)\log(1+t)-t\log t$, both binomials in $K_k(1)$
  are bounded by $\binom{N+k}k\le e^{NH(k/N)}$.
  The concavity increment $H(k/N)-H(u)\le H(2\alpha)$ and
  $H(2\alpha)<4.3\cdot10^{-8}$ give the stated extra $10^{-7}m$.

For $q\ge.6366$ one center at most has energy $\le.15$ at any fixed
observation point. Each cell $[l,R]$ in the two meshes thus contributes
at most $\exp(m(B(R)+10^{-7}-cl))$ for Gaussian parameter $c$,
where $B(R)=2H(u)$ at the lifted cosine. The script checks all 5,200
and 39,150 cells for the original $\kappa=1.118$, including across the
zero cosine cutoff. The tail above 4 at parameter $.75$ costs at most
$2M e^{-.09403m}$ after extraction. The remaining margins dominate
the logarithms of all cell counts. The earlier threshold $4.075$ at
$q\ge.636$ also works. In Astra 13's ratio calculation the lower bound
$(1+s)/(c(1+c))>2$ and $\log((1+s)/(1-s))>2$ hold through $c=.56$,
and the rate at $.72$ is below $.684$.

## Four corners and summation

Both $t,L$ lie in $(0,1]$ in the stated region. On $|G|_*^2\le.67$
the two terms after averaging $K_t(P),K_t(Q)$ agree by row exchange.
For fixed $i,j$, both Schur sums in $k,l$ are shifted radial sums
bounded by 2. Thus with $r_i^2=|u_i|^2\sum_k |u_k|^2 K_L(V)$,
$$
 2D^{-m}r^\top A_t r
 \le 4M(Dt)^{-m}\|r\|_2^2
 \le8M^2(\rho^2\ell)^{-m}\|u\|_4^4 .
$$
When $C\ge1$ the two-copy comparison works on the entire sum and costs
$2M$ in place of 2. No separation or mesh is needed in this case.

For the long part, averaging over $(A,B)$ gives $\mathbb E A=\mathbb E B=G/2$,
$\mathbb E\langle A,B\rangle=|G|^2/4$ in matching units by independence.
Expansion gives exactly $C_0=\kappa(1-\alpha-\beta+\alpha\beta/2)$.
The four-corner products and weights are

| $A$ | $B$ | weight |
|---|---|---|
| $P$ | $V$ | $\lvert u_j u_k\rvert^2$ |
| $-Q$ | $V$ | $\lvert u_i u_l\rvert^2$ |
| $P$ | $-W$ | $\lvert u_i u_l\rvert^2$ |
| $-Q$ | $-W$ | $\lvert u_j u_k\rvert^2$ |

Their geometric mean is $|u_i u_j u_k u_l|$. The row flip
$(i,j,k,l)\mapsto(k,l,i,j)$ and column flip
$(i,j,k,l)\mapsto(j,i,l,k)$ preserve $|G|$ and map the first
term to each of the others, with a possible common sign inside the
square. This includes coincident indices and zero weights. For the
first term, $G-\alpha P-\beta V$ depends on $X_l$ by translation,
and $l$ has no weight. After summing that index the remaining product
is bounded by pairing $A_{t'}|u|^2$ with $A_{L'}|u|^2$, costing
$4M^2(t'L')^{-m}\|u\|_4^4$. At small residual there is at most one $l$,
and the displacement lower bound gives $U>3$. Extracting $.9$ and
rescaling the two parameters by $.7$ costs less than $e^{-.18m}$
relative to the full product estimate.

At $D=3.96$, $\rho=1$, the logarithmic loss is below $.0933$ and
$C>C_0=.926143374$. Until $D=4.237$ the derivative is below $.03$
while $.67\,\partial_D C\ge.67/4$. The displacement denominator
is largest at the upper endpoint and below $.092$. Increasing $\rho$
improves these inequalities. In the curved extension at $D<3.96$
with $C\ge.92615$, both scaled $t,L$ increase from their baseline
values, so the cost and denominator bounds still hold. The short and
long estimates combine to give
$\|H\|^2\le16M^3(\rho^2\ell)^{-m}\|u\|_4^4$.

The angular variant changes $C_0$ by $-h/2$ and the triangle determinant
to $t'L'-h^2$. The Gaussian average for the cross term and translation
bounds are detailed in the [new proof](README.md). Independently
subdividing the lifted radial mesh gives 2,410 cells at margin $.09403$
for $\kappa=1.118048$. Even after $10^{-7}$ and $\log(2412)/m$ losses
the margin $.094025$ holds. The script checks the cost derivative and
the improved displacement denominator. This verifies the $3.9465$
threshold at the same finite $m$.

## Operator, diagonal and interpolation

Cauchy–Schwarz and cancellation for $v\ne0$ give
$$
 [2a\ell]^{m/2}\|A_z\|_{4\to4}\le32^{1/4}M.
$$
Since $A_z^\ast=\overline{A_z}$, its adjoint has the same $4\to4$
norm. The spectral radius bound on $A_z^\ast A_z$ proves the $2\to2$
claim. Applying it to a unit vector costs at most $3M$. Thus a finite
set jointly normalized in weights and scale, with $M=1$, has weighted
off-diagonal cost at most 4 on the unit-circle ray. Indeed
$2(1-b)=|z-i|^2<1$ there. This is uniform up to $a\downarrow0$.
For $Y_0=4.0222$, the midline formula gives
$D\ge Y_0-1/(4Y_0)>3.96$ as required.

In the older half-strip proof, the horizontal bounds follow from the
real and unit-circle estimates. On the left, the concavity chord for
$\sin(6y)$ gives $\sin(6y)\ge 2y\sin 3$ and $\sin 3>.14>1/4.4^2$.
The exponential multiplier has the negative real exponent shown there.
For fixed finite $N$, $N^2|w|^{-m}$ vanishes at the right. The estimate
on $d$ survives perturbations of $10^{-30}$ since $e^{-13\pi}>10^{-18}$.
Also $x=a/(a^2+d^2)>Y-.01$ from $a\le1/Y+10^{-30}$, $a>.07$ and
$d<10^{-13}$. The indicated exponential comparison gives the
$3d^2/(8R)$ saving with correct sign. At the upper height the saving
exceeds $10^{-35}$ per $m$. The original asymptotic deduction of the
bound for $M$ uses a separate fixed-gap exclusion. Violation implies a
nonnegative unit vector with $\sup t^m f_u(t)>e^{10^{-37}m}$ and
rescaling gives a gap above $2/\pi+10^{-38}$. Period averaging and
dominated convergence at fixed $z$ are valid since the real Gaussian
sum converges. Absorbing the factor 2 and removing the diagonal there
only assert an eventual bound. This step is absent in the effective
slit application.
