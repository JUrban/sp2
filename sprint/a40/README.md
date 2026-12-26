# Independent audit of the three-row Gaussian estimate

I checked [the cap proof](../a26/three.md) through `0166a9e`, its
[packet argument](../a26/README.md) and the [gamma conversion](../a32/improvements.md)
through `1673497`. The two threshold pairs work, including
$q\ge .6366197$, $D\ge3.87318$, $1\le |z|\le D$ from $m=n/2\ge10^{24}$.
The argument applies equally to odd and even $n$. I found no flaw
affecting the claimed bound. The only minor exception to a general
auxiliary proof is the one-vertex grid discussed below.

The checks are analytic with separate interval computations in
[packet.py](packet.py). Run from the repository root with

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 2 venv/bin/python -B sprint/a40/packet.py
~~~

## Tensor calculation

Write $N=n+1$ and $r=\lfloor N/2\rfloor$. Use complex representations
and the trace inner product on multiplicity spaces divided by the
dimension of the source. These are tensor weights of $SO(N)$ with many
trailing zeros. In particular, even in type D the last coordinate is
zero and there is no pair of representations to separate by a sign.

I used the following consequences of standard highest-weight theory.

1. For a tensor weight $a$ with at most four rows the alternating
   numerator of the character is the determinant of
   $t_j^{a_i+\rho_i}\mp t_j^{-a_i-\rho_i}$, with minus for odd
   dimension, plus for even dimension and $\rho_i=N/2-i$. A common
   factor of two cancels for even dimension. Multiplying by the
   vector character shifts a row by either sign. Shifts in the
   zero tail vanish by repeated rows except the first zero's upward
   shift and the very last downward shift. The latter either repeats
   the penultimate row in type D or cancels the extra character term
   in type B. Thus with three long separated rows there are six shifts
   and the new fourth row. This calculation works in either parity.
2. Downward branching gives one copy for every interlacing weight.
   In the odd-to-even direction, with exponents $a_i+r-i+1/2$,
   sum the even rows from $a_{i+1}$ to $a_i$. Multiplying columns by
   $t^{1/2}-t^{-1/2}$ gives consecutive differences of the original
   rows and twice the last row. In the even-to-odd direction set one
   variable to 1, difference consecutive rows and expand on that
   column. Dividing the remaining columns by the same factor gives
   the sum over interlacing odd rows. In each calculation divide by
   the same calculation with weight zero. This also covers a target
   rank one less than the source.
3. For the basis $L_{ab}$ in the cap proof, the invariant form is
   $-\operatorname{tr}(XY)/2$ on the real algebra and the standard
   rotation generators of the torus are orthonormal. The highest
   weight Casimir formula gives $C_N(a)=\sum_i a_i(a_i+N-2i)$,
   agreeing with $N-1$ on vectors.

On $E_\mu$-multiplicity spaces in $\mathbb C^N\otimes V_\lambda$,
the cross term of the tensor Casimir has spectrum
$$
 \frac12\{C_N(\nu)-C_N(\lambda)-(N-1)\}
 =\begin{cases}
 \lambda_i-i+1 & \nu=\lambda+e_i,\\
 -\lambda_i-N+i+1&\nu=\lambda-e_i,\\
 -3 & \nu=\lambda+e_4 .
 \end{cases}
$$
In the first two lines $1\le i\le3$. All seven contain $E_\mu$ by
branching. On deleting the unit vector corresponding to
$e\otimes\phi_\lambda$, compression discards all terms $L_{aN}$
since they map $e^\perp$ to the normal line. For $K=SO(N-1)$
each summand $E_\tau$ of the restriction contributes when the
vector times $E_\mu$ contains it, by self-duality of the vector.
There is no fourth row in $\tau$ by interlacing with $\lambda$.
The compressed spectrum is therefore
$$
 \frac12\{C_{N-1}(\mu)-C_{N-1}(\tau)-(N-2)\}
 =\begin{cases}
 \mu_i-i & \tau=\mu-e_i,\\
 -\mu_i-N+i+1&\tau=\mu+e_i .
 \end{cases}
$$
In decreasing order the entries are
$d_1^+,r_1^+,d_2^+,r_2^+,d_3^+,r_3^+,d_0,r_3^-,d_3^-,r_2^-,d_2^-,r_1^-,d_1^-$.
The cofactor for the deleted row and column of the resolvent thus
has positive residues. Their interpretation as squared norms follows
by expanding the resolvent in orthogonal spectral projections.
In particular no uncomputed reduced matrix element or multiplicity
factor is required. Each directed edge embedding can be phased
independently, as there is no use of its reverse as its adjoint.

## Trace and entropy

Let $w$ be the positive left Perron vector of $p$ and $q_P$ its root.
For the positive top eigenvector $v$ of the symmetric matrix $B$,
pairing directed edges in $q_P\sum v_i^2$ gives $q_P\ge\lambda_{\max}(B)$
by ordinary AM–GM. Orthogonality of inequivalent tensor submodules for
fixed source weight and the left eigenvector identity give $U^*U=I$.
The coefficient of $\phi_{\nu,x}$ in $U^*(x\otimes\Psi_x)$ is exactly
$$
 \frac{\sum_\lambda p_{\lambda\nu}w_\lambda}
 {\sqrt{q_P w_\nu\sum_\lambda w_\lambda}}
 =\sqrt{q_P w_\nu/\sum_\lambda w_\lambda}.
$$
Equivariance gives this at every $x$ for any common choice of rotation
for its blocks. Right multiplication by $\Psi_x^*$ and summation
justify the Hilbert–Schmidt comparison. Trace products of orthogonal
projections are nonnegative, so with $d=\dim E_\mu$, $k$ points and
$V=\oplus V_\lambda$ one gets
$(1-s)kd\ge(q_P-s)(kd)^2/\dim V$. A one-vertex grid has $q_P=0$,
so in that vacuous or negative-$s$ case replace the contraction step
by nonnegativity of the first squared norm. All actual intervals have
many vertices and $s>0$.

For the dimensions, in the Weyl product set all later rows to zero
successively for each initial index $i$. The resulting product is
$\prod_i h_{\xi_i}(N-2i+2)$ for the source, likewise with $N-1$ for
the target. Each required pair correction is $1-A_j/(A_i+\rho_i^2-\rho_j^2)$
with $A_j=\xi_j^2+2\rho_j\xi_j$. It lies in $[1/2,1]$ for the target
because $\mu_i\ge2\mu_j$. For $h_j(d)$ the harmonic dimension formula
gives the lower binomial $\binom{d+j-2}j$ and the upper $\binom{d+j}j$.
For the lower estimate put $l=N-2i-1$, $j=\lfloor b_iN\rfloor$.
The modal binomial mass at parameter $j/(l+j)$ is at least $1/(2N)$.
The exponent satisfies
$$
 l H(j/l)\ge (N-7)H(b_i-1/N)\ge N H(b_i)-7 H(b_i)-15 .
$$
For the upper estimate use $d\le N$ and monotonicity of $H$.
This verifies the powers, offsets, and $72$ exponent allowance.

The interval script computes **signed** cofactor residues with
independent radii $5.1\cdot10^{-15}$ on each scaled spectral value.
This covers every floor, location and reverse edge. It even covers
the separate $10^{-14}$ difference allowances, since interval
operations overestimate each factor independently. The following
lower bounds summarize the calculation. The last column subtracts
$10^{-9}$ for the entire entropy overhead.

| Cap $R$ | Spectral bound minus $s$ | $1+\log R+\delta-2\sum(H(a_i)-H(b_i))-10^{-9}$ |
|---:|---:|---:|
| .750 | $6.74\cdot10^{-8}$ | $3.28\cdot10^{-5}$ |
| .880 | $4.49\cdot10^{-8}$ | $9.62\cdot10^{-7}$ |
| .901 | $5.00\cdot10^{-8}$ | $3.23\cdot10^{-7}$ |
| .907 | $4.21\cdot10^{-8}$ | $8.03\cdot10^{-8}$ |

## Original classical input

I also checked the cited [finite Jacobi bound](../a15/radial.md).
In the [polynomial argument](../../weighted/README.md) the restriction
$s<1/2$ is immaterial for the code estimate itself. For the largest
zero $s$ of the endpoint kernel $K_k$, the polynomial $K_k(t)/(t-s)$
is a positive multiple of the lower-degree reproducing kernel at $s$
for $(1-t)d\mu$, by evaluation at $s$ and orthogonality. Interlacing
makes its coefficients in the $K_j$ basis positive, hence its
Gegenbauer coefficients are nonnegative. The Schur product theorem
applies to $K_k^2/(t-s)$. Its mean is $K_k(1)/(1-s)$ by reproduction,
so the diagonal-to-mean ratio is $K_k(1)$ as claimed.

In the [Sturm argument](../../notes/jacobi-local.md), eliminating the
first derivative gives the numerator
$Q=4\lambda+2N-1-(2N-4)t-(4\lambda+N^2-2N)t^2$.
Differentiating the original equation once at the largest zero gives
$Q(s)=12(1-s^2)^2 S_2+6N(1-s^2)+12s(1+Ns)>0$, with $S_2$ the
sum of squared inverse root gaps. If $\xi$ is the positive zero of
$Q$ and $d=\xi-s$, the first $2d/3$ after $s$ has coefficient at least
$d(A_0\xi+B_0)/12$ in the transformed equation. Integrating the
Wronskian against the sine of the square root of that constant
frequency coefficient precludes reaching the sine's next zero.
This gives $d^3<27\pi^2/(A_0\xi+B_0)$. For the target cosine
$z\le.93$ the estimates $Q(z)>10^{-9}N^2/2$ and $|Q'|<20N^2$ on
$[0,1]$ imply $\xi-z>10^{-9}/50$. The cubic bound gives
$d^3<27000/(10^{-9}N^2)<(10^{-9}/50)^3$.
The remaining entropy overhead follows by concavity as below,
using $2\cdot10^{-9}$ for the upward degree rounding.

## Independent replacement for the classical finite bound

One can dispense with Jacobi zero and Sturm estimates for all the
remaining small-radius inputs. Use the same trace lemma with trivial
$K$-type and one nonzero row $i$. Of the three summands in the
tensor product, only degrees $i\pm1$ contain a trivial $K$-type.
Compression has a single eigenvalue $-(N-2)$ coming from the $K$ vector.
Thus
$$
 p^+_i=\frac{i+N-2}{2i+N-2},\quad
 p^-_i=\frac i{2i+N-2},\quad
 B_{i,i+1}^2=\frac{(i+N-2)(i+1)}{(2i+N-2)(2i+N)} .
$$
For $0\le s\le .93$, let $u=((1-s^2)^{-1/2}-1)/2$,
$g(t)=2\sqrt{t(1+t)}/(1+2t)$, $a=10^{-9}$, and use the last
$W=10^6$ integers up to $\lfloor (u+a)N\rfloor$.
Here $g(u)=s$, $u+a<.87$, and $g'(t)> .1$ for $0<t\le.87$.
For every edge $t=(i-2)/N>u+a/2$, and
$$
 2B_{i,i+1}\ge\frac{g(t)}{1+4/N}.
$$
The sine trial vector thus gives a spectral gap over $s$ of at least
$.1a/2-5/W^2-4/N>10^{-11}$. The trace bound is at most
$10^{11}W\exp(N H(u+a))$. Concavity gives
$H(u+a)\le H(u)+H(a)$, so the resulting bound is
$\exp(m(2H(u)+10^{-7}))$ for all stated dimensions.
For the earlier nontrivial one-row input the same cofactor calculation
has full spectrum $i,-i-N+2,-1$ and compressed spectrum
$J-1,-J-N+2$. Multiplication of the opposite edge residues gives
the stated path entry in the packet argument. Both one-row tests
are included in the script.

## Gaussian part of the proof

In scaled squared distance $|x|_*^2=\pi\|x\|^2/m$, lift the ball of
squared radius $y$ to its upper hemisphere in one higher dimension.
Pairwise distances can only increase. In a cap with axis coordinate
at least $d=\sqrt{1-R'/y}$, all points lie within squared distance
$R'$ from $\sqrt y\,d$ times the axis. Orthogonal projection sends
them back to the original points, still in a ball of squared radius
$R'$. For $R'=Rg/q_*$ the cosine bound after a fresh lift at that
radius is $1-q_* /(2R)$ since $q\ge g$. The cap probability is at
least $(R'/y)^m/(4m)$, by the coordinate density proportional to
$(1-z^2)^{m-1}$, with normalization at least $1/2$, and the extra
factor $z\le1$ in the integral. The resulting bound is uniform over
arbitrary centers and costs exactly $\gamma=\log(q_*/g)$ per $m$
in addition to the cap's $\delta$.

The radius range $[.09,.75]$ follows from the one-row lemma and all
6,600 cells in the script. Its total contribution at
$\kappa_0\ge1.0963$ is at most
$6600\exp(m(-.094+10^{-7}))\le e^{-.092m}$.
For $C>.90$ the subrange $[.15,.65]$ costs at most
$5000\exp(m(-.01\cdot.15+10^{-7}))<1$. The dropped inner ball
contains at most one point. There is no gap between the mesh and the
first cap interval since $g\le q_*$. For an interval $[x,y]$, expand
$e^{-m\kappa_0 z}$ as its value at $y$ plus the integral of
$m\kappa_0 e^{-m\kappa_0 t}$ from $z$ to $y$. Interchange summation
and integration and apply the counting bound for radii at least $x$.
This gives a prefactor at most $4m(1+2m)$ times
$$
 \kappa_0^{-m}\exp\big(m(\delta+\gamma-I(1.0964 R_{\rm next}))\big)
$$
by monotonicity of $I$ below 1. In the last unbounded interval the
integral of $m e^{-mI(z)}$ over the positive axis is at most $2m+2$
by the slope beyond 2. Thus the four intervals combined cost at most
$(c_0/\kappa_0)^m$. The smallest certified margins of
$\log c_0-\gamma-.0000473$ are above $3.01\cdot10^{-7}$ at $3.87318$
and above $8.22\cdot10^{-7}$ at $3.87331$. This absorbs the
$100m^2$ prefactor. The ratio $c/\kappa$ increases with $D$ and is
independent of $\rho$, while $\kappa$ increases in each parameter.
Since $\log(\kappa_0/c_0)<.092$, the residual estimate (7) follows
uniformly.

I checked the following operator steps directly against the
[packet definitions](../lead/exponent/arc.md).

* Entrywise domination of quadratic forms gives the real Gaussian
  operator estimate for complex weights. On the union of two translated
  copies positivity follows from Fourier inversion and does not
  require joint separation. Cauchy–Schwarz bounds the mixed block by
  the same constant. This works for every shift in the triangle
  integral.
* In the arc notation replace $X_i$ by $Y_i=\sqrt\rho X_i$,
  use coefficient $|v_j|^2$ in $F$ and $\bar u_i u_k$ times the
  Gaussian coefficient in $H$. Here $v=A_z u$. With the product
  $H\overline F$ the phase is
  $\pi i b(\|X_i-X_j\|^2-\|X_k-X_j\|^2)$.
  The combined width $(D+\ell)/2=\rho/(2a)$ and
  $\ell(1+b/\rho)=a/\rho$ give
  $(2a/\rho)^m\sum_j |v_j|^4$ after integration.
  The $F$-norm uses parameter $\rho/\ell\ge1$.
  In the $H$-norm the difference displacement contributes
  $\rho D|G|_*^2/4$ and the midpoint contributes
  $t|P-G/2|_*^2$. After the packet coefficients are included the
  exponent is precisely
  $c|G|_*^2+t|P-G/2|_*^2+L|V-G/2|_*^2$.
* For short $G$, AM–GM on the pair of $t$ factors, followed by
  row exchange, leaves one factor $K_t(P)$. The truncated kernel in
  $k,l$ has row and column sums at most two for each $i,j$.
  The $L$ factors separate into $k$ and $l$ vectors.
  Schur's estimate and the real bounds at $t,L$ therefore give
  cost $8M^2(DtL)^{-m}\|u\|_4^4$.
* For long $G$, row exchange first identifies the two AM–GM
  terms of the weights. This must precede the split in the residual,
  which is not row invariant. In the chosen term, $l$ is unweighted.
  Completing the square gives $E=U+\kappa|R|_*^2$ with quadratic
  determinant $tL c/\kappa$. The auxiliary Gaussian integral
  linearizes $h|P+V|_*^2$. The two shifted real parameters
  $d=t'+h$, $e=L'+h$ are at most $t$, and
  $de-h(d+e)=tL c/\kappa>0$. Hence the remaining integral converges
  and exactly restores the triangle determinant factor. The large
  residual sum cancels its extra $(\kappa/c)^m$, at cost $8$ in
  the same units. If $|R|_*^2<.09$ there is at most one $l$ and
  $U\ge c(t|P|_*^2+L|V|_*^2)/\kappa$. Consequently
  $|G-R|_*^2\le(t+L)U/(4\kappa c)<.089U$,
  forcing $U>2.87$. The extraction at $.3$ and determinant scaling
  at $.7$ cost at most $4$ in the same units.
* Since $DtL=\rho^2\ell$, Cauchy–Schwarz followed by cancellation
  for $v\ne0$ gives
  $(2a\ell)^{m/2}\|v\|_4\le40^{1/4}M^{3/4}\|u\|_4$.
  The adjoint of the complex symmetric matrix is its entrywise
  conjugate and has the same $4\to4$ norm. The spectral radius
  inequality for $A_z^* A_z$ proves the $2\to2$ bound with $3M$.

See [conversion.md](conversion.md) for the crossing, gamma and
density checks, including explicit values at the two dimension
endpoints.

## Optional tighter parameters

The cap argument as written has enough slack to prove the same
operator estimate at $D\ge3.8731785$ for $q\ge .6366197$.
Only the following numbers need adjustment.

* In the last row $R=.907$ replace $\delta=.0000473$ by
  $.00004723$. The last entropy margin in the table above exceeds
  $7\cdot10^{-8}$ with the original $10^{-9}$ overhead still charged.
* In the three bounded intervals the quantities
  $\delta-I(1.0964 R_{\rm next})$ are already below $.00004723$.
  At this new $D$, $1.0963<\kappa_0<1.0964$ and
  $\log c_0-.00004723>8.17\cdot10^{-9}$. The prefactor $100m^2$
  costs less than $10^{-9}$ per $m$. All other packet margins
  above persist. Here $\gamma=0$.
* In [the conversion](conversion.md) set $Y_0=3.9365497$ and
  $c=.31824227$. The midline ratio is above $3.87317852$,
  the bank allowance exceeds $c$ by $4.77\cdot10^{-9}$, and
  $3.6229895\cdot10^{-11}<b<3.6229896\cdot10^{-11}$.
  All other conversion inequalities apply with the same formulas.

This gives the following downward-rounded additions in bits per
dimension above $\tfrac12\log_2(2\pi/e)$.

| Range | Addition in units $10^{-11}$ |
|---|---:|
| $n\ge2\cdot10^{24}$ | 2.59820879 |
| $n\ge10^{27}$ | 2.61327787 |
| $\liminf_{n\to\infty}$ | 2.61332046 |

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 2 venv/bin/python -B sprint/a40/packet.py
taskset -c 2 venv/bin/python -B sprint/a40/conversion.py --sharper
~~~
