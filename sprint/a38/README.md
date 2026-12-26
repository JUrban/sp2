# Independent audit of the five-point packet estimate

I found no gap in [Astra 14's one-row estimate](../a14/one_row.md)
at commit cd2bd05 or its [correlated](../a14/correlate.md) and
[uncorrelated](../a14/duplicate.md) predecessors. In particular for
$D\ge3.87737$, $q\ge .6366197$, $n=2m\ge 2\cdot10^{24}$, the normalized
packet hypothesis $|z-i|^m |f(z)|\le m^2$ follows with the stated
finite errors. The same check works for [Astra 33's noise calculation](../a33/noise.md).
The algebra and directed comparisons below give an independent way to
check the inputs. The [new shear estimate](shear.md) also supplies
the hypothesis, even at $D\ge2.40056$, $q\ge.6366195$.

All norms below use $|x|^2=(\pi/m)\|x\|^2$ except operator, Euclidean
weight and Hilbert–Schmidt norms. Logs are natural. The arithmetic
replays from the project root are

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 10 venv/bin/python -B sprint/a38/check.py
taskset -c 10 venv/bin/python -B sprint/a38/packet.py
taskset -c 10 venv/bin/python -B sprint/a38/substitute.py
~~~

These use only integer and rational arithmetic, the small root and
logarithm enclosures in [check.py](check.py), and Machin's formula.
The analytic arguments are human-checked. The contour application
uses the existing localized theorem and the sharper bound for the
banks. This audit checks their packet inputs and scalar substitutions.

## Gaussian comparison, normalization and weights

At the joint maximum in weights and real scale on a finite nonsingleton
set, dilation by $M_0^{1/(2m)}$ makes the supremum of the scaled
off-diagonal forms 1. Indeed $t$ is replaced by $M_0^{1/m}t$.
The maximum is attained since the two limiting values are zero uniformly
over the compact weight sphere, and the maximum is positive. Positivity
of entries gives the real bound on complex vectors by absolute values.
The real Gaussian is positive definite by Fourier inversion. Thus its
two-copy operator, including arbitrary translations and coincident sites,
has norm at most $1+c^{-m}$ by Cauchy–Schwarz. This also applies to every
subset. The same arguments retain the common multiplicative factor $M$
if the original upper bound is $M(1+c^{-m})$.

In the unsheared mixed packet product the width $(D+\ell)/2=1/(2a)$
and center $b(X_i-X_k)$ give the two factors $K_a(X_i-X_j)$ and
$K_a(X_k-X_j)$, since $\ell(1+b)=a$. The phase difference has sign
consistent with $\overline{u_i}u_k$ in the weighted $H$ coefficient.
In the $H$ norm the modulus of the overlap gives the factor $D^{-m}$,
width $1/D=t$ on $(P+Q)/2$, and $D/4$ on $G=P-Q$. Including the two
packet coefficients adds $\ell$ on $(V+W)/2$ and $\ell/4$ on $G$.
This gives exactly $h=(D+\ell)/4$ on $G$ and hence
$C=h-(t+\ell)/4=(D-t)/4$ in the decomposed form.

In [Astra 04's dyadic argument](../a04/weighted.md), the mixed
inner product followed by Cauchy–Schwarz on the smaller class $J$
indeed gives
$$
 (2a)^m |S_{IJ}|^2\le \|u_J\|_2^2 \|F\|_2\|H\|_2
 \quad (|I|\ge |J|).
$$
A class $h_0<u_i\le2h_0$ in the fourfold sum costs at most $16h_0^4$
per term. Since $|I|h_0^4\le\|u_I\|_4^4$, the unweighted coefficient
10 becomes 160 for $\|H\|_2^2$. The companion coefficient is 2 for
$\|F\|_2^2$, and $\|u_I\|_4^4\le4\|u_I\|_2^4/|I|$.
Thus the two-class constant is at most $320^{1/4}\sqrt2<7$ after
multiplication by $|z-i|^m$. There are at most $40m+3$ neighboring
shifts, each costing the squared full norm after summing class
products. On far pairs $u_i u_j\le2^{-\lceil20m\rceil}u_i^2$ in
the orientation of decreasing weight. With $y_i=X_i-p$ and
$v_i=K_{a/2}(y_i)$ one has
$$
 v^\top A_{a/2}v=\sum_{ij}v_i^2v_j^2
  e^{\pi a\langle y_i,y_j\rangle_{\rm ordinary}}
 \ge\|v\|_2^4
$$
by $e^x\ge1+x$ and the squared norm of $\sum_i v_i^2 y_i$.
The shifted row bound is therefore $1+(2/a)^m$. Since
$|z-i|^2=2a^2/(1+b)$ the two far orientations together cost at most
$2^{2-\lceil20m\rceil}(2\sqrt2)^m<1$. This is uniform up to $a\downarrow0$.
With one more unit for the diagonal, $7(40m+3)+2<m^2$ as required.

## One-row, rank-zero and multi-row code bounds

In [the one-row construction](../a26/README.md#4-one-row-cap-estimate)
the tangent factor is the restriction of a homogeneous polynomial of
degree $J$. Integrating against any monomial of degree less than $i$
reduces to a polynomial of degree less than $i-J$ in the modified
coordinate measure. This proves membership in $V_i$ and separation
of variables gives the isometry. The projection kernel for the sum of
coordinate multiplication operators followed by their adjoints is
$tD_iG_i(t)$. The normalized Gegenbauer recurrence gives the two
coefficients displayed there. For each fixed $i$ the distinct target
spaces are orthogonal after applying the normalized adjoints. The
radial recurrence gives the stated $\alpha_i^2$, since the tangential
factor increases the effective dimension by $2J$. The detailed balance
is $p_{ij}D_i=p_{ji}D_j$, so
$$
 p_{ij}\sqrt{D_i/D_j}=\sqrt{p_{ij}p_{ji}} .
$$
This fixes the direction of the weights in the isometry $U$.
On a component of the embedded tangent space, the two factors
$\sqrt{p_{ij}}$ and the two factors $\sqrt{w_i}$ sum to
$\sqrt{q_j w_j}$ after normalization. Consequently
$U^*(x\otimes P_x)=\operatorname{diag}(\sqrt{q_j})P_x$ with the
diagonal acting on the output. The code sum is bounded above by
$(1-s)Kd$ because $\mathrm{tr}(P_xP_y)=\|P_xP_y\|_{HS}^2\ge0$.
The lower bound follows by contraction and the trace of $\sum P_x$.
The dimension ratio is bounded by the stated entropy terms using the
binomial mass at its mode. In particular the loss in $\log d$ from
$N-4$ and flooring $J$ is below $10+\log(2N)$.

The positive root of $4(Q-G)^2=y^2 Q(1+4Q)$ with $Q>G$ is exactly
the one used in [one_row.md](../a14/one_row.md). On its degree
range the floor loss in either scaled factor of $Q_i$ is below
$10^{-15}$. The trial vector loses less than $5\cdot10^{-8}$ by
$1-\cos x\le x^2/2$. These numbers leave the stated spectral
margin $5\cdot10^{-8}$ after introducing $2\cdot10^{-7}$ in $y$.
The dimension prefactor $10^{20}N^2$ fits in $e^{10^{-9}m}$.

There is also a short way to recover the classical finite count
without a Sturm estimate. In this same proof take $J=0$, $d=1$,
$u=((1-s^2)^{-1/2}-1)/2$, $\alpha=u+10^{-9}$, and the last
$10^6$ degrees ending at $\lfloor\alpha N\rfloor$. For $0\le s\le.93$
we have $\alpha<1$. Twice the least edge is at least
$$
 \frac{2\sqrt{(\alpha-\epsilon)(1+\alpha-\epsilon)}}{1+2\alpha},
 \qquad \epsilon=10^{-17}.
$$
Indeed $(10^6+3)/N<\epsilon$ and at $J=0$ the numerator $Q_i$
cancels a square root. This is at least $(1-2\epsilon)g(\alpha-\epsilon)$
for $g(t)=\sqrt{1-(1+2t)^{-2}}$. Since $g(u)=s$ and
$g'(t)=2/[g(t)(1+2t)^3]>2/27$ on $(0,1)$, even after the trial
loss $5\cdot10^{-12}$ the spectral gap exceeds $10^{-11}$.
The trace proof gives $K\le10^{17}e^{NH(\alpha)}$. Subadditivity
of $H$ and $H(2\cdot10^{-9})<4.3\cdot10^{-8}$ then give
$K\le e^{m(2H(u)+10^{-7})}$. This includes the zero-cosine endpoint.

For [the multi-row construction](../a26/three.md) the compressed
Casimir has the indicated spectrum for both parities. In particular
the extra tensor summand has eigenvalue $-3$ and still contains the
interlacing $\mu$, whereas a fourth row in the restriction of $\lambda$
cannot occur. The multiplicity space has dimension seven. On its
six-dimensional compression the inputs are $\mu\mp e_i$ in dimension
$N-1$. Substitution gives $\mu_i-i$ and $-\mu_i-N+i+1$.
Strict interlacing gives nonzero residues, and distinct target
representations allow independent choices of phases. The left Perron
equation makes $U$ isometric, and the inequality against the symmetric
matrix follows termwise by averaging reversed edges. In the Weyl
dimension product, factors with only one nonzero row are exactly
harmonic dimensions in the indicated smaller ambient dimensions.
For $\mu_i\ge2\mu_j$ the two-row corrections are at least $1/2$
by expanding the squared differences. The $10^{-14}$ eigenvalue
allowance dominates the degree shifts even on reverse edges. These
checks also justify the related finite codes in [shear.md](shear.md).
The rational replay independently checks all four original triples.

## Correlation and the two smaller determinants

Here use the notation of [the five-point proof](../a14/duplicate.md).
Write $f=1/(1+\rho)$, $r=C/\kappa$, $v=r q_l$ and
$m_i=q_i-v$. In Astra 33's averaging representation $d=f$,
$a=\kappa\rho/(1-\rho)$, $u=\kappa\rho$. Its determinant factor
$d(\kappa+a)/\kappa$ equals $(1-\rho^2)^{-1}$. In Astra 14's form,
integrating the product against the auxiliary Gaussian of precision
$\kappa/\rho$ gives width
$\kappa(1+\rho)/(\rho(1-\rho))$ after squaring, and hence the same
determinant factor. The case $\rho=0$ is the uncorrelated sum.
Both arguments give the pair exponent
$$
 V=2 f\kappa |(w_l+w_{l'})/2|^2+
   \frac{\kappa}{2(1-\rho)} |w_l-w_{l'}|^2,\qquad w_l=q_l/\kappa.
$$
The pair weights are conditionally iid given the Gaussian variable.
The allowed $l$ and $l'$ lists must coincide and each is restricted
only through its own quadruple. This holds here. Consequently the
cross term in the expectation of $|m_i+f(v+v')|^2$ contributes
$2f^2|\mathbb E(v\mid Y)|^2\ge0$ after conditioning.

The favorable expression $2|m_i+fv|^2-|m_i|^2$ has four-flip
average $A(r)h^2|G|^2+A(-r)J/4$ with
$A(x)=2(1-x(1-f))^2-(1-x)^2$. The characters of $A,B,G$ are distinct
under row and column flips, so all cross terms vanish. The replay
proves $A(r)>0>A(-r)$ and checks the lower bound using the worst
values of $J,|G|^2$ for every row of parameters. It also checks
$h\sqrt{10}+\sqrt{1.02}/2<5$. The half-gradient
$b_i=m_i+f(v+v')$ therefore has norm at most 20. The expectation
of its squared norm exceeds the desired event threshold by more
than $400\cdot10^{-6}$ before division by $\beta^2$. Thus the
probability of that event is at least $10^{-6}$, uniformly in the
three fixed indices whenever the conditional sum is nonempty.

The following explicit decomposition simplifies the matrix check.
For $M=E-|q_l|^2/\kappa$ the path $(j,i,k)$ gives
$$
 M=t|P|^2+\ell|V_0|^2-|tP+\ell V_0|^2/(4\kappa),\qquad
 V_0=X_i-X_k .
$$
Its matrix lies below $\operatorname{diag}(t,\ell)$ and has determinant
$t\ell h/\kappa$. Set $X_k=0$, $Z=X_j$, $L=(X_l+X_{l'})/2$ and
$B=X_l-X_{l'}$. After eliminating $i$, the second form is exactly
$$
 N_4=\frac{t\ell}{t+\ell}|Z|^2+
      \frac{2fh(t+\ell)}{\beta}
      \left|L-\frac{\ell}{t+\ell}Z\right|^2+
      \frac{\kappa}{2(1-\rho)}|B|^2 ,
 \qquad \beta=\kappa+(2f-1)C^2/\kappa .
$$
Indeed the mean coefficient after the Schur complement is
$2 f\kappa-4f^2 C^2/\beta=2fh(t+\ell)/\beta$ since
$\kappa^2-C^2=h(t+\ell)$. For fixed $Z$ the joint minimum in
$i,L$ with $B=0$ is at $X_i=tZ/(t+\ell)$, $L=\ell Z/(t+\ell)$.
There $G=q_i=q_l=0$, giving the displayed first term. The difference
$B$ has no cross term by symmetry. Passing to these three coordinates
has determinant of modulus one. In particular
$\det N_4=t\ell h\kappa/(\beta(1-\rho^2))$ in path coordinates.

For the path $(j,l,l',k)$ put $a=t\ell/(t+\ell)$,
$b=2fh(t+\ell)/\beta$, $u=\ell/(t+\ell)$,
$d=1-\kappa/(2(1-\rho))$. Then
$$
 I-S=\operatorname{diag}(1,d,1)-a\mathbf1\mathbf1^\top-bvv^\top,
 \qquad v=(-u,1/2-u,1-u).
$$
Scaling by the diagonal gives the three checks
$$
 d>0,\qquad A=1-a(2+1/d)>0,\qquad
 A\left[1-b(u^2+(1-u)^2+(1/2-u)^2/d)\right]
 >ab(1/2-u)^2(2+1/d)^2 .
$$
These are the two-by-two Gram conditions. In
[packet.py](packet.py) use upper bounds for $a,b$ and lower bounds
for $d,u$, since $0<u<1/2$. The exact interval endpoints use that
$t,\ell$ decrease, $h,C,\kappa$ increase and
$4\kappa'=2D/\sqrt{1+D^2}-1-D^{-2}>0$ in these ranges. All remaining
interval comparisons are by sign. The five matrix runs took
30, 270, 84, 102, 102 intervals respectively.

The path lemma follows by the translated unit Gaussian argument
in [shear.md](shear.md), with two and three edges here.
The product of the two determinants is
$(t\ell)^2 h^2/(\beta(1-\rho^2))$. Thus the row bound
$(h^2/\beta)^m$ and the prefactor $(1-\rho^2)^{-m}$ cancel exactly
in the squared estimate. No endpoint multiplicity or power of $m$
remains.

## Finite radial and tail checks

To check the needed row sums independently I used cap averaging
as in [the radial derivation](shear.md#radial-estimates), taking
$\sigma=1$. At radius $x$ let $\delta_x$ be an upper bound on the
code exponent minus $1+\log x$. For an interval $[x,y]$, $ky\le1$,
the Gaussian sum at $k$ is at most
$$
 4m(1+m) k^{-m} e^{m(\delta_x-I(ky))},
 \qquad I(t)=t-1-\log t.
$$
At $y=1/k$ use the same exponent on $[x,\infty)$ with prefactor
$4m(2m+2)$. This avoids a separate tail at radius 4.
At most one point lies at squared radius $\le.15$. For the short
range $.15$ to $.337$ the code at $.337$ alone suffices.
The remaining short intervals and all the long intervals in the
one-row case use nine fixed codes of rank parameter $.005$ in
[packet.py](packet.py), checked by the finite residue product.
The historical classical cases use the rank-zero count and
at most 30 cap intervals, including both covers. In the long
range we use $k=\beta_{\min}$ and check
$\delta_x-I(ky)<\log(k/\mathrm{ratio})-\epsilon$ with
$\mathrm{ratio}\ge\beta/h^2$. The threshold $\epsilon$ is
$.00022$ in the uncorrelated case and $.0000015$ otherwise.
The sum of prefactors is below $2000m^2<e^{10^{-7}m}$.
This proves each required long row bound with spare rate
at least $10^{-6}$, and $.0001$ in the uncorrelated case.
The short row bound is 2 from the corresponding fixed short margins.

For the easy regions arithmetic averaging and exchange of rows
give a kernel in $k,l$ with row and column sums at most two on
the short region. Elsewhere the translated Gaussian estimate gives
$2\min(1,C)^{-m}$ without a cutoff. Thus the original short-region
coefficient 8 is valid. In the large-$G$ tail lowering $h$ by $.2$
leaves $C-.2>.7$ and $2+\log(.7)>.001$. For $J\ge.51$ lowering
$t,\ell$ by $1.25t^2,1.25\ell^2$ respectively increases $C$ by
$1.25(t^2+\ell^2)/4$. The replay checks the lowered thresholds and
$1.25\cdot.51+\log(C_{\rm low}(1-1.25t)(1-1.25\ell))>.001$.
Consequently the two tails and the four copies of the restricted
sum add at most
$$
 16 e^{-.001m}+4000\sqrt{32}e^{-5\cdot10^{-7}m}<1
$$
in units of $N(t\ell)^{-m}$, with $N$ here the number of points.
This is within the budget 10. For $D\ge4.237$ one has $C>1$ and
the unrestricted two-copy bound needs no radial comparison.

Finally [substitute.py](substitute.py) recovers the bank coefficients,
ray ratios, normalized gaps and numerical gains using the respective
existing contour theorems. In particular at $Y_0=3.940677$,
$c=.318243$ the checks give $q_0>.6366197$,
$D>3.87737$, $\tau>1246$, $\eta<.017$ and the two indicated
gains $2.5034\cdot10^{-11}$ and $2.5453\cdot10^{-11}$.
The dimension dependence of the logarithmic prefactors follows from
the decrease of $(A+B\log m)/m$ for the positive constants used here.
