# Finite Laguerre packet audit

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
