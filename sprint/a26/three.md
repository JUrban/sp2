# Three-row cap bounds for the complex Gaussian operator

[The completed-square packet estimate](README.md) improves further to
$$
 [2(\rho-\Im z)]^{m/2}\|A_z\|_{2\to2}\le3M
 \qquad(n=2m\ge2\cdot10^{24},\quad 1\le\rho=|z|\le D=\Im z/\Re z),
 \tag{1}
$$
for $\Re z,\Im z>0$, under either of the following hypotheses.

| $q=\pi r^2/m$ | $D$ |
|---:|---:|
| $\ge.6366$ | $\ge3.87331$ |
| $\ge.6366197$ | $\ge3.87318$ |

We use a three-row instance of the orthogonal group construction of
[OpenAI, Chapter 2](https://cdn.openai.com/pdf/ten-proofs-oai.pdf#page=35).
Below is a derivation using the spectrum of the quadratic Casimir on a
tensor product and its compression. It uses standard highest weight,
Weyl character and Casimir formulas, without an asymptotic error term.
The trace step is the multi-row version of [Astra 23's finite
argument](../a23/path.md). Four choices of cap radius suffice.

Via the [localized slit theorem](../lead/exponent/finite.md#variable-slit-and-alternative-envelope),
the second row gives
$$
 -\frac{\log_2\Delta_n}{n}\ge
 \frac12\log_2(2\pi/e)+
 \begin{cases}
 2.5691\cdot10^{-11} & n\ge2\cdot10^{24},\\
 2.6100\cdot10^{-11} & n\ge10^{27}.
 \end{cases}
$$
The second bound improves the first whenever both apply.
With the [sharper gamma conversion](../a32/improvements.md#finite-operator-and-density-bounds),
these two gains become $2.5980\cdot10^{-11}$ and
$2.6131\cdot10^{-11}$ respectively.

## 1. Spherical code inequality

Set $N=2m+1$, $G=SO(N)$ and $K=SO(N-1)$ fixing $e=e_N$.
Use complex unitary representations. For strictly interlacing positive
integer rows
$$
 \lambda_1>\mu_1>\lambda_2>\mu_2>\lambda_3>\mu_3>0
$$
write $V_\lambda$ for the irreducible of $G$ of highest weight $\lambda$
and $E_\mu$ for the irreducible of $K$ of highest weight $\mu$, appending
zeros. Keep $\mu$ fixed and let $\lambda$ range over a finite rectangular
grid $\mathcal I$ of such weights, with all successive gaps at least 3.
For $\nu=\lambda\pm e_i$ in the grid, $1\le i\le3$, let
$C_{\lambda\nu}:V_\nu\to\mathbb C^N\otimes V_\lambda$ be the equivariant
isometry for that summand. Choose a $K$-equivariant isometry
$\phi_\lambda:E_\mu\to V_\lambda$. Both embeddings are of multiplicity
one. By equivariance, choosing the phase of each $C_{\lambda\nu}$
individually gives
$$
 C_{\lambda\nu}^\ast(e\otimes\phi_\lambda)
 =\sqrt{p_{\lambda\nu}}\,\phi_\nu .
$$
We compute the positive scalars $p_{\lambda\nu}$ below.

Let $B$ be the symmetric nearest-neighbor grid matrix with edge entries
$\sqrt{p_{\lambda\nu}p_{\nu\lambda}}$ and all other entries zero.
If $\lambda_{\max}(B)\ge s+\epsilon$ for $\epsilon>0$, then a code
in $S^{N-1}$ of off-diagonal inner products $\le s<1$ has size at most
$$
 \frac{(1-s)\sum_{\lambda\in\mathcal I}\dim V_\lambda}{\epsilon\dim E_\mu}.
 \tag{2}
$$
To see this take a positive left Perron vector $w$ of the directed
matrix $p$ on the grid, with nonedges zero. Write $q$ temporarily for
its eigenvalue. For every nonnegative $v$,
$$
 q\sum_\nu v_\nu^2
 =\sum_{\lambda,\nu}p_{\lambda\nu} w_\lambda v_\nu^2/w_\nu
 \ge v^\top Bv
$$
by averaging reversed edges. Thus $q\ge s+\epsilon$. For each code
point $x$ choose $g_x\in G$ with $g_x e=x$. The previous contraction
works at $x$ with the maps $\phi_{\lambda,x}=g_x\phi_\lambda$ in
the respective representations. Set $V=\bigoplus V_\lambda$ and
take $\Psi_x:E_\mu\to V$ with components
$\sqrt{w_\lambda/\sum w_\nu}\,\phi_{\lambda,x}$, so
$P_x=\Psi_x\Psi_x^\ast$ is an orthogonal projection of rank
$d=\dim E_\mu$.

The operator $U:V\to\mathbb C^N\otimes V$ with edge blocks
$\sqrt{p_{\lambda\nu}w_\lambda/(q w_\nu)}\,C_{\lambda\nu}$
and zero elsewhere is isometric. For fixed $\lambda$ the summands
are orthogonal by inequivalence, and each diagonal entry in $U^\ast U$
is the identity by the Perron equation. Therefore
$U^\ast(x\otimes P_x)=\sqrt q\,P_x$. Writing $k$ for the code size,
Hilbert–Schmidt norms give
$$
 \begin{aligned}
 (1-s)kd &\ge\sum_{x,y}(\langle x,y\rangle-s)\operatorname{tr}(P_xP_y)\\
 &=\left\|\sum_x x\otimes P_x\right\|^2-s\left\|\sum_xP_x\right\|^2\\
 &\ge(q-s)\left\|\sum_xP_x\right\|^2
 \ge\epsilon(kd)^2/\dim V .
 \end{aligned}
$$
Here $\operatorname{tr}(P_xP_y)\ge0$, the contraction acts on the
output factor, and the final bound uses the trace $kd$. This proves (2).

## 2. Edge factors by compression

In the stable range here all weights have at most four nonzero rows,
far below the ranks. We record the representation facts used in the
calculation, including details of the branching and tensor product rules.

* Restriction from $SO(n)$ to $SO(n-1)$ contains each interlacing
  weight once, all others zero. Tensoring a three-row weight with
  the vector representation gives the six weights obtained by adding
  or subtracting a box in rows 1 through 3, plus the weight with
  fourth row 1. The gaps guarantee that all six are dominant.
* For clarity, write $A_z(t)=t^z-t^{-z}$ and $B_z(t)=t^z+t^{-z}$
  in this paragraph only. At rank $r$ the Weyl character formula in
  odd dimension uses the determinant with rows $A_{\lambda_i+r-i+1/2}$
  in torus variables. In even dimension the rows are $B_{\lambda_i+r-i}$,
  since the last weight is zero. Each formula is divided by its
  zero-weight determinant. For odd to even branching, sum the even
  determinant over independent row choices
  $\lambda_{i+1}\le\mu_i\le\lambda_i$ with last row fixed at zero
  weight. Multiplying each column by $A_{1/2}(t)$ telescopes the
  row sums to differences of successive rows of the odd determinant.
  The last row is twice the odd last row. This common factor cancels
  at weight zero. For even to odd branching, set the last torus
  variable to 1, subtract successive rows from one another, and
  expand on the last column. Dividing the remaining columns by
  $A_{1/2}(t)$ now telescopes to the independent sums of odd rows.
  These identities follow from
  $A_{1/2}B_z=A_{z+1/2}-A_{z-1/2}$ and
  $A_{1/2}A_z=B_{z+1/2}-B_{z-1/2}$. For the tensor product,
  multiplication by $\sum_j(t_j+t_j^{-1})$ sums over shifting a
  single row by $\pm1$, by expanding the determinant. Repeated rows
  vanish. In odd dimension the negative last index contributes the
  negative original determinant, canceled by the extra 1 in the
  vector character. This proves both rules for the weights used here.

Let $L_{ab}$ be the real skew matrix sending $e_b$ to $e_a$ and
$e_a$ to $-e_b$, zero elsewhere. The positive Casimir
$-\sum_{a<b}d\pi(L_{ab})^2$ on weight $\xi$ in dimension $n$ has
eigenvalue $\sum_i \xi_i(\xi_i+n-2i)$ by the highest weight formula
$\langle\xi,\xi+2\varrho\rangle$ with $\varrho_i=n/2-i$.
This normalization gives $n-1$ on the vector representation.

Consider the self-adjoint operator
$$
 T=-\sum_{a<b}L_{ab}\otimes d\pi_\lambda(L_{ab})
$$
on $\mathbb C^N\otimes V_\lambda$. It is half the difference between
the tensor Casimir and the sum of the factor Casimirs. Restrict its
action to the multiplicity space of $E_\mu$ for $K$. All seven tensor
summands contain $E_\mu$ once. Hence the eigenvalues on this
seven-dimensional space are
$$
 d_i^+=\lambda_i-i+1,\qquad d_i^-=-\lambda_i-N+i+1,\qquad d_0=-3 .
$$
The vector corresponding to $e\otimes\phi_\lambda$ has norm one in the
multiplicity space, with inner product of intertwiners given by
$\operatorname{tr}(A^\ast B)/\dim E_\mu$. The spectral projection
of this vector at $d_i^\pm$ has squared norm $p_{\lambda,\lambda\pm e_i}$.

The compression to its orthogonal complement comes from
$e^\perp\otimes V_\lambda$, since $e\otimes V_\lambda$ contains only
one $E_\mu$. All terms with index $N$ vanish in this compression.
It is thus the corresponding operator for $K$. On restricting
$V_\lambda$ to $K$, the types $\tau$ whose vector product contains
$\mu$ are exactly $\mu\mp e_i$ for $1\le i\le3$. Indeed the vector is
self-dual, so apply the tensor rule to $\mu$ and use interlacing.
A fourth row in $\tau$ is impossible. The compressed eigenvalues
from these types are
$$
 r_i^+=\mu_i-i,\qquad r_i^-=-\mu_i-N+i+1.
$$
Write $\mathcal D,\mathcal R$ for the seven and six eigenvalues.
The diagonal resolvent entry along $e\otimes\phi_\lambda$ is the
characteristic polynomial of the compression divided by that of $T$
on the multiplicity space, by the cofactor formula. Taking residues
gives the exact positive edge probabilities
$$
 p_{\lambda,\lambda\pm e_i}=
 \frac{\prod_{r\in\mathcal R}|d_i^\pm-r|}
 {\prod_{d\in\mathcal D\setminus\{d_i^\pm\}}|d_i^\pm-d|}.
 \tag{3}
$$
Strict interlacing and the row gaps keep all factors nonzero.

## 3. Four finite codes

Here $q_* = .6366197$ and $H(z)=(1+z)\log(1+z)-z\log z$.
Use the following table of triples $a,b$. With $s=1-q_* /(2R)$
the code size is at most $\exp(m(1+\log R+\delta))$.

| $R$ | $\delta$ | $a$ | $b$ |
|---:|---:|---|---|
| .75 | .00036 | (.13959319, .0018161131, .00002014688) | (.01520530034, .00020930604, .000001031069) |
| .88 | .000066 | (.20113549, .00448306356, .00007197382) | (.028590356, .00064798786, .000003910437) |
| .901 | .000051 | (.21147674, .00503416772, .00008391351) | (.0310819049, .00074552621, .000004580761) |
| .907 | .0000473 | (.21444776, .00519697728, .00008748485) | (.03180780246, .00077459872, .000004781382) |

Take $\mu_i=\lfloor b_iN\rfloor$ and let $\lambda_i$ independently
range over the last $w=10^5$ consecutive integers ending at
$\lfloor a_iN\rfloor$. For a lower bound $\underline p_i^\pm$ in
(3), first scale all eigenvalues by $1/N$ and replace
$d_i^\pm$ by $a_i,-1-a_i$, $d_0$ by zero and $r_i^\pm$ by
$b_i,-1-b_i$. In every absolute difference subtract $10^{-14}$ in
the numerator or add $10^{-14}$ in the denominator, since
$(2w+10)/N<10^{-14}$. This holds on the whole grid, including reverse
edges. In the coordinate with index $j$ starting at 1 inside each
interval use the trial vector $\sin(\pi j/(w+1))$. Its product on
the grid gives
$$
 \lambda_{\max}(B)
 \ge2(1-5/w^2)\sum_{i=1}^3
 \sqrt{\underline p_i^+\underline p_i^-}>s+10^{-9}
$$
by (3) and [the rational comparison](three.py). This uses the
eigenvalue $2\cos(\pi/(w+1))$ on an interval and comparison with
the constant lower edge weights.

For dimensions, the Weyl dimension formula at rank $r$ is
$$
 \dim V_\xi =
 \prod_{i=1}^r\left(\frac{\xi_i+\varrho_i}{\varrho_i}\right)^{n\bmod 2}
 \prod_{i<j}
 \frac{(\xi_i+\varrho_i)^2-(\xi_j+\varrho_j)^2}
      {\varrho_i^2-\varrho_j^2},
 \qquad \varrho_i=n/2-i ,
$$
omitting the first product in even dimension. Compare this with
$\prod_{i=1}^3 h_{\xi_i}(n-2i+2)$, where $h_j(d)$ is the dimension
of degree $j$ harmonics in dimension $d$. Indeed each one-row Weyl
formula accounts for all factors starting at $i$ with the later
weights set to zero. The only corrections are the three pairs $i<j\le3$,
each multiplying by
$$
 \frac{(\xi_i+\varrho_i)^2-(\xi_j+\varrho_j)^2}
 {(\xi_i+\varrho_i)^2-\varrho_j^2}\le1.
$$
For $\xi=\mu$ in dimension $N-1$ each correction is at least $1/2$,
since $\mu_i\ge2\mu_j$. Using
$\binom{d+j-2}j\le h_j(d)\le\binom{d+j}j$ gives
$$
 \dim V_\lambda\le e^{N\sum_i H(a_i)},\qquad
 \dim E_\mu\ge \frac{e^{N\sum_i H(b_i)-72}}{8(2N)^3}.
$$
For the lower bound apply the binomial mass at its mode to
$\binom{N-2i-1+\mu_i}{\mu_i}$. Its entropy exponent is at least
$NH(b_i)-24$, using $H(b_i)<1$ and $H'<15$ at arguments
$\ge b_i-1/N>10^{-6}$. The grid size $10^{15}$, the $10^9$ from
(2), dimension prefactors and the offset $N-2m=1$ together cost
less than $10^{80}N^3<e^{10^{-9}m}$. The script checks
$2\sum_i(H(a_i)-H(b_i))+10^{-9}<1+\log R+\delta$ for each row.
This proves the code estimates.

## 4. Inserting the caps

Use the notation of [the packet proof](README.md#2-packet-identity-and-triangle-estimate).
Write $d$ for the desired threshold and $g$ for the assumed lower bound
on $q$, taking the two pairs in (1). A subscript 0 on $\kappa,c$
means the parameters at $\rho=1,D=d$. We have
$$
 1.0963<\kappa_0<1.0964,\qquad
 C>.90,\quad \log(\kappa/c)\le\log(\kappa_0/c_0)<.092,\quad
 (t+L)/(4c\kappa)<.089 .
$$
The parameter $\kappa$ increases with $\rho,D$, and $\kappa/c$
decreases with $D$ independently of $\rho$. Thus it suffices to prove
the long-residual estimate at $\kappa_0,c_0$.

By the same cap averaging as [before](README.md#1-two-radial-bounds),
each row $(R,\delta)$ in Section 3 gives
$$
 N_p(y)\le4m e^{m(1+\delta+\gamma)}y^m
 \quad(y\ge Rg/q_*),\qquad
 \gamma=\log(q_*/g).
$$
Indeed the corresponding lift in the ball at $Rg/q_*$ satisfies the
given cosine constraint. For $g=.6366$ we have $\gamma<.000031$,
and for $g=q_*$ it is zero. In either case
$\log c_0>.0000474+\gamma$.

Use consecutive intervals $[Rg/q_*,R'g/q_*]$ up to the last row,
then integrate to infinity. On a bounded interval $[x,y]$ the sum
of $K_{\kappa_0}$ over centers with energies there is bounded by
$$
 N_p(y)e^{-m\kappa_0 y}+
 \int_x^y m\kappa_0 N_p(v)e^{-m\kappa_0 v}\,dv.
$$
Let $I(z)=z-1-\log z$. Throughout the interval
$\kappa_0 v\le1.0964 R'<1$ and
$\delta-I(1.0964 R')<.0000473$ by the scalar checks. Thus this
sum is at most
$$
 4m(1+2m)\kappa_0^{-m}e^{m(.0000473+\gamma)} .
$$
For the last row, the full Gaussian integral in (5) of the packet proof
gives the same bound with $1+2m$ replaced by $2+2m$. Together the
four intervals cost at most $(c_0/\kappa_0)^m$, using
$100m^2<e^{10^{-7}m}$.

For the remaining energies in $[.09,.75]$ the script verifies
$B(R)<1.0963l-.094$ on the $.0001$ grid for lower and upper
endpoints $l,R$. Thus the remaining cost is below $e^{-.092m}$ by
the classical finite estimate. This proves the radial inequality
(7) of the packet proof. The short bound to $.65$ there only needs
$C>.90$ since its mesh verifies $B(R)<.89l$. The rest of the
triangle, Schur and operator proof applies unchanged, proving (1).

## 5. Effective substitution

Take $Y_0=3.93656$ in [the localized slit theorem](../lead/exponent/finite.md#variable-slit-and-alternative-envelope).
The [exact midline formula](../a14/slit.md#the-unit-circle) gives
$D=x-1/(4x)$ at
$x=(Y+e^{-\pi Y}/2)/(1-2Y e^{-\pi Y})$. The derivative numerator
$1-(\pi/2+2\pi Y^2)e^{-\pi Y}+e^{-2\pi Y}$ is positive on
$Y\ge Y_0$, since the middle term decreases in magnitude and is below
$.001$ there. Using
$x\ge Y_0+(.5+2Y_0^2)e^{-\pi Y_0}$ gives $D>3.87318$ on the ray.

In the notation of that theorem,
$3.61999\cdot10^{-11}<b<3.62000\cdot10^{-11}$ and
$q_0>(2/\pi)(1-b)>.6366197$. Thus the second row in (1) applies
on the entire midline ray at $\rho=1$. The joint normalization gives
$M=1$, and the unit diagonal costs at most 1, giving a total weighted
bound of 4. This verifies the localized theorem's packet hypothesis.
We have $\tau=mb^2>1310$, $\eta<.017$, and the two gains stated
above follow by evaluating $(1-\eta)b/(2\log 2)$ at $m=10^{24}$
and $m=5\cdot10^{26}$ and using monotonicity. Alternatively, the
[earlier effective theorem](../a15/slit.md) gives
$2.6096\cdot10^{-11}$ at $n\ge2\cdot10^{28}$.

For the further improvement apply [Astra 32's finite conversion](../a32/improvements.md#finite-operator-and-density-bounds)
with this same $Y_0$ and $c=.318242$. The bank hypothesis holds since
$c<1/\pi-1.025Y_0^2 e^{-\pi Y_0}$. Its
$b=\pi c/(2\cosh^2(\pi Y_0))$ lies between
$3.6227519\cdot10^{-11}$ and $3.6227521\cdot10^{-11}$, so again
$q_0>(2/\pi)(1-b)>.6366197$ and the packet bound gives the required
estimate on the entire ray. With $\tau=mb^2>1312$ and
$\eta=7.25\sqrt b+(4+\tfrac12\log\tau)/\tau<.006$, the gain
$(1-\eta)b/(2\log 2)$ exceeds $2.5980\cdot10^{-11}$ from $m=10^{24}$
and $2.6131\cdot10^{-11}$ from $m=5\cdot10^{26}$.

Replay the scalar certificates from the root with

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 8 venv/bin/python -B sprint/a26/check.py
taskset -c 8 venv/bin/python -B sprint/a26/three.py
~~~

Both scripts use rational upper and lower bounds. The representation and
analytic arguments are supplied in the text.
