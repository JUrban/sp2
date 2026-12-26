# Independent audit of the representation graph bound

I checked [the proposed bound](../lead/paths/README.md) against the supplied
*Ten Advances*, Chapter 2, §§4–6, specifically (54)–(57), (74), (76),
(78)–(81), and the dimension formula on p. 58. The constants in (1) and (2)
and the two-row transitions agree. Here is a shorter proof requiring neither
zonal averaging nor a connected graph. It gives a modest simplification of
the certificate conditions.

## Finite-code proof

Take real Hilbert spaces, isometries $\phi_{i,x}:E_x\to V_i$ with
$\dim E_x=d$, $\dim V_i=D_i$, and isometries
$C_{ij}:V_j\to\mathbb R^n\otimes V_i$ with mutually orthogonal ranges
for fixed $i$. Suppose
$C_{ij}^*(x\otimes\phi_{i,x})=c_{ij}\phi_{j,x}$, with constants
$c_{ij}$ independent of $x$. Put $T_{ij}=c_{ij}^2$, zero for absent
edges, and suppose $D_iT_{ij}=D_jT_{ji}$. These are exactly the properties
of the paper's construction used below. One may discard both directions
of any edge. Set $J=D^{1/2}TD^{-1/2}$ with $D=\operatorname{diag}(D_i)$.

**Claim.** For any nonzero $v\ge 0$ with $Q(v)=v^T(J-sI)v>0$,
$$
 A(n,s)\le \frac{(1-s)(\sum_i\sqrt{D_i}v_i)^2}{d\,Q(v)}.
$$
No residual sign check is required.

First suppose $r=(J-sI)v\ge 0$. Write $a_i=\sqrt{D_i}v_i$,
$b_i=\sqrt{D_i}r_i$ and $K_i(x,y)=\phi_{i,x}^*\phi_{i,y}$.
Orthogonal projection onto the ranges of the $C_{ij}$ gives
$tK_i=\sum_j T_{ij}K_j+R_i$ with $R_i$ a Gram kernel and $t=x\cdot y$.
Thus for $K=\sum_i a_i K_i$,
$(t-s)K=\sum_j b_jK_j+\sum_i a_iR_i$ by detailed balance.

For a finite code of size $N$, the sum over ordered pairs $x,y$ of the
pointwise Hilbert–Schmidt inner product between two such Gram kernels
$L_x^*L_y,M_x^*M_y$ is $\|\sum_x L_xM_x^*\|_{HS}^2$. Therefore
$$
\begin{aligned}
N(1-s)d (\textstyle\sum_i a_i)^2
 &\ge \sum_{x,y} (x\cdot y-s)\|K(x,y)\|_{HS}^2\\
 &\ge \sum_i a_i b_i\big\|\textstyle\sum_x\phi_{i,x}\phi_{i,x}^*\big\|_{HS}^2\\
 &\ge (Nd)^2 \sum_i a_i b_i/D_i=(Nd)^2Q(v).
\end{aligned}
$$
The second inequality discards cross terms and the projected remainders,
all nonnegative after summation. The third uses trace Cauchy–Schwarz in
each $V_i$. This proves the claimed bound with exactly one power of $d$
in the denominator.

For a general witness normalize $\sum_i \sqrt{D_i}v_i=1$ and maximize
$Q$ on this compact simplex. The maximum is positive. At a maximizer
$u$ the ratios $((J-sI)u)_i/\sqrt{D_i}$ on its support are equal by
variations between pairs of support coordinates. Their common value is
$Q(u)>0$ by multiplying by $\sqrt{D_i}u_i$ and summing. The residual
off the support is nonnegative since $J$ is entrywise nonnegative.
Apply the established result to $u$ and use $Q(u)\ge Q(v)$.

## Verifier and packing factor

Writing $v_i=\sqrt{D_i}w_i$ gives $Q=\sum_i D_iw_i((Tw)_i-sw_i)$.
For the particular positive solution of $(T-sI)w=\mathbf1$ in
[verify.py](../lead/paths/verify.py), this is exactly
$\sum_i D_iw_i$, which cancels one factor in the numerator.
The Gaussian elimination modifies both sides by the same row operations,
and the symmetric sparsity pattern survives because all fill entries,
including interval zeros, are retained. The nonzero pivot and positivity
tests are sufficient. Alternatively, rounding *any* candidate to nonnegative
rational weights and evaluating the displayed quadratic form directly is
sufficient, even if some residuals turn negative.

For $0<r\le r'\le R$ the derivative with respect to $r'$ of the cosine
bound $(r^2+r'^2-4)/(2rr')$ is $(r'^2-r^2+4)/(2rr'^2)>0$.
At $r'=R=\sqrt{2/(1-s)}$, the comparison with $s$ reduces to
$(r/R-1)(r/R-(2s-1))\le 0$. Thus the open annulus of inner ratio
$a=\max(0,2s-1)$ works including at $s=1/2$. Integrating over the
radius-$L+R$ ball for centers in the radius-$L$ ball bounds the center
count by $A(n,s)(L+R)^n/(R^n(1-a^n))$. Multiplication by unit ball
volume cancels the ball-volume normalization in the density limit.
The exact factor is $((1-s)/2)^{n/2}/(1-a^n)$ as implemented.

The checker now explicitly guards the interval comparison at $s=1/2$.
The later [rounded verifier](../lead/paths/fast.py) computes the same
bound from a trial vector. With $s=p/q$ and $a_{ij}=\lfloor2^{60}J_{ij}\rfloor$,
its integer denominator is
$$
 2q\sum_{i<j}a_{ij}v_iv_j-2^{60}p\sum_i v_i^2\le 2^{60}q Q(v).
$$
Hence the required multiplier of the squared linear functional in (1)
is bounded by $(q-p)2^{60}$ divided by $d$ and this positive denominator.
The rank expression is the single binomial version of $H_{n-1}(k)$.

## Independent tests

[Casimir derivation](casimir.md) gives the coefficients via a principal
minor and checks the real representation hypotheses. Run

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 4 venv/bin/python -B sprint/a34/check.py
```

This tests all 5,148 vertices with $6\le n\le23$, $10\ge i\ge k\ge j\ge0$
using exact Weyl products and rational residues. It also checks eight
small supports through $n=4096$, including odd and even dimensions and
angles on both sides of $s=1/2$ and exactly there. Dense rational solves
give an independent squared packing bound for the directed verifier.
For the rounded verifier, the tests bracket the square roots by integer
arithmetic and check that the resulting rational squared bounds fit inside
the reported interval. All tests passed. These are sample tests of the
algorithms, not a replay of a full table.
