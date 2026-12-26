# Audit of dimension transport

[The extension](../a36/high/proof.md) contracts the argument of a scalar witness by a factor $\rho=\exp(-ad/N)$ every even stride of dimensions. Here $N$ is the initial dimension, $a$ the slope in the row, $d$ the cumulative dimension decrement at the last stride boundary, and $m=N-d$. The contracted data are $p_d(t)=p(\rho t)$ and $s_d=s/\rho$. I checked both the transport and its interface with the [scalar density proof](scalar.md).

## Operators

Use the addition-kernel basis $H_j^{(m)}=h_j(m)G_j^{(m)}$. The initial coefficients of $F=(t-s)p$ are $v_l=\int F G_l\,d\mu_N$. The Horner calculation in [the projection check](check.py) returns $v_l/I_{ll}$, where $I_{ll}=\int t^l G_l\,d\mu_N$. To get $v_l$ multiply by $I_{ll}$, whose ratio to the preceding value is $l/(N+2l-2)$ from the leading coefficient and spherical harmonic dimension formulas. The initial value is $I_{00}=1$.

Write $\beta=(m-2)/2$, so $H_l^{(m)}=(l+\beta) C_l^\beta/\beta$. Summing the generating function of $H_j^{(m-2)}$ over lower indices of matching parity yields $C_l^\beta$. Thus dimension restriction by two is the same-parity suffix sum of $(2l+m-2)v_l/(m-2)$. Differentiation gives
$$
 (H_l^{(m)})'=(2l+m-2)\sum_{q\ge0}H_{l-1-2q}^{(m)}
$$
with negative indices omitted. Multiplication by $t$ sends $H_k$ to $(k+1)H_{k+1}/(2k+m)+(k+m-3)H_{k-1}/(2k+m-4)$. In the differentiated sum the coefficient of $H_l$ after multiplying by $t$ is $l$. At any matching index $j<l$ the terms from $k=j\pm1$ contribute in total $2l+m-2$, since $j/(2j+m-2)+(j+m-2)/(2j+m-2)=1$. This includes $j=0$.

Consequently $E_m$, the coefficient matrix of $t\partial_t$, is entrywise nonnegative and agrees with [contract.py](../a36/high/contract.py). My [independent implementation](higher.py) evaluates its action instead by the two-step difference
$$
 (E_m v)_j-(E_m v)_{j+2}=jv_j+(m+j)v_{j+2},
$$
starting with zeros above the polynomial degree. For stride $b$ first restrict by two $b/2$ times, and then apply $\exp(-hE_m)$ with $h=ab/N$. Monomials diagonalize $t\partial_t$, so this is exactly the required additional dilation by $\exp(-h)$.

## Enclosing the exponential

For the a36 calculation, taking the maximum of the Arb upper endpoints of $(E_m v)_j/v_j$ and multiplying by $h$ gives the required componentwise majorant $K$. Entrywise positivity implies $(hE_m)^r v\le K^r v$ by induction. At the end of the truncation loop the variable testing the first omitted term encloses $K^{u+1}/(u+1)!$. Every subsequent ratio is bounded by $K/(u+2)<1/2$. Horner evaluation followed by a symmetric enclosure of radius $2^{-132}v_j$ in each coordinate is therefore sufficient. The float conversion of $K$ only supplies diagnostic output. The code checks positivity of every new coefficient vector.

For an independent test I use the **alternating series directly**. Put $z_0=v$ and $z_r=(h/r)E_m z_{r-1}$. On finding an even $r$ with $0\le z_r<z_{r-1}$ componentwise, all subsequent terms decrease,
$$
 0\le z_{r+1}\le\frac{h}{r+1} E_m z_{r-1}
   =\frac{r}{r+1}z_r.
$$
Since the matrix series converges absolutely, its value lies between the odd partial sum through $r-1$ and the even partial sum through $r$. The code requires $z_r<2^{-139}v$ for precision, encloses the two partial sums by their interval hull, and checks strict positivity. This test has no assumed uniform norm bound. The checker repeats every projection directly in monomials at the last nonzero dilation of each witness and checks overlap with all the transported coefficients.

## Radial and data checks

For each stride boundary the transported coefficients represent $F(\rho t)$ in dimension $m$. In particular the correct mean for $(t-s_d)p_d(t)$ there is $v_0/\rho$. The checker compares this with the direct monomial calculation. For each lower dimension before the next boundary it uses positive definiteness by restriction and recomputes both integrals directly. It checks $0<\rho\le1$, $0<s_d<1$, $p_d(1)>0$, $p_d(s_d)>0$, and applies the complete radial and strict decimal test in that dimension.

For repeated Taylor evaluation the checker constructs $p(s+x)$ through degree 36 by truncated Horner evaluation. Substituting $\rho x$ gives $p_d(s_d+x)$. The cosine-variable differentiation recurrence of [scalar.md](scalar.md) applies with $t=s_d+x$ and with the highest retained power reduced by one per derivative. This suffices since a single step differentiates at most once.

The high-dimensional tables use the same multiplier normalization as in [the grouped checks](../a36/direct.md). For the additional arrays in [mix.py](../a36/high/mix.py) the independent verifier adds exactly 0.04 to the first constant in decimal arithmetic. [replay_high.py](replay_high.py) records a digest of every input row including its multiplier data. The digest allows checks completed while tables were being assembled to be matched against the final file. Use a fresh log path for an independent rerun. The reconciliation option compares log entries with serialized witnesses and does no arithmetic replay.

## Decimal comparisons

For each printed fraction $U_n$ we compare with the a35 fraction $B_n$ by forming an exact rational $r_n=U_n/B_n$. The maximum uses rational comparisons throughout. For the arithmetic mean, let $q=10^{12}$ and take the integer part $L$ of the average of $\lfloor q r_n\rfloor$. Then $L/q\le\operatorname{mean}(r_n)<(L+2)/q$. One unit in the numerator covers the discarded fraction per input and a second unit covers rounding the final average. These comparisons concern the printed fractions.

## Rational operator tests

As a cross-check on both implementations, [operators.py](operators.py) starts from $(1+t)^d$ in dimension $m+4$, restricts twice by two dimensions, and contracts by $997/1000$. It tests the two restrictions, the Euler map, and both exponential enclosures against independent exact rational coefficients for all degrees. The reference computation applies the multiplication recurrence
$$
 [t f]_j=\frac{j[f]_{j-1}+(j+m-2)[f]_{j+1}}{2j+m-2}
$$
to successive monomials, with absent indices zero. The [eighteen checks](operators.log) use degrees 23 and 32 in nine target dimensions from 6 through 12288. These tests complement the full-degree projection checks on actual witnesses.

## Large-degree example

The [archived sample](sample12288.csv) is the first row of the a36 sixth generation batch, copied while that table was in progress. For this row the representative dimension is 12288, the branch degree is 206, the stride is four, and the slope is 0.338. I independently checked every one of its 119 strict decimal endpoints, covering dimensions 12170 through 12288, including direct projection of the final contracted polynomial at dimension 12172. The initial spherical sign checks retained at least 188 bits of relative accuracy. The [single-row receipt](sixth-sample.log) also appears in the full replay log with the same digest, so this sample contributes exactly once to the total.

For a fresh replay from the project root, choose a new log path.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 8 venv/bin/python -B sprint/a58/replay_high.py "$PWD/sprint/a58/sample12288.csv" --log sprint/a58/fresh-sample.log
~~~
