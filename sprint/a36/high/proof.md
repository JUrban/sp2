# Contracting a scalar witness across dimensions

## Construction

Begin with $p$ and $F(t)=(t-s)p(t)$ in dimension $N$ from [the direct scalar recipe](../direct.md). Compute all its spherical coefficients once, in dimension $N$. The angular multipliers are in [mix.py](mix.py) with the adjustments in [contract.py](contract.py). They are checked on all of $[-1,1]$ as in the direct recipe.

For a row with slope $a>0$, even stride $b$ and several printed bounds, index the printed bounds by $i=0,1,\ldots$ in order and set
$$
 n=N-i,\qquad d=b\lfloor i/b\rfloor,\qquad m=N-d,\qquad
 \rho=\exp(-ad/N).
$$
Use the new polynomial and threshold
$$
 p_d(t)=p(\rho t),\qquad s_d=s/\rho,\qquad
 F_d(t)=(t-s_d)p_d(t)=\rho^{-1}F(\rho t).
$$
Contraction gives $p_d\ge0$ on $[-1,1]$. The verifier checks $0<s_d<1$, $p_d(1)>0$ and $p_d(s_d)>0$. We check that $F(\rho t)$ has positive spherical coefficients in dimension $m$, hence defines a positive definite function in every dimension $n\le m$ by restriction. Positive coefficients after contraction are a separate finite check. Contraction of the variable alone need not preserve positive definiteness.

Apply [the logarithmic radial proof](../radial.md) in each $n$ at $(p_d,s_d)$ with $T=14$, Taylor order 36. Compute the two means of $p_d$ and $F_d$ separately from their monomial coefficients in that dimension. The Taylor coefficients at $s_d$ are $\rho^j p^{(j)}(s)/j!$. The proof uses the same upward rounding and checks as the direct scalar recipe.

## Choosing the scale

Pure restriction changes the weight in the spherical mean and can rapidly worsen the bound. Here is a way to predict an effective contraction. Substitute $y=\rho t$ in the new mean. On $|y|<\rho$, the ratio of the transported density to the original density, up to a constant, is
$$
 L(y)=(1-y^2/\rho^2)^{(N-d-3)/2}(1-y^2)^{-(N-3)/2}.
$$
Requiring $(\log L)'(s)=0$ gives the exact choice
$$
 \rho^2=1-\frac{d(1-s^2)}{N-3}.
$$
This flattens the density change at the sign transition. To first order in $d/N$ it suggests the exponential schedule with $a=N(1-s^2)/(2(N-3))$, about 0.32 for $s=0.6$. We tried nearby slopes to improve the bound including the diagonal, the changed volume and the other dimensions sharing each check. This calculation motivates the numerical search. The proof checks the selected contractions directly.

## Transport of spherical coefficients

Let $H_j^{(m)}=h_j(m)G_j^{(m)}$ use the normalization from the direct recipe. If $\beta=(m-2)/2$ this is $(j+\beta)C_j^\beta/\beta$ in the usual Gegenbauer notation. Let $v$ be the vector in $f(t)=\sum_j v_j H_j^{(m)}(t)$, zero past the polynomial degree. For $m\ge 6$ the coefficient vector of the same polynomial in dimension $m-2$ is
$$
 (R_m v)_j=\sum_{q\ge0}\frac{2(j+2q)+m-2}{m-2} v_{j+2q}.
$$
Indeed, the generating function for $H_j^{(m-2)}$ is
$(1-z^2)(1-2tz+z^2)^{-\beta}$. Division by $1-z^2$ gives the generating function for $C_j^\beta$.

The operator $f\mapsto t f'$ in dimension $m$ has matrix
$$
 (E_m v)_j=j v_j+\sum_{q\ge1}(2(j+2q)+m-2)v_{j+2q}.
$$
This follows by differentiating $C_l^\beta$ to obtain $2\beta C_{l-1}^{\beta+1}=2\beta\sum_{q\ge0} H_{l-1-2q}^{(m)}$ with negative subscripts interpreted as zero. Now use
$$
 tH_j^{(m)}=\frac{j+1}{2j+m} H_{j+1}^{(m)}
 +\frac{j+m-3}{2j+m-4}H_{j-1}^{(m)} .
$$
Both $R_m$ and $E_m$ require only two cumulative sums, one of each parity.

To go from $d-b$ to $d$, first apply $R_{m+b},R_{m+b-2},\ldots,R_{m+2}$ in that order. Then apply $\exp(-h E_m)$, where $h=ab/N$. This gives the coefficients of $F(\rho t)$ since on $t^j$ the operator $t\,d/dt$ acts by $j$ and exponentiation acts by $e^{-hj}$. This calculation does not truncate the degree.

## Componentwise bounds for the matrix exponential

For the positive vector $v$ immediately after restriction, compute a positive upper bound $K$ with $h E_m v\le K v$ componentwise. Since $E_m$ is entrywise nonnegative, the absolute value of the order $r$ term of the exponential series acting on $v$ is at most $(K^r/r!)v$. Choose $u\ge1$ with
$$
 2K<u+2,\qquad 2 K^{u+1}/(u+1)! < 2^{-132}.
$$
The discarded tail is bounded componentwise by $2^{-132}v$, by a geometric series. The code evaluates the degree $u$ Taylor sum by Horner's rule and adds the symmetric error interval to each entry. It checks every enclosure for strict positivity, including at the largest degree. All transformations and checks use Arb balls. The original polynomial coefficients, the means, and the final positivity checks do not use any eigenvalue, solver accuracy or optimizer guarantee.

For a second, slower verification of the transport, [audit.py](audit.py) constructs $F(\rho t)$ in monomials at three sampled shifts per selected row, and computes every spherical coefficient in dimension $m$ directly by the moment formula. It checks positivity and interval overlap with the transported values.
