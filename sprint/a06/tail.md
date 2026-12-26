# A uniform one-twentieth factor from dimension 4096

**Theorem.** For $n\ge4096$ and every integer $.060n\le k\le .06125n$, let $s_0$ denote the largest zero of the endpoint kernel $K_k$. Then
$$
 \boxed{\displaystyle
 \Delta_n<\frac1{20}K_k(1)\left(\frac{1-s_0}2\right)^{n/2}.}
$$
This strengthens the [uniform quarter factor](../a03/tail.md). The bound is effective at every indicated degree and dimension. For example, take $k=\lceil.061n\rceil$. Use [tail.py](tail.py) with python-flint for the uniform arithmetic checks. See [output](tail.log).

## The degree-five multiplier

Use exactly the odd angular polynomial and the two radial parameters from the [quarter-factor proof](../a03/tail.md). Put $R=K_k+K_{k-1}$, let $s$ be its largest root, put $p=R/(t-s)$ and $F=Rp$. That proof gives $.435<s<.455$. Take the multiplier
$$
 G(t)=\frac{14071+13142t-26802t^2-24544t^3+13703t^4+12271t^5}{10000}.
$$
The [finite multiplier proof](README.md) applies because $G(1)>0$, $G>0$ on $[-1,.455]$ and $G'<0$ on $[.430,.46]$. The last interval contains the entire retained radial triangle, using $c\le .565/4095$, $T=24$, $D<4$. The interval Taylor test in [verify.py](verify.py) proves the two polynomial signs. It remains to show nonnegative Gegenbauer coefficients for $GF$ and
$$
 0<\frac{G(1)[F]_0}{[GF]_0}<\frac15. \tag{1}
$$
This last factor multiplies the earlier weighted comparison at the same $s$.

## Truncate before multiplying

Write $C_j=C_j^{n/2}$ for the polynomials in the finite proof and introduce the scaled variables
$$
 x=k/n,\qquad w=1/n,\qquad x\in[.06,.06125],\quad 0<w\le1/4096.
$$
By [the a03 positivity proof](../a03/README.md), $p$ has positive coefficients in the basis $K_j=C_j+C_{j-1}$, hence also in the $C_j$ basis. Keep only the top seven terms to obtain $p_*$. With $U=(G(t)-G(s))/(t-s)$,
$$
 GF=RV+G(s)R(p-p_*),\qquad V=U R+G(s)p_*.
$$
Every $C_j$ has nonnegative coefficients in the original harmonic basis $H_i$. Thus the second term is positive definite, and it suffices to show nonnegative coefficients of $RV$ in the $C_j$ basis.

Write $V=\sum_{j=-7}^4 v_j C_{k+j}$ and $R=\sum_{a=0}^2 r_a C_{k-a}$ with $(r_0,r_1,r_2)=(1,2,1)$. The function **factors** computes $UR$ by Horner's rule and
$$
 t C_{k+j}=A_j C_{k+j+1}+B_j C_{k+j-1},\quad
 A_j=\frac{x+(j+1)w}{1+2x+2jw},\quad B_j=1-A_j.
$$
Here $A_j$ increases in $x$ and its derivative in $w$ has sign $j+1+2x$, so two corners suffice. For $p_*=\sum_{d=1}^7 c_d C_{k-d}$ the recurrence $(t-s)p=R$ gives
$$
 c_1=1/A_{-1},\quad
 \frac{c_2}{c_1}=\frac{s+2/c_1}{A_{-2}},\quad
 \frac{c_{d+1}}{c_d}
 =\frac{r_d/c_d+s-B_{1-d}/(c_d/c_{d-1})}{A_{-d-1}}\quad (2\le d\le6),
$$
with $r_d=0$ above index 2.

## Uniform linearization

For an output index $0\le l\le2k+4$, let $e$ be its parity, $b\in\{0,1\}$ chosen so $2k+4-b-l$ is even, and put
$$
 m=(2k+4-b-l)/2,\quad y=m/n,\quad z=l/n=2x+(4-b)w-2y.
$$
Then $0\le y\le.06125+2/4096<.0625$. For a term $r_a v_j C_{k-a} C_{k+j}$ on admissible parity set
$$
 d=(4-b-j+a)/2,\qquad h=|j+a|.
$$
Apply the product formula from [the finite proof](README.md). Apart from the common positive factor depending on $l$, this product's output coefficient is
$$
 X_{m-d}Y_h,\quad
 X_i=\frac{(n)_{i+l}}{(n/2+1)_{i+l}}\frac{(n/2)_i}{i!},
 \qquad
 Y_h=\prod_{\pm}\frac{(n/2)_{(l\pm h)/2}}{((l\pm h)/2)!}.
$$
A term with $m-d<0$ or $h>l$ is zero. Divide throughout by the positive $X_mY_e$. The ratios $X_{m-d}/X_m$ follow by successive multiplication by
$$
 \frac{X_{m-i-1}}{X_{m-i}}=
 \frac{(.5+u+z)u}{(1+u+z-w)(.5+u-w)},\qquad
 u=\max(0,y-iw),
$$
using a zero factor once the index would become negative. This expression is increasing in $u,z,w$ for nonnegative arguments in the range considered, by writing it as the product of two increasing fractions. For the other factor,
$$
 \frac{Y_{h+2}}{Y_h}
 =\frac{(l-h)(n+l+h)}{(l+h+2)(n+l-h-2)}
 =1-\frac{(2h+2)w(1-2w)}{(z+(h+2)w)(1+z-(h+2)w)} .
$$
Use a zero factor when the next imbalance exceeds $l$. If $l\ge20$, the ratio lies between $(20-h)/(20+h+2)$ and one for all needed $h$. This fallback avoids dividing by very small $z$.

The function **test** verifies positivity of the resulting sum over $a,j$ separately for each parity, by Horner's rule in the successive $X$ ratios. For $l<20$ it uses the integer directly. For $l\ge20$ it covers the entire interval $0\le y\le .0625$ with adaptive dyadic subintervals, replacing $z$ by $\max(0,z)$ as needed to enclose only the feasible nonnegative values. The test therefore covers every output degree, including the endpoints.

## Constant term

The function **red** works in the original dimension and uses
$$
 \frac{[GF]_0}{h_k}
 =G(s)\frac{[F]_0}{h_k}+\frac{\langle R,UR\rangle}{h_k},
 \qquad [F]_0=\frac{2(K_k(1)+K_{k-1}(1))}{1-s}.
$$
Relative to $h_k$, the two kernel values at 1 are respectively
$$
 \frac{(1+2x-w)(1+x-2w)}{(1-w)(1+2x-2w)},\qquad
 \frac{x(1+2x-3w)}{(1-w)(1+2x-2w)}.
$$
For $a=i/n$, $h_{i-1}/h_i=(1+2a-4w)a/((1+2a-2w)(1+a-3w))$. These follow from the binomial formulas. In the $H_i$ basis $R$ has coefficient one at $k$, two below and zero above. Compute $UR$ by the multiplication matrix (1) of [fixed powers](powers.md). This matrix has row sums one, so through index $k-5$ the result has a common coefficient. The multiplicity sum there divided by $h_k$ is $K_{k-1}(1)/h_k-\sum_{d=1}^4 h_{k-d}/h_k$. These identities give (1).

The checker bisects all three intervals for $x,s,w$ whenever either the ratio or coefficient checks are inconclusive. Acceptance requires both bounds on every terminal box. This completes the uniform comparison.
