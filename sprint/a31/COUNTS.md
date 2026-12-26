# Integer neighbor counts and spherical moments

Use [the accounting and terminology of (2)–(3)](README.md#accounting). Write $G_l$ for degree-$l$ normalized Gegenbauer polynomials in dimension five, so $G_l(1)=1$. By the spherical harmonic addition theorem, there are unit feature vectors $Y_l(v)$ with inner product $G_l(v\cdot w)$. Use $L_k$ for the ordinary Legendre polynomials.

## Li's quadratic forms

Index the segments $j=0,1,2,3$ by the consecutive endpoints $2,2.14,2.25,2.5,2.602$, using the left endpoint in a tie. As in Li's certificate we stop actual radii at $2.6$ and use $2.602$ only to rescale the polynomial variable. Write $\phi(d)$ for the concatenation of four blocks of sizes $4,3,3,3$. All blocks vanish except the one for the current segment, which is $(L_i)$ through the indicated size minus one, at the affine rescaling of the segment to $[-1,1]$.

Write $M=\left(\begin{smallmatrix}A_0&z\\z^T&t\end{smallmatrix}\right)$ for the data block M0. With $\Phi=\sum_i\phi(d_i)$ and $U_l=\sum_i A_l^{1/2}\phi(d_i)\otimes Y_l(v_i)$ one has
$$
 Q_2=Q_0+\frac12\sum_{l=1}^{16}\|U_l\|^2,\qquad
 Q_0=\tfrac12\Phi^TA_0\Phi+z^T\Phi+t/2 .
$$
Let $B_j$ denote the degree-zero block in the $j$th group of Li's three-point matrices, with sizes $15,7,7$. For $i\in Y_j$ put $\ell_j(u)=(L_0(u),\ldots,L_{\dim B_j-1}(u))$ and $H_{ij}=\sum_{k\in Y_j}\ell_j(u_{ik})$. Dropping positive harmonic degrees in the Bachoc–Vallentin sum gives
$$
 Q_3(Y_j)\ge\frac16\sum_{i\in Y_j} H_{ij}^T B_j H_{ij}.
$$
Indeed, in the ordered sum over triples, each of the six permutations gives the same total before symmetrization. At degree zero the two unanchored sums separate, including the anchor itself. Every other degree is nonnegative by the addition theorem in the orthogonal sphere, with continuous extension when a projection vanishes.

For $d$ in segment $j$, let $r=1.3$. Then
$$
 D(d)=\pi^2(4r^5/15-r^4d/4+r^2d^3/24-d^5/320)
  +z^T\phi(d)+\tfrac12\sum_{l=0}^{16}\phi(d)^TA_l\phi(d)
  +\tfrac16\sum_{h=j}^2\mathbf1^TB_h\mathbf1.
$$
The first term is a nonnegative cap volume obtained by slicing. In checks of lower bounds for $-D$ the verifier uses an upper enclosure of $\pi^2$.

## One middle neighbor

Set $p=0.000070$. Choose any one middle neighbor $m$. Define
$$
 C(c_0)=t/2-\tfrac12(z-c_0)^TA_0^{-1}(z-c_0),\qquad
 \|b\|_{l,*}^2=b^TA_l^{-1}b .
$$
For each of four intervals with endpoints $A,2.14,2.20,2.25,B$, the first four rows of [tangentb.json](tangentb.json) respectively give $c_0,\ldots,c_6$ of length 13 and a scalar $r_*$, in units of $10^{-14}$. [tangent.py](tangent.py) verifies
$$
\begin{aligned}
 F(d,u)&=\sum_{l=0}^6 G_l(u)c_l^T\phi(d)-D(d),\\
 F(d_m,1)&\ge r_*,\\
 F(d_i,u_{mi})+p\mathbf1_{d_i\le B,\ u_{mi}\ge0.30}&\ge0\qquad(i\ne m),\\
 C(c_0)-\tfrac12\sum_{l=1}^6\|c_l\|_{l,*}^2+r_* &>0.000870 .
\end{aligned}
$$
In the second comparison for neighbors the upper angle coordinate is
$\alpha(d,e)=(d^2+e^2-4)/(2de)$ at the two right radii of the box segments. This is safe by the law of cosines and monotonicity on $[2,2.6]^2$. The computation tests both adjacent formulas at each break.

Completing the square gives $Q_0\ge C(c_0)+c_0^T\Phi$. For $l>0$ expand $\tfrac12\|U_l-A_l^{-1/2}c_l\otimes Y_l(v_m)\|^2\ge0$. This gives the linear terms with $G_l$ and the displayed costs. The pairs in the indicator are distinct eligible pairs. Summing proves the claimed lower bound for $S_x$.

## No middle neighbor

Let $n$ be the number of near neighbors. The last two rows of tangentb.json give $c_0,r_*$ with $F(d)=c_0^T\phi(d)-D(d)\ge r_*\mathbf1_{d\le A}$ on the allowed near and far segments. The first of these rows has $r_*<0$ and $C(c_0)+44r_*>0.000870$, the second has $r_*>0$ and $C(c_0)+46r_*>0.000870$. This handles $n\le44$ and $n\ge46$.

Suppose henceforth that $n=45$ and $S_x<0.000870$. Define
$$
 a_2=\phi(2)^TA_2\phi(2)>0.05,\qquad
 w(d)=\phi(2)^TA_2\phi(d)/a_2 .
$$
The verifier checks $w\ge1$ on near radii and $w\ge0$ on far radii. The same radial comparison with [frame.json](frame.json) gives
$$
 F(d)\ge r_*\mathbf1_{d\le A}+0.001w(d),
 \qquad C(c_0)+45r_*>-0.046 .
$$
Hence $\sum w(d_i)<47$. Since $\|U_2\|^2/2<0.001$, Cauchy–Schwarz against $A_2^{1/2}\phi(2)\otimes Y_2(v)$ gives
$$
 \left|\sum_i w(d_i)G_2(v_i\cdot v)\right|
 \le\sqrt{0.002/a_2}<0.2
$$
for every unit $v$. As $G_2(t)=(5t^2-1)/4$, the Gram matrix of the near directions has largest eigenvalue at most $(47+0.8)/5=9.56$. This uses the equal nonzero spectra of a Gram matrix and its frame operator.

In fact for each $1\le l\le6$ the matrix $(G_l(u_{ij}))$ on near indices has operator norm at most $18=45/(5/2)$. For $l\ge2$ use
$$
 tG_{l-1}(t)=\frac{l+2}{2l+1}G_l(t)+\frac{l-1}{2l+1}G_{l-2}(t).
$$
The left matrix is bounded above by $9.56 I$ by the Schur product theorem applied to $9.56I-(u_{ij})$ and $(G_{l-1}(u_{ij}))$. The other summand is positive semidefinite.

## Angular count at 45

For a near anchor $i$, put $P_{il}=\sum_k G_l(u_{ik})\phi(d_k)$ over the entire star. Set $\theta=1/5$, $s_0=5/2$. By the frame estimate just proved,
$$
 \tfrac{1-\theta}{2}\|U_l\|^2
 \ge \frac1n\sum_{i\ \mathrm{near}}
     \frac{(1-\theta)s_0}{2}\ P_{il}^TA_lP_{il}.
$$
Indeed the projection of $U_l$ against $Y_l(v_i)$ in its second factor is $A_l^{1/2}P_{il}$. The frame operator on that factor is bounded by $n/s_0$.

For the remaining portion of the quadratic form, choose common vectors $a_l$ and numbers $\beta_l\ge\|a_l\|_{l,*}^2/(2n\theta)$. Then
$$
 \tfrac{\theta}{2}\|U_l\|^2
 \ge \frac1n\sum_{i\ \mathrm{near}}\left[
 a_l^TP_{il}-\beta_l\sum_{k\ \mathrm{near}}G_l(u_{ik})\right].
$$
This follows by completing the square with shift $A_l^{-1/2}a_l\otimes\sum_{i\ \mathrm{near}}Y_l(v_i)/(n\theta)$. Increasing $\beta_l$ preserves the total inequality since the double sum is nonnegative.

For each anchor, count other near directions with $u_{ik}\ge0.42$. Use one witness when this count is at most 14 and another when it is at least 15. The first two rows of [rowdata.json](rowdata.json) encode respectively $c_0,\ldots,c_6$, three vectors $b_j$ of sizes $15,7,7$ and three scalars $s,r,t'$. The last row gives $a_1,\ldots,a_6,\beta_1,\ldots,\beta_6$, with the $\beta$'s grouped at the end. The unit throughout is $10^{-14}$.

The [row verifier](rowcheck.py) proves the common quadratic bounds above and, with $k_*=14$ or $15$ respectively,
$$
 C(c_0)-\sum_{l=1}^6\frac{\|c_l\|_{l,*}^2}{2(1-\theta)s_0}
 -\frac3{2n}\sum_{j=0}^2 b_j^TB_j^{-1}b_j
 +s+44r+k_*t'>0.000550 .
$$
The scalar $t'$ is negative for the first witness and positive for the second. Let $I(d)$ indicate a near radius and write $s_j$ for the shell endpoints $2.14,2.25,2.5$. Define
$$
\begin{aligned}
 Y(d,u)={}&c_0^T\phi(d)-D(d)\\
 &+\sum_{l=1}^6 G_l(u)\left[(c_l+a_l)^T\phi(d)-I(d)\beta_l\right]
 +\sum_{j:d<s_j} b_j^T\ell_j(u)\\
 &+I(d)\left[\tfrac n2 R(u)-0.03(d-2)
       +0.06\,\mathbf1_{u\ne1}(u-1/2)_+\right].
\end{aligned}
$$
Here $R$ is the [step function in the pair proof](PAIRS.md), with $R(1)=0$. The verified bounds are $Y(d,1)\ge s$ for near radii, $Y(d,u)\ge r+t'\mathbf1_{u\ge0.42}$ for near radii and $-1\le u\le0.505$, and $Y(d,u)\ge0$ for far radii and $-1\le u\le0.66$. Both angle limits follow by $\alpha$.

Sum over neighbors with $u=u_{ik}$ including anchor $i$ and use the sign of $t'$. Average over the near anchors. The $Q_0$ and projected quadratic comparisons apply separately with each witness by completing squares, as does the comparison of $nH_{ij}^TB_jH_{ij}/6$ with $b_j^T H_{ij}-3b_j^TB_j^{-1}b_j/(2n)$. Every near anchor belongs to all three shells. The common quadratic comparisons apply to the average. Each near pair contributes twice to the angular sums. Moving the two terms with $0.03$ and $0.06$ to the opposite side gives exactly [(4)](README.md#accounting).

## Exact comparisons

The polynomial signs are checked on partitions of the indicated intervals. For degree $m$ the monomial $x^k$ on $[a,b]$ has Bernstein coefficients
$$
 \sum_r\binom{i}{r}\binom{m-i}{k-r} b^r a^{k-r}/\binom{m}{k},
 \quad 0\le i\le m.
$$
This follows by substituting $a(1-z)+bz$ and multiplying by $(1-z+z)^{m-k}$. Apply the transform separately on each axis. Nonnegative coefficients suffice by nonnegativity of the basis. [common.py](common.py) constructs these rational matrices, along with the normalized orthogonal polynomials and the exact matrices of Li.
