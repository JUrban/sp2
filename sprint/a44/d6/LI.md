# Independent replay of Li's dimension-six inequalities

The checker shares the design of [the D5 replay](../LI.md). This note gives the dimension-six changes. The common rational polynomial and Bernstein formulas, signs of coefficients of $\det(xI+A)$ for symmetric blocks, and Schur complement check are unchanged. [core.py](core.py) authenticates Li's D6 certificate against the archive receipt. Here $R^2=1.67$, radial breaks are $2,2.14,2.22,2.46,2R$, the last basis extends to $2.59$, and the Legendre block lengths are four. We use degrees $0,\ldots,14$ in the two-point kernel and maximum degrees $12,8,6$ in the three-point kernels, with transverse dimension five.

## Diagonal and tangent checks

For the single cap at distance $d$, put $w=8\pi^2/15,\ b^2=R^2-d^2/4$, $\theta=\arccos(d/(2R))$. The volume is $S=wR^6 I_6$ where
$$
 I_0=\theta,\qquad
 I_j=((j-1)I_{j-2}-\cos\theta\,\sin^{j-1}\theta)/j
$$
for $j=2,4,6$, by integrating $\sin^j t$ from zero to $\theta$. Its first two derivatives are $-wb^5/2,5wdb^3/8$. The third is $5wb(R^2-d^2)/8\le0$ on $[2,2R]$, so the quadratic Taylor polynomial from the left bounds the cap from above. [counts.py](counts.py) rounds each coefficient in powers of the nonnegative displacement up to a rational endpoint of an Arb enclosure. A final interval may extend above $2R$, where we only need the polynomial comparison to hold for the real domain up to $2R$. Adaptive rational Bernstein tests verify the diagonal sign and all tangent witnesses. Every closed segment is checked, including both formulas at a discontinuity.

## Pair signs

Write $h=d/2$, $k=e/2$, $s=\sqrt{1-u^2}$, $y=(k-hu)/s$, $b^2=R^2-h^2$. The [D5 argument](../LI.md) for zero overlap at $u\le0$ applies. Again every positive cosine tested is below $1/R$, so $k-hu,h-ku>0$. If $y\ge b$ the overlap is zero. Otherwise the volume is the sum over both orders of $h,k$ of
$$
 \frac{\pi^2}{12}\int_y^b\frac{h(b^2-t^2)^3}{h^2+t^2}\,dt
 =
 \frac{\pi^2}{12}
 \left[R^6(\arctan(b/h)-\arctan(y/h))-h(R^4 I_0+R^2 I_1+I_2)\right],
$$
where now $I_j=\int_y^b(b^2-t^2)^j\,dt$. Indeed, in the projection plane the wedge has polar angle between $\arctan(y/h)$ and $\arctan(b/h)$ and lower radial endpoint $h/\cos\alpha$. Integrate the perpendicular four-ball over the radial coordinate and put $t=h\tan\alpha$. Polynomial division gives the displayed expression. The derivatives in $u,d$ are $\pi^2(b^2-y^2)^3/(12s)$ and $-\pi^2 I_2/4$ on this region. See [a45's calculation](../../a45/PAIRS.md) for the derivative monotonicities.

[paircheck.py](paircheck.py) uses the uniform-error affine enclosure and nonnegative opposite-side multiplier of [the D5 replay](../LI.md) with fresh coefficients for each box. All rounded arithmetic after the rational root transform uses Arb at 176 bits. [li_pairs.py](li_pairs.py) covers every unordered segment pair, splitting the cosine at zero. The same code verifies a45's payments on smaller intervals, including both orders of angular break formulas through the adjoining closed pieces.

## Triple polynomials

[triplepoly.py](triplepoly.py) uses the [same cyclic polynomial construction](../LI.md) with the degrees and dimensions above. For each of the three tails the first traversal checks the sign of the kernel on ordered cosines in $[-1,1-2/s_j^2]^3$, where $s_j$ is the upper shell endpoint, discarding boxes of strictly negative determinant or impossible order. Root coefficients are rational and rounded upward at scale $2^{59}$. The second traversal on $[1/8,7/8]^3$ handles the positive-volume sign. Integer subdivision uses Python integers while any absolute coefficient reaches $2^{62}$. Smaller values use signed 64-bit midpoint averages, or dyadic matrix multiplication below $2^{62-n}$ in degree $n$, with the overflow bounds in the D5 note. The auxiliary angular test uses scale $2^{30}$.

## Triple geometry and Hermite upper bound

[li_triples.py](li_triples.py) uses the same shell split, null-volume tests and radial search as [in D5](../LI.md). In D6 all positive-volume cosines are at least $2/R^2-1>1/8$ and in the shells under test at most $1-2/2.46^2<0.68$. Positive definiteness on $[0,0.68]^3$ follows from the same corner check. Coordinatewise monotonicity of the volume holds again. With $r=R^2-x^\top G^{-1}x$ and $k=3/2$, the projected density is $4\pi r_+^k/(3\sqrt{\det G})$. Differentiating a symmetric off-diagonal entry,
$$
 \partial_{g_{ij}}\frac{r_+^k}{\sqrt{\det G}}
 =\frac{\partial_{x_i}\partial_{x_j}r_+^{k+1}}
 {(2k+2)\sqrt{\det G}} .
$$
Integrating over $x_i\ge h_i,x_j\ge h_j$ leaves a nonnegative boundary value. Common compact support locally in $G$ justifies differentiation and integration. Thus the upper angular corner suffices for volume throughout each box.

Use the notation of [a45's triple proof](../../a45/TRIPLES.md). [triplevolume.py](triplevolume.py) bounds the volume by the least pair volume if some $\lambda_i\le0$. For $\lambda_i>0$ the simplex substitution gives zero at $\delta\le0$ and otherwise
$$
 \frac{4\pi\delta^{9/2}}{945\sqrt{\det G}\prod_i\lambda_i}
 \mathbb E F(\delta q),
 \qquad
 F(c)=\frac{\int_0^\infty t^2(1-t-ct^2/4)_+^{3/2}\,dt}{\mathrm B(3,5/2)} .
$$
In the integral set $t=zy$, $z=2/(1+\sqrt{1+c})$, $\eta=1-z$. The parenthesis becomes $(1-y)(1+\eta y)$. The fourth Taylor polynomial of $(1+s)^{3/2}$ at zero is an upper bound for $s\ge0$ by the negative fifth derivative. Integrating gives
$$
 F(c)\le U(z)=z^3(1+9\eta/11+18\eta^2/143-2\eta^3/143+9\eta^4/2431).
$$
For $P_0=U$ and $P_{n+1}=z^3[(2-z)P_n'+2nP_n]$, the identity $z'=-z^3/(4(2-z))$ gives
$$
 (-1)^n\frac{d^n U(z(c))}{dc^n}
 =\frac{P_n(z)}{4^n(2-z)^{2n}} .
$$
The checker verifies $P_0$ through $P_7$ nonnegative on $[0,1]$ by rational Bernstein subdivision. Hence the chord bound and both Hermite upper bounds of [the D5 replay](../LI.md) apply to $U(z(c))$ on the exact range enclosure for $q$. The simple interpolation node is zero and the double nodes are $1/4,3/4$ or $1/6,1/2,5/6$ in the rescaled variable $(q-L)/(U_{\rm range}-L)$. The interpolation error has the sign of a nonpositive odd derivative times the rescaled variable and a product of squares. A Jensen check on the envelope only skips unsuccessful trials. Every acceptance uses an upper bound.

Finally if the largest radius is at least $2.46$, then the three-point blocks vanish and the common volume is zero. Indeed if a ball of radius $R$ contained the central site and three neighbors, let $P,Q$ be the squared half-lengths of the longest radial pair and the remaining pair. The distance between their midpoints has square at least $4-P-Q$ by averaging the cross-distances squared. It is at most $(\sqrt{R^2-P}+\sqrt{R^2-Q})^2$ by the common ball condition. Since $Q\ge1$, these force
$4P\le12-4/(R^2-1)<2.46^2$. Every point of a common cap intersection would center such a ball. This completes the coverage of the three-point test.

## Determinant multiplier for the angular sign

For the first traversal the checker also constructs an upward dyadic enclosure $D$ of the Bernstein coefficients of $2^{48}\det G$, in the same tensor degree as the upper coefficients $P$ of the scaled polynomial. Besides order tests, $\max D<0$ excludes a box. Otherwise, when $\max P>0$, any positive multiplier $m2^{-k}$ with
$$
 P_i + m 2^{-k} D_i \le 0
$$
at every tensor index proves the required sign on the feasible region, since $\det G\ge0$. This saves most subdivisions near the determinant boundary. The checker uses floating-point ratios only to propose the multiplier. It verifies the displayed inequalities for integers by moving the scaled term to the opposite side and rounding down with an arithmetic right shift. The call is restricted to fixed-width inputs of absolute value below $2^{62}$, and the maximum absolute product with $m$ is separately tested in Python integers. The two scale factors need no alignment, since a positive rescaling of the determinant changes only the free multiplier.

