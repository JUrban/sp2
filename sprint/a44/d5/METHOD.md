# The angular argument

All gains, charges and slacks below are in millionths. The matrices $B_{jl}$ retain Li's original units. The notation for the spherical harmonics and the decomposition of the cap-union slack is that of [the independent D5 checks](../LI.md). At a fixed center let $d_i$ be the radii of neighbors, $v_i$ their unit directions and $u_{ij}=v_i\cdot v_j$. A near radius is in $[2,2.01]$. Write $e_i=d_i-2$.

## Regular triples

We use triples of near neighbors, sometimes also allowing either one member with radius up to $2.03$ or two members with radii up to $2.02$. The angles $x\le y\le z$ are the sorted direction cosines of their three pairs. They satisfy
$$
 u_{ij}\le\tfrac12+(e_i+e_j)/4,
$$
by the cosine law as in [a31](../../a31/CLIQUES.md). In particular $z\le0.505$ in the near set and $z\le0.51$ with the extra members.

Let $L$ be $10^6$ times the sum of Li's three symmetrized kernels on these directions. The triple slack is $\tau=-L-10^6\Pi^{(3)}$, where $\Pi^{(3)}$ denotes the common cap volume. It is nonnegative by Li's signs. Define $\sigma$ by the following lower bounds on $\tau$.

* For $x\le0.224$ or $x+y+z\le1.16$, take $\sigma=-L$. The volume vanishes by weighted Cauchy–Schwarz. For the sum condition use equal weights and $9>1.69(3+2\cdot1.16)$. For the other condition, assign weights $5,5$ to the pair with cosine $x$ and $2$ to the third. For a common point the square of the weighted sum of heights would be at most $1.69$ times the squared length of the weighted sum of directions. With $x=u_{12}$, the left side is at least $144+60(e_1+e_2)+24e_3$ and the right side is at most $1.69[85.2+5(e_1+e_2)+10e_3]$.
* For $x\ge0.49$, take $\sigma=0.15$. The proof follows below.
* Elsewhere take $\sigma=0$.

For the second comparison, let $G$ be the Gram matrix of the three directions, $h=\mathbf1+e/2$ their cap thresholds, $H=G^{-1}$ and $\lambda=Hh$. Subscript $0$ denotes the regular point at radii two and mutual cosines $1/2$. Here $H_0=2I-\mathbf1\mathbf1^\top/2$ and $\lambda_0=\mathbf1/2$. For the perturbation $T=G-G_0$, write $B_\pm=\sum_{i<j}(\pm T_{ij})_+$, $E=\sum e_i$, $Z=E/2+B_-$. We have $B_+\le E/2$, $Z\le0.055$ and the row-sum norm of $T$ is bounded by $\min(0.02,Z)$. The quadratic variational bound at $\lambda_0$ gives
$$
 h^\top Hh\ge 2h^\top\lambda_0-\lambda_0^\top G\lambda_0
 =1.5+E/2+(B_--B_+)/2\ge1.5+Z/2 .
$$
Thus the volume integral can use the enlarged radial parameter $\delta'=0.19-Z/2$ in place of $1.69-h^\top Hh$. This monotonicity follows before scaling the integral in the three nonnegative plane slacks.

Put $b=e/2-T\lambda_0$ and $\xi=\lambda-\lambda_0$. Then $\|b\|_1\le2Z$, $0\le\sum b_i=Z-B_+\le Z$ and $-Z/2\le b_i\le Z$, so $\|H_0b\|_\infty\le2Z$. The sharper absolute bound uses
$$
 (H_0b)_i=b_i+(e_i-e_j-e_k)/4+T_{jk}/2 .
$$
Here $-(e_j+e_k)/8\le b_i\le0.025$, $e_i\le0.03$, $e_j+e_k\le0.04$ and $-0.01\le T_{jk}\le(e_j+e_k)/4$. In particular $\|H_0b\|_\infty\le0.0325$. Applying $\xi=H_0b-H_0T\xi$ in both norms with contraction factor $0.05$ gives
$$
 \|\xi\|_\infty\le\min(0.035,2.106 Z),\qquad
 \|\xi\|_1\le5.27 Z,\qquad \sum\xi_i\ge-0.035 Z .
$$
The sum bound follows using $\mathbf1^\top H_0=\mathbf1^\top/2$ and $\sum_{ij}|T_{ij}|\le2Z$. Thus $\lambda_i>0$. By Taylor's inequality $\log(1+2s)\ge2s-2.313 s^2$ for $|s|\le0.035$, so $\sum_i\log(2\lambda_i)\ge-0.5Z$. Along the interpolation from $G_0$ to $G$, the inverse differs from $H_0$ by at most $2(0.02)/0.48<0.1$ in operator norm. Its off-diagonal entries have magnitude below $0.6$. Integrating the logarithmic determinant derivative gives $\log(\det G/\det G_0)\ge-1.2Z$.

Using the [three-cap formula and Hermite estimate](../LI.md), let $D=\operatorname{diag}(\lambda)$, $q(r)=r^\top D^{-1}HD^{-1}r$ on the uniform two-simplex. The upper volume at $\delta'$ in millionths is
$$
 C\mathbb E F(\delta' q),\qquad C=\frac{10^6\pi(\delta')^4}{192\sqrt{\det G}\prod_i\lambda_i}.
$$
The estimates just obtained give $C\le C_0\exp[(-4/0.38+0.5+0.6)Z]\le C_0 e^{-9.42Z}$. Also $H\succeq H_0/(1+2Z)$ and $\|D^{-1}/2-I\|\le4.53Z$. Since $4H_0$ has eigenvalues in $[2,8]$, expansion of the quadratic and Cauchy–Schwarz bound its relative cross term by $4(4.53)Z$. Hence $q\ge(1-20.2 Z)q_0$.

The decreasing convex function $F$ has $F'(0)=-3/5$, and $\mathbb E q_0=2$. The increase in its mean is at most $1.2(0.5+0.19\cdot20.2) Z<5.206 Z$. The regular bound uses the degree-six Hermite upper polynomial from [triplevolume.py](../triplevolume.py). It gives $C_0<241.251$ and $C_0\mathbb E F(0.19q_0)<198.346$. Thus
$$
 10^6\Pi^{(3)}\le(198.346+241.251\cdot5.206Z)e^{-9.42Z}
 \le198.346 e^{-3.08Z}\le198.346-515 Z .
$$
The last step uses $e^{-t}\le1/(1+t)$. At the regular point $L<-198.523$ and all three first derivatives in the cube $[0.49,0.51]^3$ have magnitude below $515$. These are exact checks by power evaluation and differencing adjacent Bernstein entries, multiplying by $14/0.02$. Since $B_++B_-\le Z$, this proves the required slack.

## Signed three-point test

Let $S$ be a set of $n$ directions as above and let $q(u)$ now denote the angular price from [charges.py](charges.py). In the larger domain continue its last affine piece up to $0.51$. Take the lower adjoining value at a discontinuity. A certificate consists of symmetric matrices $F_l$ of sizes $15-l$, $0\le l\le14$, sixteen nonnegative numbers $g_l$ indexed from one, and a scalar $r$. Write $b_l$ for the column of Chebyshev polynomials through degree $14-l$, and $G_l^d$ for normalized spherical polynomials in dimension $d$. Form
$$
 W(x,y,z)=\frac13\sum_{\rm cyc}\sum_l b_l(x)^\top F_l b_l(y)
 ((1-x^2)(1-y^2))^{l/2}
 G_l^4\left(\frac{z-xy}{\sqrt{(1-x^2)(1-y^2)}}\right)
$$
using polynomial continuation. Put
$$
 P(u)=W(1,u,u)+r+\sum_{l=1}^{16}g_l G_l^5(u),\qquad
 c=W(1,1,1)/6+\sum_l g_l/2 .
$$
We check for every legal triple
$$
 W(x,y,z)+\frac{1}{n-2}\sum_{u\in(x,y,z)}(P(u)-q(u))
 \le\sigma(x,y,z)+\varepsilon .\tag{A}
$$

The key freedom is to choose a list $I$ of Li shells for which **the whole shell equals $S$**. Require
$$
 F_l+10^6\sum_{j\in I} C_{jl} B_{jl} C_{jl}^\top\succeq0.
$$
Here $C_{jl}$ expresses Li's Legendre basis in the Chebyshev basis with zero padding, omitting blocks absent from the layer. The individual $F_l$ can be indefinite. For each fixed anchor the projected harmonic kernel is positive semidefinite by harmonic positivity on its four-dimensional orthogonal complement. Thus the ordered sum of $W$ over $S^3$, divided by six, plus the available Li quadratics $Q_I=10^6\sum_{j\in I}Q_3(Y_j)$ is nonnegative. Separating repetitions gives $nW(1,1,1)/6$ and $\sum_{i<j}W(1,u_{ij},u_{ij})$ plus the distinct triples. Adding half the full ordered pair sum for $g$ and summing (A) over unordered triples proves
$$
 Q_I+\sum_{i<j}q(u_{ij})+\sum_{i<j<k}\tau_{ijk}
 \ge {n\choose2}r-nc-{n\choose3}\varepsilon .
$$
For $I=\varnothing$ this also extends to larger sets by averaging over subsets. At size $N\ge n$ the lower bound is multiplied by $\binom N2/\binom n2$, since after this scaling the coefficient of every pair is one and that of every triple is $(n-2)/(N-2)\le1$. This argument allows signed $q$ because the triple slack is nonnegative.

## Polynomial verification

[The checker](angular.py) forms exact rational trivariate power coefficients of $W,L$, reads each PSD correction in the same basis as the witness, and checks strict positive definiteness by coefficient signs of the characteristic polynomial. The residual $(P-q)/(n-2)$ on each charge piece can have degree 28. After linear rescaling it is interpolated at 15 rational nodes. The degree-14 polynomial plus the largest upper Bernstein coefficient of the difference over 16 subintervals is a rigorous upper polynomial. The test further splits a piece if needed.

Each sorted product of intervals uses two Bernstein tensors. One contains $W$, the other $W+L$, each with all three univariate charges added. Entries are rounded upward on a $2^{-28}$ grid. We accept if the maximum of the first tensor is below the available tolerance, increased by $0.15$ on the regular cube. In the zero-volume region the second tensor also suffices with the same tolerance. Boxes disjoint from the sorted domain or with strictly negative Gram determinant are discarded as in [triplepoly.py](../triplepoly.py). Otherwise the longest coordinate is bisected, rounding upward after each dyadic subdivision. The initial sums fit below $2^{61}$ in absolute value. The fast integer split uses nonnegative row sums $2^{14}$ only when the input fits below $2^{48}$. In the remaining cases the successive averages keep the same magnitude bound. All accepted boxes therefore give one-sided enclosures.
