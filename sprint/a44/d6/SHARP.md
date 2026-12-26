# More slack from ordered triangles in dimension six

Use [a45's finite-star inequality and witnesses](../../a45/README.md) at commit 29ac095. We keep its charges, including $W_*$ starting at $u=0.20$, and its angular tolerances $0.0002,0.0004$. All terms below are in millionths. The following comparison raises the finite-star gain to **3090.5**. Its numerical inputs are verified by [audit.py](audit.py).

## Triple slack throughout a clique

We strengthen [the regular comparison](../../a45/TRIPLES.md). Use its notation locally. For all three near cosines in $[0.48,0.51]$, the slack $\tau$ is greater than **0.333**. This interval covers every three-clique of the graph used to count four-cap overlaps. The key facts are a sharper regular value and a tighter bound on the change of the inverse plane heights.

At the regular point [angular6.py](angular6.py) uses [the Hermite upper bound](LI.md) with three double nodes. In the notation of a45 it gives $C_0<52$ and $C_0\mathbb E F(0.17q_0)<44.025$. Direct evaluation gives $10^6 f(1/2,1/2,1/2)<-44.358$ for the **sum** of Li's kernels at that point. On the enlarged cube each of the three derivatives of $10^6 f$ has magnitude below $119$, checked by differencing adjacent Bernstein coefficients and scaling by $12/0.03$.

Write $e_i=d_i-2,\ E=\sum_i e_i$, $T=G-G_0$, and $B_\pm=\sum_{i<j}(\pm T_{ij})_+$. Then $B_+\le E/2$ by the cosine law and $Z=E/2+B_-\le0.09$. As before, $h^\top G^{-1}h\ge1.5+Z/2$ by testing the quadratic at $\lambda_0=\mathbf1/2$. We use $\delta'=0.17-Z/2$ as the upper radial argument in the entire volume integral. The integral increases with this parameter, directly by the original cap integral in nonnegative slacks.

Put $b'=e/2-T\lambda_0$ and $\xi=\lambda-\lambda_0$. Here $\|T\|_\infty\le\min(0.04,Z)$ in row-sum norm, $\|b'\|_\infty\le0.03$, $\|b'\|_1\le 2Z$, and $\mathbf1^\top b'=Z-B_+\in[0,Z]$. In addition
$$
 -Z/2\le b'_i\le E/2+B_-/2\le Z,
 \qquad \|H_0 b'\|_\infty\le 2Z,
 \qquad H_0=2I-\mathbf1\mathbf1^\top/2 .
$$
Using $\xi=H_0 b'-H_0T\xi$ with contraction factor at most $0.1$ in both norms gives
$$
 \|\xi\|_\infty\le\min(0.084,2.23Z),\quad
 \|\xi\|_1\le5.56Z,\quad \mathbf1^\top\xi\ge-0.084 Z.
$$
The last estimate follows from $\mathbf1^\top H_0=\mathbf1^\top/2$ and $\sum_{ij}|T_{ij}|\le2Z$. Thus $\lambda_i>0$. By the second derivative on $|s|\le0.084$,
$\log(1+2s)\ge2s-2.89s^2$, hence $\sum_i\log(2\lambda_i)\ge-1.52Z$. Along the segment from $G_0$ to $G$ the least eigenvalue is at least $0.46$, so the inverse differs from $H_0$ in operator norm by at most $2(0.04)/0.46<0.18$. Each off-diagonal entry then has magnitude below $0.68$. Integrating the logarithmic determinant derivative gives
$\log(\det G/\det G_0)\ge-1.36 Z$. Consequently the prefactor with $\delta'$ is bounded above by
$$
 C_0\exp((-4.5/0.34+1.52+0.68)Z)\le C_0 e^{-11Z}.
$$

Now $H=G^{-1}\succeq H_0/(1+2Z)$. With $D=\operatorname{diag}(\lambda)$ we have $\|D^{-1}/2-I\|_2\le 4.46 Z/(1-0.168)<5.37Z$. Since $Q_0=4H_0$ has eigenvalues in $[2,8]$, expansion of the quadratic and Cauchy–Schwarz in the $Q_0$ norm give
$$
 q(x)\ge \frac{1-4(5.37)Z}{1+2Z}q_0(x)
 \ge (1-24Z)q_0(x).
$$
Hence $\delta' q(x)\ge(0.17-(0.5+24\cdot0.17)Z)q_0(x)$. The decreasing convex kernel $F$ has $F'(0)=-6/11$ and $\mathbb E q_0=2$. Thus its mean increases by at most $5Z$. Combining,
$$
 10^6\Pi^{(3)}\le (44.025+52\cdot5Z)e^{-11Z}
 \le44.025 e^{-5Z}\le44.025-150Z .
$$
The last inequality follows from $e^{-t}\le1/(1+t)$ and $Z\le0.09$. With the polynomial increase at most $119Z$, this proves the claimed slack.

## Combining the triangle and four-clique estimates

The [angular test](angular6.py) uses only $0.31$ of this when all cosines are at least $0.49$, and zero on any other three-clique. Every three-clique therefore leaves at least $\gamma=0.023$ available in addition to the angular bound. In particular its total value on the $79$ directions exceeds $2157.3+\gamma K_3/6$, using ordered clique counts.

Adopt the notation of [a45's clique proof](../../a45/CLIQUES.md), where $E$ now denotes the sum of positive angular excesses on edges. Write $a=h_*/24=0.1672/24,\ b=\gamma/6$, and
$$
 L=79[b_1(79c_0-h_0)-c_1 z_1^2].
$$
The constant terms in $aK_4+bK_3$ are $aK>498.7$ and $bL>69$. Use the three recurrences there before rounding the multipliers. Since $B,b_1,b_2$ are positive, the resulting costs for $H_0,H_1,H_2$ are respectively
$$
 d_0=2(aB+bb_1)<5.55,\quad
 d_1=28(ab_2+b)<3.10,\quad
 d_2=364a<2.54 .
$$
At each of $u=0.25,0.26,0.30,0.48$ the sum of the three positive parts of $y_j(u)$ weighted by $5.55,3.10,2.54$ is less than $0.6,0.9,2,10$ respectively. Monotonicity therefore charges all nonedges to $W_*$. Including the four-cap integral errors with $v=0.1673$ and $E\le7\mathcal E$, the two remaining cost coefficients are
$$
 \begin{aligned}
 \mathcal E:\quad&7(10d_0+10d_1+13d_2)+36v\cdot850<6000,\\
 G:\quad&756(ab_2+b)+25d_2+36v\cdot91<700 .
 \end{aligned}
$$
The [clique check](cliques6.py) verifies these estimates. Thus $W_*$ on edges and $6000\mathcal E$ cover both costs. The radial bound for $79$ supplies $20000\mathcal E$ and its constant exceeds $365.5$. The full gain exceeds
$$
 365.5+2157.3+498.7+69=3090.5.
$$
All other cases in a45 already exceed this target, including $1399+1727$ with a middle mark and at least $75$ near directions, and $986+2157$ with $80$ near directions and no middle marks. [audit.py](audit.py) checks the endpoints.

