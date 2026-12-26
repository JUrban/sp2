# A uniform degree estimate from the one-row construction

Here is a separate way to get the same bounded additive degree phenomenon, using the tangent harmonics in [OpenAI, Chapter 2, §§4–5](https://cdn.openai.com/pdf/ten-proofs-oai.pdf#page=51). The two details useful at fixed rank degree are a blockwise trace estimate and comparison with a shifted copy of the exact Gegenbauer path. These avoid losing a factor $n$ from the spectral gap. The strict exponential gain for small proportional rank degree is already implied by that reference.

Let $k/n\to\gamma>0$, $s_0$ be the largest zero of $K_{k-1}$, and $h_j(n)$ be the dimension of degree-$j$ spherical harmonics on $S^{n-1}$. Fix $C>2(1+2\gamma)$. There are constants $\delta>0$ and $B>0$ depending only on $\gamma,C$ such that for every sufficiently large $n$ and integer $1\le m\le\delta n$, with $h=\lceil Cm\rceil$ and $L=k-2+h$, a degree-at-most-$2L+1$ Delsarte polynomial gives
$$
 A(n,s_0)\le B\,\frac{h_L(n)}{m\, h_m(n-1)}. \tag{1}
$$
In particular this is $O_{\gamma,m}(K_{k-1}(1)n^{-m})$ for each fixed $m$ taking $C$ as a function of $\gamma$. Uniformly for the given range it is at most
$$
 B_1 K_{k-1}(1)\left(\frac{B_2 m}{n}\right)^m ,
$$
since $h_L(n)/h_{k-1}(n)\le B_3^h$ and $h_m(n-1)\ge (n-3)^m/m!$. Thus taking $m=\lfloor\delta' n\rfloor$ with sufficiently small fixed $\delta'>0$ already gives an exponential improvement on the specified endpoint. This is a different polynomial family from [the powers](../a06/powers.md).

## Finite path inequality

Write $V_i$ for degree-$i$ harmonics in dimension $n$, $D_i=h_i(n)$, $d=h_m(n-1)$ and take an integer interval $I\subset[m,\infty)$ with at least two elements, largest element $L$. For $i,i+1\in I$ put
$$
 b_i=\sqrt{\frac{(i+1)(i+n-2)}{(2i+n-2)(2i+n)}},
 \qquad
 B_{i,i+1}=B_{i+1,i}
 = b_i\left(1-\frac{m(m+n-3)}{(i+1)(i+n-2)}\right).
$$
All other entries of $B$ are zero. If $v_i>0$ on $I$, $0<s<1$, $Bv\ge s v$ componentwise and $v^\top(B-sI_{\rm id})v>0$, then
$$
 A(n,s)\le \frac{(1-s)(\sum_{i\in I}\sqrt{D_i}v_i)^2}{d\,v^\top(B-sI_{\rm id})v}. \tag{2}
$$
Here $I_{\rm id}$ denotes the identity matrix. This form allows a positive trial vector instead of a Perron eigenvector.

For completeness, the following verifies (2) using only harmonic kernels. Use probability measures on the spheres and real Hilbert spaces, with $n\ge5$. At each $x\in S^{n-1}$ let $E_x$ be degree-$m$ harmonics on the unit sphere of $x^\perp$. In coordinates $u=t x+\sqrt{1-t^2}\,\xi$ set
$$
 (\phi_{i,x}Y)(u)=p_{i-m}(t)(1-t^2)^{m/2}Y(\xi).
$$
Take $p_j$ to be the positive-leading orthonormal polynomials for $(1-t^2)^m d\mu(t)$, with $\mu$ the first-coordinate probability measure. Then $\phi_{i,x}$ is an isometry $E_x\to V_i$. Indeed it is polynomial of degree at most $i$ and orthogonal to lower degrees. In a monomial $t^a(1-t^2)^{b/2}\xi^\alpha$, $b=|\alpha|$, the tangential integral vanishes unless $b\ge m$ and $b-m$ is even. Otherwise the remaining radial test against $p_{i-m}$ has degree at most $a+b-m$ in the modified measure. Multiplication by $t$ has radial edge coefficients
$$
 \alpha_i=\sqrt{\frac{(i-m+1)(i+m+n-2)}{(2i+n-2)(2i+n)}}
$$
by the orthonormal Gegenbauer recurrence in dimension $n+2m$.

For neighbors $i,j$ define $M_{ij}:\mathbb R^n\otimes V_i\to V_j$ by projecting coordinate multiplication $(a\otimes f)(u)\mapsto \langle a,u\rangle f(u)$ onto $V_j$. By the addition formula, the kernel of coordinate multiplication followed by its adjoint on all of $L^2$ is $\langle u,v\rangle H_i(\langle u,v\rangle)$. Consequently
$$
 M_{ij}M_{ij'}^*=\mathbf 1_{j=j'}\,g_{ij}\operatorname{Id}_{V_j},
 \qquad g_{ij}=[tH_i]_j>0\quad(j=i\pm1).
$$
For distinct targets the formula means the zero map. Thus the maps $C_{ij}=M_{ij}^*/\sqrt{g_{ij}}$ have orthogonal images for common $i$ and are isometries. Moreover
$$
 C_{ij}^*(x\otimes\phi_{i,x}Y)=\sqrt{p_{ij}}\,\phi_{j,x}Y,\qquad
 p_{ij}=\alpha_{\min(i,j)}^2/g_{ij}.
$$
The recurrence gives $\sqrt{g_{i,i+1}g_{i+1,i}}=b_i$ and $g_{ij}D_j=g_{ji}D_i$, so $p_{ij}D_i=p_{ji}D_j$ and $\sqrt{p_{ij}p_{ji}}=B_{ij}$.

Put $V=\bigoplus_{i\in I}V_i$, $w_i=\sqrt{D_i}v_i$, $Z=\sum_i w_i$, and let $\Psi_x:E_x\to V$ be the isometry with components $\sqrt{w_i/Z}\,\phi_{i,x}$. Set $P_x=\Psi_x\Psi_x^*$ and $G(x,y)=\operatorname{tr}(P_xP_y)\ge0$. This is a polynomial in $\langle x,y\rangle$ of degree at most $2L$. To see this, the kernel of any block of $P_x$ is a scalar times the product of two radial polynomials and the degree-$m$ addition kernel on $x^\perp$, homogenized in the two projected arguments $u_\perp,v_\perp$. That last factor is a sum of powers of $\langle u_\perp,v_\perp\rangle$ and $\|u_\perp\|^2\|v_\perp\|^2$, giving degree at most $2m$ in $x$ on the unit sphere. The radial factors add at most $2(L-m)$. The inner product of two such kernels therefore has degree at most $2L$ in each base point separately. Rotation invariance and averaging over the transverse coordinates at fixed $\langle x,y\rangle$ give the univariate polynomial with the same degree bound.

For each $j\in I$ set
$$
 q_j=\sum_{i\sim j}p_{ij}w_i/w_j=(Bv)_j/v_j\ge s.
$$
Only neighbors in $I$ are used. Map $V$ isometrically into $\mathbb R^n\otimes V$ by the block maps
$$
 U_{ij}=\sqrt{\frac{p_{ij}w_i}{q_j w_j}}\, C_{ij}
$$
from $V_j$ to $\mathbb R^n\otimes V_i$, zero on nonedges. Orthogonality gives the isometry, and the contraction above gives $U^*(x\otimes\Psi_x)=\operatorname{diag}(\sqrt{q_j})\Psi_x$.

The kernel $\langle x,y\rangle G(x,y)$ is the Hilbert–Schmidt Gram kernel of $x\otimes P_x$. Projecting the range by $UU^*$ gives the Gram kernel of $\operatorname{diag}(\sqrt{q_j})P_x$, with positive semidefinite residual. Therefore $(\langle x,y\rangle-s)G(x,y)$ is a sum of this residual and the Gram kernels of block rows of $P_x$ with respective weights $q_j-s\ge0$. It is positive definite, and its sign on code pairs is correct. Its constant coefficient is at least
$$
 \sum_{j\in I}(q_j-s)\frac{(d w_j/Z)^2}{D_j}
 = \frac{d^2}{Z^2}v^\top(B-sI_{\rm id})v.
$$
Indeed the mean square in each row is the squared norm of the averaged row, bounded below using just the diagonal block whose trace is always $d w_j/Z$. This uses Cauchy–Schwarz separately in each $V_j$. The diagonal value of the polynomial is $(1-s)d$, proving (2).

## Shift comparison

Take $I=[h,L]\cap\mathbb Z$ where $h=\lceil Cm\rceil$. Let $B^0$ be the usual Gegenbauer path on $0,\ldots,k-2$ with off-diagonal entries $b_i$. Its largest eigenvalue $x$ is the largest zero of $H_{k-1}$, so $x>s_0$ and $x\to\sigma>0$. Uniformly for $0\le i\le k-3$ and $m\le\delta n$,
$$
 B_{i+h,i+h+1}\ \ge\ (1+c m/n)b_i \tag{3}
$$
for some $c>0$ and all sufficiently small fixed $\delta>0$. Indeed put $Q_i=(i+1)(i+n-2)$, $T=(n-2)(n-4)$ and $A=m(m+n-3)$. Since $b_i^2=Q_i/(4Q_i+T)$,
$$
 B_{i+h,i+h+1}^2-b_i^2
 \ \ge\ \frac{1}{4Q_{i+h}+T}
 \left(\frac{T h(2i+h+n-1)}{4Q_i+T}-2A\right).
$$
After division by $mn$, the parentheses are at least $C/(1+2\gamma)-2(1+\delta)-o(1)$ uniformly, since $4Q_i+T=(2i+n-2)(2i+n)$ and $h\ge Cm$. This has a positive margin by choice of $C,\delta$. The exterior denominator is $O(n^2)$ and $b_i\le1/2$, proving (3).

Let $v_{h+i}$ be the positive unit top eigenvector of $B^0$ shifted to $I$. Thus $Bv\ge(1+cm/n)xv$, giving a denominator quadratic form $\gg m/n$ at $s=s_0$. To finish (1) it remains to show
$$
 \sum_{i=0}^{k-2}\sqrt{D_{h+i}}\,v_{h+i}\ll\sqrt{D_L/n}. \tag{4}
$$
Write $\pi_i=\sqrt{D_i}G_i$ for the orthonormal harmonics in the coordinate variable. The eigenvector is proportional to $\pi_i(x)$, since $x$ is a zero of $\pi_{k-1}$. Christoffel–Darboux and $(1-x^2)G_{k-1}'(x)=(k-1)G_{k-2}(x)$ give exactly
$$
 v_L^2=\frac{\pi_{k-2}(x)}{b_{k-2}\pi_{k-1}'(x)}
       =\frac{(1-x^2)(n+2k-6)}{(k-1)(n+k-4)}=O(n^{-1}).
$$
For all $1\le j\le L$ the ratios $\sqrt{D_{j-1}/D_j}$ are bounded by some fixed $r_*<1$ by the binomial formula and $L=O(n)$. On the last $\lceil A_0\log n\rceil$ indices, the backward recurrence matrices for $v$ converge uniformly to the matrix with rows $(2,-1)$ and $(1,0)$. Its repeated eigenvalue is $1$. For any fixed $1<\rho<1/r_*$, rescale a Jordan basis so its operator norm is strictly less than $\rho$. The same norm bounds all these recurrence matrices by $\rho$ for large $n$. Starting with the zero exterior value and $v_L$ gives $v_{L-j}\ll \rho^j/\sqrt n$ in this range. The sum in (4) there is bounded by the geometric series of ratio $r_*\rho$. On the remaining indices use $v_{L-j}\le1$ and choose $A_0>1/(2\log(1/r_*))$. This proves (4), completing (1).
