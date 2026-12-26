# An exponential angular multiplier

**Theorem.** Fix $\gamma>0$. There is $c_\gamma>0$ such that, if $k/n\to\gamma$ and $s_0$ is the largest zero of $K_{k-1}$, the spherical code size in dimension $n$ satisfies, for all sufficiently large $n$,
$$
 A(n,s_0)\le e^{-c_\gamma n} K_{k-1}(1).
$$
In particular for $\sigma=2\sqrt{\gamma(1+\gamma)}/(1+2\gamma)<1/2$ the unrestricted packing density satisfies
$$
 \Delta_n\le e^{-c_\gamma n} K_{k-1}(1)
                ((1-s_0)/2)^{n/2}.
$$
This strengthens the [fixed powers argument](powers.md). The reference exponent is the classical Jacobi endpoint exponent. The proof gives existence of a positive saving, with no numerical optimization and no comparison to the best current asymptotic bounds.

## Setup

Use the notation and formulas (1), (2), (4), (5) of [fixed powers](powers.md), recalled here. The coefficient $[f]_l$ is in the addition-kernel basis $H_l=h_lG_l$. Write $T$ for the matrix of multiplication by $t$,
$$
 (TX)_l=\frac{l X_{l-1}+(n+l-2) X_{l+1}}{n+2l-2}.
$$
It is entrywise nonnegative and has row sums one. Write
$$
 r=\sqrt{\gamma/(1+\gamma)},\quad \beta=r/(1+r^2)=\sigma/2,\quad u=1/r,
 \qquad R=H_k+u H_{k-1}.
$$
Let $s$ be the largest zero of $R$. We have $s>s_0$, $s\to\sigma$, and
$$
 p=R/(t-s)=\sum_{j=1}^k a_j H_{k-j},\quad F=Rp,\quad C=(t+s)R^2=(t^2-s^2)F.
$$
The $a_j$ are strictly positive. For fixed $j$, $a_j\to (2j-1)/(\beta r^j)$. In particular $F,C$ have nonnegative coefficients for large $n$. In matrix expressions we identify polynomials with their coefficient vectors.

Choose a large positive integer $q$ and a small constant $\epsilon>0$, in that order. Set
$$
 M=2\lfloor\epsilon n\rfloor,\quad J=qM,\quad N=M+J,\quad L=2N,
 \qquad
 y(x)=(1-x)^M\sum_{j=0}^J\binom{M+j-1}{j}x^j,
 \qquad P(x)=\frac{y(x)-y(s^2)}{x-s^2}.
$$
The proposed polynomial is
$$
 \mathcal J=(y(t^2)+e^{-M}(1+t^{2L+2})) F. \tag{10}
$$
The multiplier is nonnegative on $[-1,1]$ and has value $2e^{-M}$ at one. Thus $\mathcal J\le0$ on $[-1,s]$. We prove its coefficients nonnegative and $[\mathcal J]_0\gg h_k$. This suffices since $F(1)\asymp h_k^2$ and $h_k\asymp K_{k-1}(1)$, just as in [fixed powers](powers.md). Ordinary projection then gives the packing assertion.

We repeatedly use
$$
 y(T^2) F = y(s^2) F + P(T^2) C. \tag{11}
$$
For $B>0$ write $\|P\|_B=\sum |P_j| B^j$, using monomial coefficients. For $s^2\le B$,
$$
 \|P\|_B\le \sum_{i\ge1}i|y_i|B^{i-1}
       =M\binom{M+J}{J} B^J (1+B)^{M-1}. \tag{12}
$$
The inequality follows by taking the divided difference of each monomial. The identity follows by telescoping in $y'(x)=-M\binom{M+J}{J}x^J(1-x)^{M-1}$. In particular $\|P\|_1\le e^{b M}$ with $b$ depending only on $q$ for all large $M$.

## Low indices

Let $b_l(i,j)=[H_iH_j]_l$, given explicitly by (4) of [fixed powers](powers.md). Define $B_l=b_l(k,k)$ for even $l$ and $B_l=b_l(k,k-1)/r$ for odd $l$. Fix $\sigma^2<\tau<1$. There are constants $a>0$, $A>0$ and $\delta>0$ such that for $0\le l\le2\delta n$ and all sufficiently large $n$,
$$
 [F]_l\ge a B_l,\qquad [C]_l\le A B_l,\qquad (T^2 B)_l\le \tau B_l. \tag{13}
$$
For the first two inequalities use the positive $a_1H_{k-1}$ term and the fixed-shift formula (9) in [fixed powers](powers.md), along any sequence $l/n\to0$. For the last, cancellation in (4) on such a sequence gives
$$
 \frac{B_{l+2}}{B_l}=(1+o(1))\,\sigma^2
  \frac{(l+1)(l+2)}{4(\lfloor l/2\rfloor+1)(\lceil l/2\rceil+1)}.
$$
Indeed the rising factors at the two small indices $\lfloor l/2\rfloor,\lceil l/2\rceil$ each gain an asymptotic $n/2$ in the numerator, the ratio $h_l/h_{l+2}$ supplies $(l+1)(l+2)/n^2$ up to relative $o(1)$, and the remaining ratios tend jointly to $\sigma^2$. The displayed fraction lies between $1/2$ and one. In $T^2$ the coefficient of shift $+2$ tends to one, and that of each other shift tends to zero, with the reverse ratio bounded when needed. This proves (13) along sequences tending to zero and therefore on some fixed neighborhood by contradiction.

Choose $q$ so large that $e(1+q)\tau^q(1+\tau)<1$. By $\binom{M+J}M\le(e(1+q))^M$, (12) gives $\|P\|_\tau=o(1)$, hence also $y(s^2)=1+o(1)$ since $y(0)=1$. For $l\le\delta n$, taking $2N\le\delta n$, iteration of (13) gives $[t^{2j} C]_l\le A\tau^j B_l$ for $0\le j<N$. Thus (11) gives positivity and in particular $[\mathcal J]_0\gg B_0=h_k$.

## High indices

For any prescribed $0<\rho<1$ we can decrease $\delta>0$ so that
$$
 [C]_{l+2}\le\rho [C]_l\qquad (l/n\ge 2\gamma-2\delta)
 \tag{14}
$$
for large $n$. In fact, for $l/n\to2\gamma$ the ratio for each product in $R^2$ tends to zero wherever defined. The factor $(Q-l)/(\lambda+Q-l-1)$ tends to zero, with $Q=(i+j+l)/2$, $\lambda=(n-2)/2$, and all the remaining ratios in (4) are bounded. Missing terms above a product's degree stay zero. The same holds for $C=(t+s)R^2$ since weights in $T$ are bounded above and away from zero at this end. This proves (14) by the same sequential argument.

Consider now $l/n\ge 2\gamma-\delta$ through degree $2k+1+2L$ of (10). Take $2L\le\delta n$, and $\delta<\gamma/4$. The weight of a step $-1$ in $T$ on this range, including the $2L$ preceding indices, is at least some $a_0>0$ depending only on $\gamma$. The term $t^{2L+2}F=t^{2L}(C+s^2 F)$ contributes at least $a_0^{2L}[C]_{l-2L}$ before weighting. On the other hand, (14) and stochasticity give
$$
 \left|[P(t^2)C]_l\right|
    \le e^{bM}\rho^{L-N}[C]_{l-2L}.
$$
Indeed all shifts for $P$ have even size at most $2N$. Choose $\rho$ so small that $e^{bM}\rho^{L-N}<e^{-M}a_0^{2L}$, possible since $L=2N=2(1+q)M$. This choice precedes the final choice of $\delta$ and $\epsilon$. Equations (10) and (11) give nonnegativity in this range.

## A local estimate in the interior

Fix a compact interval $I$ in $(0,2\gamma)$. For $l/n\in I$ and $i/n,j/n$ sufficiently close to $\gamma$, let $b_l=b_l(i,j)$. For any prescribed $K>0$, for all sufficiently small $\epsilon>0$ we have
$$
 [ (1-t^2)^M H_iH_j ]_l\ge -e^{-KM} b_l. \tag{15}
$$
Here and below the allowable neighborhoods of $i/n,j/n$ can be chosen before $K$. Opposite parity gives zero. Otherwise the coefficients $b_l$ are positive on a slightly enlarged region. Put $z=l/n$ and $h=2/n$. Conjugate $I_d-T^2$, where $I_d$ denotes the identity, by the diagonal sequence $b_l$. The resulting action is
$$
 U f(z)=v(z) f(z)+\sum_{\pm} w_\pm(z)(f(z\pm h)-f(z)).
 \tag{16}
$$
The functions $v,w_\pm$ are real rational functions of $z$, with additional parameters $i/n,j/n,1/n$, uniformly analytic and bounded on a complex neighborhood of the enlarged interval. This follows by cancellation in (4) for the ratios $b_{l\pm2}/b_l$ as in the fixed powers proof. All scaled factorial arguments are bounded away from zero. We need $(U^M1)(z)\ge-e^{-KM}$.

For an analytic germ about a given real $z_0\in I$, write $|f|_R=\sum_{j\ge0}|f_j|R^j$ using Taylor coefficients at $z_0$. These norms are submultiplicative. The coefficients in (16) and their first derivatives have bounded norms on a uniform small radius. For $R'=R-A h\ge0$, $A\ge1$, one has
$$
 |f(\cdot\pm h)-f|_{R'}\le |f|_{R'+h}-|f|_{R'}
      \le A^{-1}(|f|_R-|f|_{R'}). \tag{17}
$$
This follows by the binomial theorem and convexity of the norm in its radius.

**Small row sum.** If $|v(z_0)|\le e^{-K}/4$, choose a fixed small radius $R_0>0$ so that $|v|_{R_0}\le e^{-K}/2$. By (16) and (17) choose $A$ sufficiently large that $|Uf|_{R'}\le e^{-K}|f|_R$ for every $R\le R_0$ with $R'\ge0$. Ensure $MAh<R_0/2$ by decreasing $\epsilon$. Iteration gives $|(U^M1)(z_0)|\le e^{-KM}$.

**Row sum away from zero.** Suppose $|v(z_0)|>e^{-K}/4$. Choose a uniform $R_0$ so that $v$ is invertible there with bounded inverse norm, by the geometric series around $v(z_0)$. Write $f_j=U^j1$ and track the two ratios
$$
 D_{j,\pm}(z)=f_j(z\pm h)/f_j(z)-1,\qquad
 S_j(R)=|D_{j,+}|_R+|D_{j,-}|_R.
$$
Initially these vanish. Put $H_j=v+\sum_\pm w_\pm D_{j,\pm}$. Then $f_{j+1}=H_j f_j$, and
$$
 D_{j+1,\pm}=D_{j,\pm}+(1+D_{j,\pm})
       \frac{H_j(\cdot\pm h)-H_j}{H_j}. \tag{18}
$$
If $S_j(R)\le\eta$ for a sufficiently small fixed $\eta>0$, the inverse of $H_j$ has bounded norm on radius $R$, and $H_j(z_0)$ has the same sign as $v(z_0)$. These statements follow by the geometric series again. In particular these identities define analytic ratios at the next step on $R'$. Equations (17) and (18) imply, with a uniform constant $B$ independent of $A$,
$$
 S_{j+1}(R')\le S_j(R') + B h+
           \frac BA (S_j(R)-S_j(R')).
$$
Indeed shifts of $v,w_\pm$ cost $O(h)$ in norm by the derivative bounds, and shifts of the ratios cost the differences in (17). All remaining factors including shifted ratios are bounded. Take $A\ge\max(1,B)$ to obtain $S_{j+1}(R')\le S_j(R)+Bh$. Choose $\epsilon$ so small that $MAh<R_0/2$ and $MBh<\eta$. Induction with radii $R_0-jAh$ justifies each inverse and ratio and preserves the sign of all $H_j(z_0)$ for $0\le j<M$. Since $M$ is even, $f_M(z_0)>0$.

The two cases prove (15) uniformly. Only shifts through $Mh$ occur in this argument, within the enlarged interval by the choice of $\epsilon$.

## Completing the middle range

It remains to consider $l/n\in I_0=[\delta,2\gamma-\delta]$. Apply (15) on $I=[\delta/2,2\gamma-\delta/2]$. Fix small neighborhoods of $i/n,j/n$ about $\gamma$ as there. For $l/n\in I_0$ all shifts through $2J$ stay in $I$ when $\epsilon$ is small enough. The conjugated matrix $T^2$ has row sums bounded by some fixed $W\ge1$ throughout $I$. Hence
$$
 \left[ y(t^2)H_iH_j\right]_l
 \ge -e^{-KM}\sum_{d=0}^{J}\binom{M+d-1}d W^d\,b_l(i,j)
 \ge -e^{-2M} b_l(i,j). \tag{19}
$$
In the first inequality we apply the polynomial with nonnegative coefficients in $T^2$ to the estimate (15) at the shifted indices. In the second choose $K$ larger than $2+(1+q)\log 2+q\log W$, using the sum of the binomial coefficients. This choice precedes the final choice of $\epsilon$.

We justify retaining only the top part of $p$ when applying (19). Set $p_*=\sum_{j=1}^D a_j H_{k-j}$, $D=\lfloor\alpha n\rfloor$, $F_*=Rp_*$ for sufficiently small fixed $\alpha>0$. By (5) in [fixed powers](powers.md), on $I$ there exist $\theta<r^2$ and $\rho_1>1/r$ with $\rho_1\sqrt\theta<1$ such that
$$
 b_l(i,j-2)\le\theta b_l(i,j),\qquad a_d=O(\rho_1^d)
 \tag{20}
$$
for $i=k,k-1$, $k-D-1\le j\le k$, $1\le d\le D$. For the first inequality use continuity of the ratio in the scaled indices on admissible parity. For the second, the two-dimensional recurrence matrices for $a_d$ are arbitrarily close to the limiting matrix with repeated eigenvalue $1/r$ when $\alpha$ is small and $n$ is large. Choose a fixed norm in which that limiting matrix has operator norm strictly below $\rho_1$, using a rescaled Jordan basis. Take $\alpha$ small enough for both estimates and for (19) to apply to every product in $F_*$.

The degree recurrence gives
$$
 C-(t^2-s^2)F_*=(t+s)R(R-(t-s)p_*).
$$
The last parenthesis has only indices $k-D,k-D-1$, with coefficients $O(\rho_1^D)$ by (20). At each $l'$ with $l'/n\in I$, pairing those terms with $R$ gives coefficients of absolute value at most
$$
 O((\rho_1\sqrt\theta)^D)[F]_{l'}.
$$
This follows by iterating the first inequality in (20) from $j=k-1$ or $k-2$. The starting terms occur with coefficients bounded below in $F$ by (2). For transfer across $O(M)$ indices use just these starting terms, as follows. At neighboring output indices in $I$, any two admissible starting coefficients $b_{l'}(i,j)$, $b_{l'\pm1}(i',j')$ with $i,i'\in\{k,k-1\}$, $j,j'\in\{k-1,k-2\}$ have bounded ratios in either direction by cancellation in (4), since all factorial arguments are of order $n$ with bounded shifts. The same holds at the same output index. Thus each starting coefficient at $|l'-l|\le 2N+1$ is at most $e^{O(M)}[F]_l$ uniformly for $l/n\in I_0$. Multiplication by $(t+s)P(t^2)$ takes only such shifts and has absolute row sums bounded by $2e^{bM}$ by (12). Consequently
$$
 |[P(t^2)(C-(t^2-s^2)F_*)]_l|
    \le e^{O(M)} (\rho_1\sqrt\theta)^D [F]_l
    \le e^{-2M}[F]_l
$$
for sufficiently small $\epsilon$ since $D\sim\alpha n$ and all constants in $O(M)$ are independent of $\epsilon$.

Finally
$$
 y(t^2)F=y(t^2)F_* + y(s^2)(F-F_*) +
            P(t^2)(C-(t^2-s^2)F_*).
$$
The first term has coefficient at least $-e^{-2M}[F_*]_l$ by (19). The second has nonnegative coefficients. Our error bound on the last term therefore gives $[y(t^2)F]_l\ge-2e^{-2M}[F]_l$. The correction in (10) suffices for all large $n$.

Every smallness requirement on $\epsilon$ is a fixed positive upper bound after choosing the preceding constants. We may take $c_\gamma=\epsilon$ since $M=2\lfloor\epsilon n\rfloor$ absorbs fixed factors. This proves the theorem.
