# Fixed powers in an angular multiplier

**Theorem.** Let $k/n\to\gamma>0$ and let $s_0$ be the largest zero of the endpoint kernel $K_{k-1}$ in [the projection argument](../../weighted/README.md). Write $A(n,s)$ for the maximum size of a unit spherical code in $\mathbb R^n$ at inner products $\le s$. For **every fixed positive integer** $m$,
$$
 A(n,s_0)=O_{\gamma,m}\big(n^{-m} K_{k-1}(1)\big).
$$
If $\sigma=2\sqrt{\gamma(1+\gamma)}/(1+2\gamma)<1/2$, the unrestricted sphere packing density therefore satisfies
$$
 \Delta_n=O_{\gamma,m}\left(n^{-m}K_{k-1}(1)
             ((1-s_0)/2)^{n/2}\right).
$$
The second conclusion follows just by the ordinary projection onto a sphere used in [§1](../../weighted/README.md). These are comparisons to a specified endpoint formula. They make no claim of an improved exponential rate. The proof allows $m$ to be arbitrarily large but keeps it fixed as $n$ tends to infinity.

## Polynomial

Let $H_i=h_iG_i$ be the spherical harmonic addition kernel in the notation of the projection argument. Write $[f]_l$ for expansion coefficients in this basis. For normalized spherical measure $d\mu$, $\int H_i H_j\,d\mu=\delta_{ij} h_i$. The Gegenbauer recurrence gives
$$
 [tf]_l=\frac{l[f]_{l-1}+(n+l-2)[f]_{l+1}}{n+2l-2}. \tag{1}
$$
In particular this is a nonnegative matrix with row sums one. Put
$$
 r=\sqrt{\gamma/(1+\gamma)},\quad \beta=\frac{r}{1+r^2},\quad
 \sigma=2\beta,\quad u=1/r,\qquad R=H_k+uH_{k-1}.
$$
Let $s$ be the largest zero of $R$, and set $p=R/(t-s)$, $F=Rp$. Interlacing puts $s$ strictly between the largest zeros of $H_{k-1}$ and $H_k$, so $s>s_0$ by $K_{k-1}=\sum_{j<k}H_j$. Both bracketing zeros tend to $\sigma$ by the symmetric recurrence argument in [the audit](../../notes/audit-weighted.md). In fact the off-diagonal entries at indices $j/n\to x$ tend to $\sqrt{x(1+x)}/(1+2x)$, so row sums give the upper estimate and a constant vector on the last $\lfloor\sqrt n\rfloor$ rows gives the matching lower estimate.

The polynomial $p$ is orthogonal to $(t-s)q$ for $\deg q\le k-2$ under $d\mu$. Thus it is a positive multiple of the reproducing kernel through degree $k-1$ at $s$ (evaluate at $s$). Its expansion coefficients are positive by interlacing. Write
$$
 p=\sum_{j=1}^k a_j H_{k-j}.
$$
By (1), $a_1=(n+2k-2)/k$, and for each fixed $j\ge1$
$$
 a_j\to \frac{j+(j-1)ru}{\beta r^j}. \tag{2}
$$
Indeed, the coefficient equation for $H_{k-1}$ gives the limit for $a_2$, and the subsequent limiting recursion is $\beta r a_{j+1}=\sigma a_j-(\beta/r)a_{j-1}$ with a repeated root $1/r$.

For an integer $d$ to be chosen depending only on $m,\gamma$ define
$$
 y(x)=(1-x^d)^{2m},\quad
 P(x)=\frac{y(x)-y(s^2)}{x-s^2},\quad
 C=(t+s)R^2=(t^2-s^2)F.
$$
We will show that, for some constant $D>0$, all coefficients of
$$
 J=(y(t^2)+D n^{-m}) F
   =(y(s^2)+D n^{-m})F + P(t^2)C \tag{3}
$$
are nonnegative for sufficiently large $n$, with $[J]_0\gg h_k$. This suffices. Indeed $J\le0$ on $[-1,s]$, $J(1)=Dn^{-m}R(1)^2/(1-s)$, and $R(1)\asymp h_k\asymp K_{k-1}(1)$ by the binomial formulas. Summing $J$ over all ordered pairs of a code and using positive definiteness gives $A(n,s_0)\le J(1)/[J]_0$.

## Product coefficients

Here are the coefficient estimates used in the proof. Set $\lambda=(n-2)/2$, $q=(i+j+l)/2$, $b_l(i,j)=[H_iH_j]_l$. The triple product formula is
$$
 h_l b_l(i,j)=
 \frac{(\lambda+i)(\lambda+j)(\lambda+l)}{\lambda^3}
 \frac{(2\lambda)_q}{(\lambda+1)_q}
 \prod_{v\in(i,j,l)}\frac{(\lambda)_{q-v}}{(q-v)!}.
 \tag{4}
$$
The product counts repeated indices with multiplicity. The coefficient vanishes unless $q$ is integral and $q\ge\max(i,j,l)$. Here $(x)_q$ denotes a rising factorial. This is the usual Gegenbauer linearization formula. An elementary recurrence check is given [below](#checking-the-triple-product). In particular $F$ and $C$ have nonnegative coefficients.

For $l/n\to z$ with $0<z<2\gamma$, and $i/n,j/n\to\gamma$, the ratio
$$
 \frac{b_l(i,j-2)}{b_l(i,j)}
 \longrightarrow
 \eta(z)=
 \frac{1/2+\gamma+z/2}{1+\gamma+z/2}
 \frac{\gamma-z/2}{1/2+\gamma-z/2} < r^2 \tag{5}
$$
on the admissible parity. This follows by cancellation in (4). The function decreases strictly from $r^2$ since the logarithmic derivative of the first factor is smaller than the absolute logarithmic derivative of the second factor. In the same range $b_{l\pm2}(i,j)/b_l(i,j)$ are positive smooth rational functions of $i/n,j/n,l/n,1/n$, bounded above and away from zero with bounded derivatives on each compact interior region near $i/n=j/n=\gamma$. The same cancellation proves this claim, using $h_l=(\lambda+l)(2\lambda)_l/(\lambda\,l!)$.

## Interior lemma

For $i/n,j/n$ sufficiently close to $\gamma$ and $z=l/n$ in a fixed compact subinterval of $(0,2\gamma)$,
$$
 [y(t^2)H_iH_j]_l\ge -O(n^{-m}) b_l(i,j). \tag{6}
$$
The wrong parity gives zero on both sides. On the admissible parity conjugate the coefficient matrix of multiplication by $1-t^{2d}$ by the positive sequence $b_l=b_l(i,j)$. Specifically, apply it to $b_l f_l$ and divide the result at index $l$ by $b_l$. By (1) and the smooth ratios above the resulting operator acts on smooth functions of $z=l/n$ as
$$
 M f(z)=v(z) f(z)+\sum_h w_h(z)(f(z+h\varepsilon)-f(z)),
 \qquad \varepsilon=1/n . \tag{7}
$$
Here $h$ ranges over fixed even offsets from $-2d$ to $2d$ and $v,w_h$ are smooth with all fixed-order derivatives bounded uniformly on a slightly enlarged region. The dependence on $i/n,j/n,\varepsilon$ is understood. Only finitely many shifts occur in all $2m$ applications, so the region can be enlarged within the interior.

For every fixed $a$, $M^a1$ equals $v^a$ plus a finite sum of terms
$$
 \varepsilon^b v^c f_{bc},\qquad b\ge1,\quad c\ge0,\quad 2b+c\ge a,
$$
with uniformly smooth bounded coefficients. Indeed multiplying by $v$ increases $2b+c$ by one. In a shift difference, replacing $v(z+h\varepsilon)$ by $v(z)+\varepsilon g(z)$ gives terms that trade $j\ge1$ powers of $v$ for $j$ powers of $\varepsilon$, or keep the same power of $v$ and gain $\varepsilon$ from the difference of the smooth coefficients. Difference quotients remain uniformly smooth by the integral of the derivative.

Take $a=2m$. Where $|v|\le B\sqrt{\varepsilon}$, the sum is $O_B(\varepsilon^m)$. Elsewhere it has absolute value at most $v^{2m}/2$ for a sufficiently large fixed $B$ and small $\varepsilon$, by dividing each error term by $v^{2m}$. Thus $M^{2m}1\ge-O(\varepsilon^m)$, proving (6).

## Applying the lemma away from the ends

Fix a compact subinterval of $0<l/n<2\gamma$. Truncate $p$ at $j=L=\lceil A\log n\rceil$, writing $p_*$ for this sum and $F_*=Rp_*$. We claim
$$
 \left|[P(t^2)(C-(t^2-s^2)F_*)]_l\right|
       \le O(n^{-m})[F]_l. \tag{8}
$$
Choose $\rho>1/r$ and $\theta>\max\eta(z)$ sufficiently close to their respective lower bounds so that $\rho\sqrt\theta<1$, using (5). For $1\le j\le L$, $a_j=O(\rho^j)$. In fact beyond the first two terms the two-dimensional recurrence matrices from (1) converge uniformly in this range to a fixed matrix with repeated eigenvalue $1/r$. In a fixed norm its operator norm is strictly below $\rho$, by rescaling a Jordan basis. The same holds for all the indicated matrices for large $n$.

The residual $R-(t-s)p_*$ has only two terms, at indices $k-L$ and $k-L-1$, by (1), of size $O(\rho^L)$. Multiply by $(t+s)R P(t^2)$ to obtain the expression in (8). Each product of $H_k$ or $H_{k-1}$ with one of those two kernels has coefficients within any fixed offset of $l$ of size $O(\theta^{L/2})[F]_l$. To see this, iterate the ratio (5) at the shifted index, starting at $j=1$ or $2$ according to parity in $H_{k-j}$. The initial coefficients are bounded by a constant times $[F]_l$, by (2), positivity and the bounded even shifts. Shifts of odd size can be compared by changing the initial $j$ by one along with the output index, again using (4), whose factorial arguments are all of order $n$ here. All polynomial multiplications use only bounded shifts and coefficients by (1). Choosing $A$ sufficiently large proves (8).

Consequently
$$
 [y(t^2)F]_l=[y(t^2)F_*]_l+y(s^2)[F-F_*]_l+
              O(n^{-m})[F]_l\ge -O(n^{-m})[F]_l
$$
by (6) and positivity of $F_*,F-F_*$. This proves the required bound on compact interior regions.

## End regions

First let $l/n\to0$. Use the positive reference value
$$
 B_l=\begin{cases}
 b_l(k,k)& l\text{ even},\\
 b_l(k,k-1)/r& l\text{ odd}.
 \end{cases}
$$
For each fixed pair of integers $a,b$, on admissible parity (4) gives
$$
 \frac{b_l(k-a,k-b)}{B_l}
 =
 (1+o(1))r^{a+b}
 \frac{\binom{l}{(l+a-b)/2}}{\binom{l}{\lfloor l/2\rfloor}}. \tag{9}
$$
A binomial coefficient outside its range is zero. Indeed the two factors with lower indices $(l+a-b)/2$ and $(l-a+b)/2$ leave the binomial ratio, since their sum is $l$ and shifting a rising factorial with index $o(n)$ by one costs $(1+o(1))n/2$. The remaining large-index ratios at $q$ and $q-l$ give powers of $r^2$, as in (5) at zero.

In particular $\liminf [F]_l/B_l\ge 1/\beta$, from the single $a_1H_{k-1}$ term of $p$ paired with $H_k$ on odd indices and $uH_{k-1}$ on even indices. Here $ur=1$. Also for each fixed $j\ge0$,
$$
 \limsup [t^j C]_l/B_l\le 8\sigma^{j+1}.
$$
For the latter bound, use (9) with binomial ratio at most one. Under multiplication by $t$ a term $H_{k-a}$ produces $H_{k-a-1}$ and $H_{k-a+1}$ with respective coefficients tending to $\beta/r$ and $\beta r$. Thus its index weight $r^a$ is multiplied in total by $2\beta=\sigma$. Apply this to one factor of $R^2$, whose two factors each have index weight $1+ur=2$, and use $s\to\sigma$.

By expanding $y$ and its divided difference, we now have
$$
 \limsup |[P(t^2)C]_l|/B_l\le
  8\sum_{j=1}^{2m}\binom{2m}{j} dj\,\sigma^{2dj-1}.
$$
Choose $d$ large enough that this is less than $(1-\sigma^{2d})^{2m}/(2\beta)$. This is possible since $0<\sigma<1$. Formula (3) then gives strict positivity at this end including $[J]_0\gg B_0=h_k$.

Finally let $l/n\to2\gamma$. The coefficients $X_l=[R^2]_l$ are positive through $2k$, and $X_{l+2}/X_l\to0$ for $l\le 2k$ along this end. Indeed for each product in $R^2$ the ratio in (4) after increasing $l$ by two contains $(q-l)/(\lambda+q-l-1)\to0$, and all other ratios are bounded. Missing terms above a product's degree stay zero. The same property holds for $[C]_l$ through $2k+1$ by (1), since its shifts have positive bounded weights bounded away from zero at this end. For $h=2md-1=\deg P$ and $l\le2k+1+2h$, the leading term $[t^{2h} C]_l$ includes a positive multiple of $[C]_{l-2h}$ bounded below by a fixed positive constant times that coefficient. All lower powers of $t^2$ in $P(t^2)$ contribute $o([C]_{l-2h})$ by the ratio just proved. The leading coefficient of $P$ is one, so (3) is positive at this end.

These two sequential arguments give fixed end neighborhoods with nonnegative coefficients for $y(t^2)F$ for all large $n$. Otherwise one could choose a violating sequence approaching an end. The intervening compact range takes a single constant $D$ by (8) and (6). Degrees above $2k+1+2h$ vanish identically. This proves the theorem.

## Checking the triple product

For completeness (4) follows by induction from (1). The triple integrals $T(i,j,l)=\int H_iH_jH_l\,d\mu$ are determined by $T(0,j,l)=\delta_{jl}h_j$ and equating the integrals obtained by multiplying either $H_i$ or $H_j$ by $t$. Formula (4) has the given initial values. For $i+j+l$ even all shifted terms vanish by parity. Otherwise put
$$
 a=(j+l-i-1)/2,\quad b=(i+l-j-1)/2,\quad c=(i+j-l-1)/2,\quad Q=a+b+c+1.
$$
After cancelling common factors in the proposed recurrence, the equality reduces to symmetry under $(a,i)\leftrightarrow(b,j)$ of
$$
 \frac{(i+1)\frac{2\lambda+Q}{\lambda+Q+1}
             (a+1)(\lambda+b)(\lambda+c)
       +(2\lambda+i-1)(\lambda+a)(b+1)(c+1)}
      {\lambda+i}.
$$
This follows by multiplying out with $i=b+c+1$, $j=a+c+1$. The cancellation works also if one of $a,b,c$ equals $-1$: for each index $x=a,b,c$ factor out $(\lambda)_{x+1}/((x+1)!(\lambda+x))$, leaving $x+1$ or $\lambda+x$, so inadmissible terms give zero. We may assume $n\ge5$. If one index is smaller than $-1$, all terms vanish. This proves (4) independently of a choice of normalization for linearization formulas.
