# Explicit exponential saving near the packing and kissing angles

We give constants for the [exponential multiplier proof](exponential.md). For ratios $k/n\in[.060,.078]$ the [finite threshold proof](threshold.md) makes the endpoint inequality effective at $n\ge10^{11}$.

**Theorem.** For $k/n\to\gamma\in[.060,.078]$, the endpoint inequality in that proof holds with
$$
 c_\gamma=10^{-9}
$$
in natural logarithms. For each fixed $\sigma=2\sqrt{\gamma(1+\gamma)}/(1+2\gamma)$ in this range, the spherical code exponent satisfies
$$
 \limsup_n \frac{\log A(n,\sigma)}{n}\le
 (1+\gamma)\log(1+\gamma)-\gamma\log\gamma-10^{-9}.
$$
This includes the kissing angle $\sigma=1/2$. For $\sigma<1/2$, the ordinary spherical projection gives the packing exponent bound obtained by adding $\tfrac12\log((1-\sigma)/2)$ on the right. These comparisons concern the classical Jacobi endpoint exponents.

For the fixed-angle deduction take $k-1$ minimal so the largest zero of $K_{k-1}$ is at least $\sigma$. Such degrees exist in all sufficiently large dimensions by the proportional-degree root limit and strict increase in the limiting angle with $\gamma$. Interlacing and the same limit at degrees $(\gamma\pm\eta)n$, for each fixed small $\eta>0$, show $k/n\to\gamma$. The exponent then follows by Stirling's formula and monotonicity of $A(n,s)$ in $s$.

## Parameters and ends

Keep all notation of [the proof](exponential.md), with these parameters and two changes to (10),
$$
 M=2\lfloor 10^{-9}n\rfloor,\quad J=2M,\quad N=3M,
 \quad L=60M,\quad
 \mathcal J=(y(t^2)+e^{-.6M}(1+t^{2L+2}))F .
$$
Thus $M/n\le 2\cdot10^{-9}$. We need the correction $e^{-.6M}$ to dominate the negative errors. The test $\binom{3M}M\le(27/4)^M$ follows by bounding a term in the binomial theorem at probability $1/3$. With $\tau=.30$, (12) gives
$$
 \|P\|_\tau=o(1),\qquad \|P\|_1\le e^{3M}
$$
since $(27/4)\tau^2(1+\tau)<1$ and $2(27/4)<e^3$.

Use the low region $0\le l/n\le .055$, the high region $l/n\ge 2\gamma-.001$, and the compact ranges
$$
 I_0=[.055,2\gamma-.001],\qquad I=[.05,2\gamma-.0005].
$$
We record the exact ratio for $b_l=b_l(i,j)$ on its parity. With $Q=(i+j+l)/2$, $\lambda=(n-2)/2$, it is
$$
 \frac{b_{l+2}}{b_l}
 =\frac{(l+1)(l+2)}{(n-2+l)(n-1+l)}
   \frac{2\lambda+Q}{\lambda+1+Q}
   \frac{Q-l}{\lambda+Q-l-1}
   \prod_{a=i,j}\frac{\lambda+Q-a}{Q-a+1}. \tag{21}
$$
This follows immediately from (4) in [fixed powers](powers.md). For $i/n,j/n\to\gamma$, $l/n\to z$ with $0<z<2\gamma$, the limit is
$$
 R_z=\frac{(1+\gamma+z/2)(\gamma-z/2)}
           {(.5+\gamma+z/2)(.5+\gamma-z/2)} .
$$
Consequently for the reference $B$ of (13),
$$
 \frac{(T^2 B)_l}{B_l}\to
 a^2/R_z+2a(1-a)+(1-a)^2 R_z
 =\frac{\sigma^2(1+x)^2}{4x},
 \quad a=\frac{z}{1+2z},\quad
 x=\frac{\eta(z)}{r^2},
$$
where $\eta$ is given by (5) of [fixed powers](powers.md). The last equality is direct substitution. For $0<z\le.06$, $1\ge x\ge1-z/(2\gamma)\ge1/2$ by (5). Since $\sigma^2<.253$, the limit is below $.30$. The case $z=0$ was proved separately in (13). Also $[F]_l\gg B_l$ from the $a_1$ term, and $[C]_l\ll B_l$ by (4) with fixed shifts for $z>0$ and (9) at zero. By subsequences this gives the three estimates in (13) through $.06n$, enough for all shifts $2N$ from $.055n$.

At the high end, (21) gives the bound (14) with $\rho=.004$ from $l/n\ge2\gamma-.0015$. Indeed the limit for $R_z$ there is at most $1.156\cdot.00075/(.5)^2<.004$ and at $2\gamma$ the ratio tends to zero. The same bound transfers to $C$ by (1), with the shift weights at $l+2$ divided by those at $l$ tending to one. The range includes all $2L$ preceding indices for the high region. The weight of a step $-1$ is at least $.09$. Thus $e^{3.6}(.004)^{57}<(.09)^{120}$ verifies the high region comparison with the chosen correction.

## Quantitative local estimate

Take $D=\lfloor 10^{-5}n\rfloor$. For $i=k,k-1$ and $k-D-1\le j\le k$, work on the admissible parity in $I$. Write $W_-,W_0,W_+$ for the three nonnegative weights of $T^2$ after conjugation by $b_l(i,j)$, viewed as functions of $z=l/n$ as in (16). Put $W=W_-+W_0+W_+$, $v=1-W$, $w_\pm=-W_\pm$. Fix $z_0\in I$, write $d_0=\max(1,W(z_0))$, and use Taylor norm at $z_0$ with radius $R_0=10^{-6}$.

We need these bounds,
$$
 \sum_j |W_j-W_j(z_0)|_{R_0}\le .003d_0,\qquad
 \sum_j |W_j'|_{R_0}\le 3000d_0. \tag{22}
$$
Here $j$ in the sums runs over $-,0,+$. Each weight is a product of two one-step weights from $T$, times (21) or its shifted reciprocal for a nonzero shift. The central weight is the sum of two such products without the ratio. Each product has at most 16 affine factors counting reciprocals. After centering and dividing by the value at $z_0$, the absolute slopes of the factors before inversion are at most 30, except possibly the single factor $Q-l$ or its shifted version whose absolute slope is at most 2100. Indeed $(Q-l)/n\ge(.0005-.00001)/2-o(1)$ and the slope of $(Q-l)/n$ is $-1/2$. The terms $(Q-i+1)/n,(Q-j+1)/n$ are at least $(.05-.00001)/2-o(1)$ with slope $1/2$, and the factors involving $l/n$ alone use $l/n\ge.05$. The other denominators in the slope ratios stay above $.4$ for large $n$. Thus the sum of absolute slopes is at most $2100+15\cdot30<2600$. Coefficientwise in absolute value the normalized product is majorized by $1/(1-2600X)$ in the local variable $X=z-z_0$, by the geometric series and multinomial expansion. Subtracting the constant or differentiating and evaluating at $R_0$ gives (22).

Let $U$ be the operator in (16). We prove
$$
 U^M1(z_0)>0\quad\text{if } |v(z_0)|>.04d_0,\qquad
 |U^M1(z_0)|\le .06^M\quad\text{otherwise}. \tag{23}
$$
Take $h=2/n$ and radius decrement $100h$ per step. The total decrement is at most $4\cdot10^{-7}$. In the second case $d_0\le1/.96$, so (17) and (22) bound the one-step norm by
$$
 (.04+.003+1.003/100)/.96 <.06 .
$$
In the first case track $D_{j,\pm}$ and $S_j$ by (18), keeping $S_j(R)\le.01$. The inverse norm of $H_j$ is at most $40/d_0$ since
$$
 .04-.003-1.003\cdot.01>1/40.
$$
This also proves the same sign as $v(z_0)$. For $R'=R-100h$, the norm of either shift difference of $H_j$ at $R'$ is at most
$$
 d_0\big(3030h+(1.003/100)(S_j(R)-S_j(R'))\big).
$$
Indeed the differences of $v$ and $w_\pm$ use the derivative bounds in (22) and the ratios use (17). By (18) the additional factor in summing over the two shifts is at most $2(1.01)40/d_0$. Thus $S_{j+1}(R')\le S_j(R)+260000h$, and $260000Mh\le .00104<.01$. This closes the induction proving (23).

To apply the last estimate, consider $l/n\in I_0$. If all indices reachable by $2J$ shifts have positive $U^M1$, the truncated binomial factor preserves the sign. Otherwise some such index satisfies the second case of (23). Center (22) there. All indices within $2J$ of $l$ lie within scaled distance $4J/n<R_0$ of that center, so they have $W\le1.003/.96<1.05$. As a result the left side in (19) is bounded below by
$$
 -\left(.06\cdot(27/4)\cdot1.05^2\right)^M b_l(i,j)
 \ge -e^{-.8M} b_l(i,j).
$$
This argument applies separately to each component $H_iH_j$.

## Truncation estimates

We check (20) on $I$ with $\theta=.8r^2$, $\rho_1=1.03/r$. For the coefficient ratio, take a subsequence with $j/n\to y\le\gamma$ and $l/n\to z\in I$. Set $q'=(\gamma+y+z)/2$. Formula (4) gives the limit
$$
 \frac{.5+q'}{1+q'}
 \frac{q'-\gamma}{.5+q'-\gamma}
 \frac{.5+q'-y}{q'-y}
 \frac{q'-z}{.5+q'-z}
 \le \eta(z).
$$
The middle factors have product at most one, and the remaining factors increase with $q'$. The logarithmic derivative of $\eta(z)$ is at most
$$
 \frac{.25}{(.5+\gamma)(1+\gamma)}
 -\frac{.25}{\gamma(.5+\gamma)}<-5,
$$
so $\eta(z)\le e^{-.25}r^2<.8r^2$ for $z\ge.05$.

For the $a_j$ estimate put $d_j=r^j a_j$. The recurrence for $j\ge2$ reads
$$
 d_{j+1}=A_j d_j-B_j d_{j-1},\quad
 A_j=rs\frac{n+2i-2}{i},\quad B_j=r^2\frac{n+i-2}i,\quad i=k-j.
$$
Up to $j=D$, $A_j\le2.0004$, $B_j\ge.9999$ eventually. Indeed $rs(1+2\gamma)/\gamma\to2$ and $2\gamma/(\gamma-10^{-5})<2.0004$, while $r^2(1+\gamma)/\gamma=1$. At $j=50$ the ratio $d_j/d_{j-1}$ tends to $99/97<1.03$. The ratio remains at most $1.03$ by positivity and $2.0004-.9999/1.03<1.03$. This proves (20).

Finally the starting terms used for (20) at the same or adjacent output indices have positive ratios at most $e^{50}$. In (4) the starting inputs are $i=k,k-1$ and $j=k-1,k-2$. Each of $Q,Q-i,Q-j,Q-l,l$ changes by at most one for an admissible shift of these inputs by at most one and of the output index by at most one. After cancelling $h_l$, these five indices yield at most five ratios bounded by $2/.0002$ (all scaled factors lie in $[.0002,2]$ for large $n$ on $I$), and the remaining prefactor changes by a factor at most two. We use $2\cdot10^{20}<e^{50}$.

In the last residual estimate of the exponential proof the shift is at most $2N+1=6M+1$. Including the factor from $P$, the error is bounded by
$$
 O(1)e^{303M}(1.03\sqrt{.8})^D [F]_l\le e^{-M}[F]_l
$$
for large $n$, since $304\cdot 2\cdot10^{-9}+10^{-5}\log(1.03\sqrt{.8})<0$. The total negative error $e^{-.8M}+e^{-M}$ is smaller than $e^{-.6M}$. This proves all of (10) with the indicated changes. Finally $.6 M/n\to1.2\cdot10^{-9}$, leaving room for the constant factors in the code bound.

The [scalar checker](explicit.py) encloses the numerical inequalities and the resulting kissing rate, giving $\limsup_n n^{-1}\log_2 A(n,1/2)<.401413544644$. See [output](explicit.log).
