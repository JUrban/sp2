# Three-row interpolation over dimension blocks

Here a single integer trial over $(i,j,h)$ is used throughout each block, with stabilizer $(k,m)$. We extend the [two-row argument](../lead/paths/README.md) to use the longer rows from [the graph proof](README.md) and bound the curvature of each edge direction separately. The factor 1.885 comes from [Astra 34's radial theorem](../a34/blocks.md).

## Uniform radial factor

Let $n\ge2000$ and let $3\max(i+j+h+3)\le n-6$ on the finite graph. Then for any nonzero $v\ge0$, with $P=(\sum\sqrt{D_{ijh}}v_{ijh})^2/(d\|v\|^2)$ and $\lambda=v^TJv/\|v\|^2$, put $s=\lambda-2(1-\lambda)/n$. We have
$$
 \Delta_n\le\frac{n+2}{2\cdot1.885}P\left(\frac{1-s}{2}\right)^{n/2}.
$$
Only the uniform eigenvalue estimate in Astra 34's proof needs adapting. The decreasing probability in direction $a$ from (76) is at most $(X_a-R)/(2X_a)$, in the notation of [the formulas](README.md). Indeed for every $r\ge a$ pair the numerator factor $|(X_a-1)^2-Y_r^2|$ with $X_a^2-X_{r+1}^2$ in the denominator, since $X_a-1\ge Y_r\ge X_{r+1}+1$. For $r<a$ pair $Y_r^2-(X_a-1)^2$ with $X_r^2-X_a^2$, since $X_a+1\le Y_r\le X_r-1$. The sum of the decreasing probabilities is therefore at most $(i+j+h+3)/(n-6)\le1/3$. Applying the full transition operator to $2^{-(i+j+h)/2}$ gives ratios bounded by $2\sqrt2/3<0.95$. This remains true under compression. The rest of the linked proof, including its simplex maximization, uses only the graph identities. Its numerical lower bound for the gain exceeds 1.885 by the [calculation at 2000](../lead/paths/README.md#radial-refinement-adopted-for-the-tables).

## Interpolation

Use integers $l<h_*$ for the ends of the block. The row symbol $h$ continues to denote the third coordinate. Extend the formulas for $A(n)=\log P$ and $Q(n)=\log\lambda$ to real $n\in[l,h_*]$ by the rational products and positive square roots. The support includes an edge. Then
$$
 A''(n)\ge-B,\qquad B=\frac{\max(i+j+h)+9}{(l-7)^2}.
$$
Each $D_{ijh}/d$ has at most $i+j+h+9$ numerator factors depending on $n$, each of the form $n+q$ with $q\ge-7$. The three one-row factors contribute $i+j+h+3$, the three pair factors contribute three, and division by $d$ introduces three more. Denominators in that ratio help this lower bound. Now the log second derivative of a positive sum is the weighted mean of the individual log second derivatives plus the variance of log first derivatives. Applying it to the sum of $v_{ijh}\sqrt{D_{ijh}/d}$ proves the estimate.

For an edge increasing row $a$, let $u=(i,j,h)$ be its lower vertex and $b=(k,m)$. The squared weight from [the formulas](README.md), as a function of $n$, is a positive constant times a ratio of products of $n+q$. Its two lists of shifts are
$$
\begin{aligned}
 P_a&=\{u_a-a-3\}\cup\{u_a+b_r-a-r\text{ twice for }r=1,2\},\\
 N_a&=\{2u_a-2a,2u_a-2a+2\}
 \cup\{u_a+u_t-a-t+e:t\ne a,\ e=0,1\}.
\end{aligned}
$$
Keep multiplicities. Use the smallest and largest available $u_t$ in the support independently, skipping directions with no variation. Thus each shift lies in an explicit interval. For a list $S$ let $f_p^+(S)$ be half the sum of $(l+q_{\min})^{-p}$ and $f_p^-(S)$ half the sum of $(h_*+q_{\max})^{-p}$. The log derivative of each edge lies between
$$
 L=\min_a(f_1^-(P_a)-f_1^+(N_a)),\qquad
 H=\max_a(f_1^+(P_a)-f_1^-(N_a)).
$$
The log second derivative is at most $C_0=\max_a(f_2^+(N_a)-f_2^-(P_a))$. Since the variance of quantities in $[L,H]$ is bounded by the mean square deviation from the midpoint,
$$
 Q''\le C=C_0+(H-L)^2/4.
$$

Put $t=(n-l)/(h_*-l)$ and $r=(n-l)(h_*-n)/2$. Convexity of $A+Bn^2/2$ and concavity of $Q-Cn^2/2$ give
$$
 A(n)\le(1-t)A(l)+tA(h_*)+Br,\qquad
 Q(n)\ge(1-t)Q(l)+tQ(h_*)-Cr.
$$
The right sides are evaluated with outward-rounded data. At each endpoint the same integer vector is used for the dimension sum and for the lower bound on $v^TJv$ by floored edges. The final bound is increasing in $A$ and decreasing in $Q$.

[The verifier](blocks.py) uses the C++ helper only for a trial vector, then repeats the endpoint and curvature checks with integers and Arb. Each record in [the file](blocks.jsonl) gives $l,h_*$, the proposal parameters from [the numerical description](README.md), and six directed decimal bounds for $A(l),A(h_*),Q(l),Q(h_*),B,C$ in that order. After the build run `taskset -c 8 venv/bin/python sprint/a35/blocks.py` with the thread limits in the README. The function `stream` yields all dimensions and upper bounds. Passing `verify=False` reads the saved proof data without rerunning the trial and endpoint checks.

## Sharper interpolation used for the table

The verifier checks both original endpoint certificates and both curvature constants above. It uses a stronger interpolation in the logarithm of dimension for the final numbers. Here is the three-row extension of [Astra 53's two-row improvement](../a53/interpolate.md). In particular the first row can exceed $n/4$ on these blocks.

Put $x=n-7$, $z=\log x$, $L=l-7$, $H=h_*-7$ and use the certified upper estimate $M$ for $\max(i+j+h)+9$ obtained by multiplying the upper bound for $B$ above by $L^2$. Check $k\ge2$, $2M<L$ and
$$
 \max\left(\frac M{L+M},
 \frac{2M+1}{L+2M+1}-\frac M{2(H+M)}\right)
 \le \gamma:=\frac{L-2M}{L+2M}.
$$
For each linear factor $x+c$ used here, $0\le c\le2M$. Write $X_c=x/(x+c)$ and $Y_c=X_c(1-X_c)$, the first and second derivatives of its log in $z$. Thus $Y_c$ is nonnegative and increases with $c$.

**Cost.** Each $D_{ijh}/d$ is log convex in $z$. To see this, in $H_i(n)/H_k(n-1)$ pair each denominator shift with a larger numerator shift. For $i\ge k\ge2$ these lists are $2k+4$ and $5,\ldots,k+3$ in the denominator, $2i+5$ and $6,\ldots,i+4$ in the numerator. In particular reserve the pair $Y_{i+4}-Y_{k+3}$ to cancel the negative part of the $(i,j)$ and $(k,m)$ pair corrections
$$
 Y_{i+j+4}-Y_{i+4}-Y_{k+m+3}+Y_{k+3}.
$$
The remaining terms $Y_{i+j+4}-Y_{k+m+3}$ are nonnegative. Pairing in $H_j(n-2)/H_m(n-3)$ works as above, with the lists reduced by two in each shift, using only the top factor when a degree is one and no factors for degree zero. The remaining one-row and pair factors give nonnegative contributions by monotonicity of $Y$. Therefore $A$ is convex by closure under positive sums.

**Rayleigh quotient.** For an edge increasing row $a$, use the notation of the factor lists above. Define
$$
 A_*=u_a-a+4,\quad B_r=u_a+b_r-a-r+7,\quad
 C_t=u_a+u_t-a-t+7,\qquad d_t=1+\mathbf1_{t=a}.
$$
The quantity $U=(\log J_e)' +1/2$, with derivative in $z$, equals
$$
 \tfrac12(1+X_{A_*})+\sum_{r=1}^2 X_{B_r}
 -\tfrac12\sum_{t=1}^3(X_{C_t}+X_{C_t+d_t}).
$$
Since $b_r\le u_r$, pair each $X_{B_r}$ with the two half terms of index $t=r$. Pair $(1+X_{A_*})/2$ with the terms of index 3, using $A_*\le C_3$. Thus $U$ is a nonnegative sum of differences $X_v-X_w$, $v\le w$, where $1=X_0$. Each such difference has derivative $-(X_v-X_w)(X_v+X_w-1)\le-\gamma(X_v-X_w)$. Therefore $U'\le-\gamma U$.

For the converse pairing note $B_r\ge C_{r+1}+1$ by $b_r\ge u_{r+1}$. Convexity of $X_c$ in its subscript gives $X_{B_r}\le(X_{C_{r+1}}+X_{C_{r+1}+d_{r+1}})/2$ even when $d_{r+1}=2$. This leaves the index 1 pair. For $a\ne1$, $C_1+d_1\le M$ gives $U\le M/(L+M)$. For $a=1$, $C_1+d_1=2A_*+1$ gives
$$
 U\le\frac{2A_*+1}{L+2A_*+1}-\frac{A_*}{2(H+A_*)}.
$$
This right side increases for $0\le A_*\le M$. Indeed $H/(H+A_*)^2\le L/(L+A_*)^2$ since $H\ge L\ge A_*$ and $L+2A_*+1\le2(L+A_*)$. These give a nonnegative derivative over the whole interval. Thus $0\le U\le\gamma$ by the scalar checks. It follows that $U'+U^2\le0$, proving concavity of $\sqrt{x}\,J_e$ in $z$.

Use $t=\log(x/L)/\log(H/L)$. Summing the concave terms with nonnegative constant weights yields the lower bound
$$
 \lambda\ge\frac{(1-t)\sqrt L e^{Q(l)}+t\sqrt H e^{Q(h_*)}}{\sqrt x}.
$$
Use $A(n)\le (1-t)A(l)+tA(h_*)$ for the log cost. Both inequalities tolerate the same directed endpoint rounding as before. No curvature remainder is needed in this evaluation.
