# Independent audit of the angular exponent proof

**Verdict.** I found no mathematical or numerical error in [exponential.md](../a06/exponential.md) or its [explicit constants](../a06/explicit.md), as of 207978d. The proofs give a strict exponential improvement over the stated Jacobi endpoint for every fixed positive degree ratio, with a saving of at least $10^{-9}$ in natural logarithms for the specified interval. The original asymptotic proof left the threshold dimension open. The [later a06 papers](#later-a06-updates) and the independent variants below give effective bounds. These results concern a specific classical exponent. See [the separate review of earlier approaches](../a23/README.md).

## Main new results

On $.060\le k/n\le.078$ the following comparisons have the form $A(n,s)<e^{-cn}K_{k-1}(1)$, with the indicated threshold and a larger $c$ available at higher dimensions. Here $s_0$ is the largest root of $K_{k-1}$, $\tau$ that of $H_k$, and $\sigma=2\sqrt{(k/n)(1+k/n)}/(1+2k/n)$. Thus $s_0<\tau<\sigma$.

| Proof | Angle parameter $s$ | First dimension | Saving $c$ there |
|---|---|---:|---:|
| [Short interval of harmonics](slide.md) | $\tau$ | $10^6$ | .000054 |
| [Sine coefficients](sine.md) | $\sigma$ | $10^7$ | .000034 |
| [Exact a06 base multiplier](fixedbase.md) | $\tau$ | $10^9$ | .000032 |

All use [the analytic inequalities](window.md) with finite perturbation bounds. The sine and exact-base variants give limiting rates below $.401158178$ bits for kissing and $-.599242428$ bits for packing. Separately, [the sharp sublinear theorem](law.md) resolves the optimal leading constant for the a06 base as multiplier degree grows to infinity but remains $o(n)$. These are mathematical proofs with interval computations for explicit constants. I did not machine-formalize the analytic arguments.

## Scope and reproducibility

I used (1), (2), (4), (5), (9) of [powers.md](../a06/powers.md), also audited by a23. I independently checked both parts of the argument that permit a growing degree, the choices of constants, and the conversion to exponents. I read the scripts at 207978d and ran the four checks in a06, including the 4,000 finite witnesses and 16 monomial cross-checks. All four outputs matched their reference logs exactly. The finite computation is logically separate from the asymptotic result. I did not repeat the search or rederive the earlier a03 radial theorem.

From the project root, run the following for the [additional symbolic and numerical checks](audit.py) and the four log comparisons. Omit the last argument for just the additional checks. See [output](audit.log).

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 taskset -c 9 venv/bin/python sprint/a27/audit.py --replay
~~~

## Exponential argument

The use of $s$ in the proof is safe. For $R=H_k+r^{-1}H_{k-1}$ the largest root lies between the top two successive Gegenbauer roots, both tending to $\sigma$. From the largest root of $H_{k-1}$ onwards, $K_{k-1}$ is already positive by interlacing. This proves $s>s_0$. With $p=R/(t-s)$ the quotient $F=Rp$ has nonnegative coefficients and $F(1)\asymp h_k^2$. The new polynomial has sign $\le0$ on $[-1,s]$ and value $2e^{-M}F(1)$ at 1. Its degree $2k+1+2L$ includes the high correction. Having $[{\cal J}]_0\gg h_k$ is enough since $h_k\asymp K_{k-1}(1)$ for fixed $\gamma>0$.

For the low end, applying the ratio (21) to the parity references gives the factor
$$
 \frac{(l+1)(l+2)}
 {4(\lfloor l/2\rfloor+1)(\lceil l/2\rceil+1)}
$$
times $\sigma^2(1+o(1))$ for every $l=o(n)$. This factor lies in $[1/2,1]$ including the two starting parities. It bounds the reciprocal at the lower neighbor whenever present. The $T^2$ coefficients of the negative and zero shifts tend to zero. For $C$ the fixed shifts can be taken on the input side of the products before applying (9), avoiding any need to divide by a vanishing product coefficient. These observations justify the passage to some fixed low interval. Since $\deg P=N-1$, all iterations use starting indices within the enlarged interval. The bound on $P$ follows directly from expanding $(x^j-s^{2j})/(x-s^2)$ and taking absolute values in the derivative of $y$.

At the high end the ratio to the right in each admissible product tends to zero, including zero continuation beyond its degree. Multiplication by $t+s$ preserves the estimate by termwise comparison. The index $l-2L$ lies in the enlarged range and at most $2k+1$. The row selecting only downward moves in $T^{2L}$ contributes the needed $a_0^{2L}$ times that coefficient. All terms of $P(T^2)$ have the same shift parity and their smallest index exceeds $l-2L$ by at least $2(L-N)$. Thus the high comparison is valid even above $\deg F$. One may fix $a_0$ initially by imposing $\delta<\gamma/4$, so there is no circular dependence on $\rho$.

The main interior point is the analytic iteration. Interpret the ratios on one parity as rational functions in $z$ and the scaled input degrees. All arguments in the reduced factorial ratios are uniformly interior. The Taylor norm inequality (17) follows term by term from convexity of $r^m$. When $v$ is small, iteration loses a radius $Ah$ per step and costs at most $e^{-K}$ in norm per step. Otherwise the proof can be read inductively with the additional invariant that $f_j$ has no zero on the retained disk. Indeed bounded ratios keep $H_j$ invertible by the geometric series and $f_{j+1}=H_j f_j$. The smaller disk accommodates both shifts. The crucial estimate for each shift is
$$
 |\Delta H_j|_{R'}\le C h(1+S_j(R))
    +\frac CA (S_j(R)-S_j(R')).
$$
This follows by differencing $v,w_\pm$ first, then using (17) on the ratios. All constants are uniform and independent of $A$ by the derivative bounds on a fixed disk. In particular there is no cost of a fixed factor greater than one on $S_j(R)$ at each iteration. For $M$ even, the common real sign of all $H_j(z_0)$ gives strict positivity. This argument also explains why the analytic factor in the second case does not require the sign of the limiting row sum to be positive.

The two small scales in the truncation are independent. First fix the neighborhoods of the input degrees and the compact interval. Choose $K$ using the resulting row bound $W$, then fix $\rho_1,\theta$ and a small $\alpha$ in (20). The limiting recurrence has one Jordan block. A fixed rescaling makes its norm strictly below $\rho_1$, which also bounds the matrices for $1\ll j\le D+1$ when $\alpha$ is small. Only then choose $\epsilon$. For the residual, at either $k-D$ or $k-D-1$ one can iterate the product ratio from $k-1$ or $k-2$ according to parity. Both starting products occur with positive coefficients uniformly bounded below in $F$. When transferring across $2N+1$ possible output shifts, compare only those starting products. There is no assumption on neighboring ratios of the whole coefficient vector of $F$. This justifies the cost $e^{O(M)}$ with no dependence on $\epsilon$ in the constant. The remaining tail $y(s^2)(F-F_*)$ is nonnegative coefficientwise.

## Explicit estimate

Cancellation of $h_l$ in (4) leaves the output factor $l!/(2\lambda)_l$ and yields (21) exactly. The limiting conjugated $T^2$ row sum $W$ has the following useful identities. Put $A=4\gamma(1+\gamma)$, $Z=z(1+z)$ and
$$
 D=(2\gamma-z)(1+2\gamma-z)(1+2\gamma+z)(2+2\gamma+z).
$$
Then
$$
 W=\frac{(A-Z)^2}{D},\qquad W-\sigma^2=\frac{Z^2}{(1+A)D},
 \qquad W-1=\frac{2Z-A}{D}.
$$
The symbolic checks confirm the equivalent $x$ expression of a06 and its lower bound on $x$. Thus the low estimate is uniform through $.06n$, with the case $z=0$ covered separately. In the high region $R_z\le1.156(.00075)/.25<.004$ and the one-step weight has limit at least $.1185/1.237>.09$. The absolute row-sum cost and both shift margins pass the rational checks.

For (22), each off-center term consists of twelve affine factors from (21) and four from two one-step weights, counting inverses. At most one has slope ratio requiring the larger bound $2100$. The finite constant term is positive in each product. The reciprocal of the linear majorant with total slope $2550$ bounds the normalized Taylor series coefficientwise in absolute value, including all repeated factors. Differentiating the majorant bounds the derivative norm. Thus the inductive inverse bound and decrement in (23) apply on each of the $M$ steps. Centering at a bad reachable index controls the row sums throughout the $2J$ shifts, since the total possible separation is $4J/n$. This is done for each product separately.

The upper bound for the logarithmic derivative of $\eta$ holds uniformly even on using the worst endpoints of the two reciprocal terms separately. In the scaled recurrence the ratio $d_j/d_{j-1}$ is positive, so the one-sided estimate propagates from $j=50$. In the residual comparison, parity forces the half-integral shifts of $Q,Q-i,Q-j,Q-l$ to be integers of size at most one. After the above cancellation the five corresponding rising-factorial or factorial ratios, including $l$, each cost at most $10^4$. This gives the stated $e^{50}$ bound. Combining it with the $P$ estimate gives $e^{303M+O(1)}$, while $(1.03\sqrt{.8})^D$ supplies a strictly larger exponential loss than $e^{-304M}$. All scalar margins hold, including the gap between $.6M/n$ in the limit and $10^{-9}$.

## Exponent conversion

For any fixed $0<s<1$, taking the smallest degree that reaches $s$ works by Jacobi interlacing and the two-sided proportional-degree root limit at nearby ratios. For packing when $s<1/2$, the projection factor follows by integrating the number of centers in a ball of radius $\sqrt{2/(1-s)}$. Two centers there have direction inner product at most $s$ because the law of cosines with separation at least two is increasing in each radial distance when both distances are at most two.

For completeness, write $r=\sqrt{\gamma/(1+\gamma)}$. The classical log-density objective is
$$
 G(r)=-\log(1+r)-\tfrac12\log(2(1+r^2))
       -2r^2\log r/(1-r^2).
$$
On $0<r<2-\sqrt3$, the function
$$
 (1-r^2)^2G'(r)=-4r\log r-\frac{(1+r)^2(1-r^2)}{1+r^2}
$$
is strictly increasing. The checker verifies positivity of its derivative on $[.15,.27]$ by intervals. For $0<r\le.15$ use $-4(1+\log .15)>2.30$ and $2(1+r)\le2.30$. Bisection brackets the unique optimum at $\gamma=0.06117599455619\ldots$. The kissing value is $1/\sqrt3-1/2$. Both lie in the claimed interval. The explicit estimate therefore gives
$$
 \limsup_n n^{-1}\log_2 A(n,1/2)<.401413544644,\qquad
 \limsup_n n^{-1}\log_2\Delta_n<-.599055768303.
$$
These are consequences of this particular argument alone.

## Additional uniform comparison

I also reviewed the [quintic tail proof](../a06/tail.md) at 3a892ad, assuming the preceding a03 quarter factor. The subsequent optional subdivision ranges in the script use the same domain by default. Running its checker gave `PASS tail boxes [0, 0, 32, 192, 512, 0, 0]`. The positive tail decomposition uses the division identity before truncating $p$ and thus has no uncontrolled terms in the harmonic expansion. Direct cancellation of the $C_l$ linearization factors gives exactly the successive $X$ and $Y$ ratios. In particular $h\le7$ in the imbalance index, so the small-$z$ fallback with $l\ge20$ is valid. The corner bounds on the $X$ ratios use factors $(.5+u+z)/(1+u+z-w)$ and $u/(.5+u-w)$, both increasing in their nonnegative arguments in the given ranges. If an interval clipped at zero rounds its left endpoint slightly negative in $u$, the evaluated lower bound remains nonpositive. The separate reduction for the constant term uses $H_i$ rather than $C_i$. In the multiplication by $U$ of degree four, rows through $k-5$ see only the constant input sequence of twos. The claimed ratio and the degree-five polynomial signs follow.

For [rate.md](../a06/rate.md) at 21ae71c, I checked the strip endpoints, the derivative identity, truncation estimates and the updated checker. The ratio for the $C_l$ basis differs from that in the exponential proof by its dimension and normalization. Cancelling its two imbalance factors produces the rational expression used in the checker. The shifted mean-value intervals stay interior when $u\ge.0005$. In the smaller strip the left-shift term alone dominates the negative $(1-W)$ contributions after expansion of $(I-T^2)^2$. The residual comparison is conservative on odd rows, where the reference imbalance is one and its total input shift is one. The bound $r_*^{a+b-2}$ therefore still applies. The replay matched the four output lines, including 1,458 middle boxes. I found no gap in this effective $300/n$ comparison under the same earlier a03 quarter factor.

## Further optimization

[A separate polynomial construction](window.md) improves the explicit asymptotic saving to at least $.00012$ nats per dimension on the same degree interval. It uses a single squared Gegenbauer polynomial with a tilted weight. The low-index integral is estimated directly above the largest zero, while a coefficientwise Taylor majorant controls two shift ratios simultaneously in the middle. This variant does not use any of the finite tables. The [interval checks](window.py) are independent of the four a06 replays.

[Sharp gain at sublinear degree](law.md) gives an additional theorem for the exact base of a06. For $D\to\infty$ and $D=o(n)$ the largest natural logarithmic gain at multiplier degree $D$ is asymptotic to
$$
 \frac{D\log(n/D)}{4(1+2\gamma)}.
$$
This extends the fixed-degree result of a23. The upper bound uses a uniform two-pole derivative estimate, a pair of small disks and a local mass bound. For the construction, shifting the output index with each factor handles the upper edge even when a separate high-degree correction is unavailable.

## Later a06 updates

I also reviewed the following additions through 9e6ed60. No gap found.

* [Inverse-square estimate](../a06/quadratic.md). Expanding the finite differences gives the stated fourth-power expression with the shifted $E$ in its cross term. The ranges include the two extra output shifts from $Z$. Differentiating the weight ratios with $u'=-1/2$ gives the signs in **dj**, and the three-step enlargement suffices for the bound on $LB$. The geometric tail estimate and the constant coefficient test both pass. The replay used 161 middle boxes. The supplementary test passed all 48 samples.
* [Finite threshold](../a06/threshold.md). At the lower edge the omitted small-index ratio lies in $[1/2,1]$ for the reference imbalance. For the reverse term it is at least $.999$ when $z>.0001$. The upper-edge product ratios inherit no extra endpoint cost because the proof applies $t+s$ on the input side. The two initial growth ratios and the subsequent one-sided induction justify the prefactor in the truncation estimate. The checker passed all scalar bounds and the 4,800 lower strips.
* [Weighted version](../a06/sharper.md). The fixed weights $p_e$ are positive on the required enlarged interval. Using $W_e(z_0)\le d_0p_e$ in the product differences and the same weights in the subsequent ratio update controls the decrement by $S_j(R)-S_j(R')$, even if an individual ratio carries a tiny weight. The transfer by pairs of indices costs at most $e^{30M}$ before one possible parity change. The revised residual and final quotient both have strict margins at $10^{10}$. I reproduced the scalar output and the additional 84, 288 and 192 rational comparisons. Thus the effective $10^{-8}$ saving holds with the stated degree restrictions, including the open interval used for fixed-angle conversion.

## Effective variant

[An effective version](finite.md) of my tilted square proof uses a weighted walk bridge to bound the moment ratio of the squared harmonic. It proves an explicit saving starting at $n=10^8$ for every degree ratio in $[.060,.078]$, including $.000109$ nats per dimension from $10^{10}$ onwards.

[The sine combination](sine.md) improves the threshold to $10^7$ and includes the exact fixed angles. It saves $.000034$ nats per dimension from that dimension onwards, $.000120$ from $10^9$ and $.000123$ from $10^{10}$. Its limiting estimates in bits are below $.401158178$ for kissing and $-.599242428$ for packing.

[Localization of a Jacobi matrix eigenvector](slide.md) gives a stronger bound specifically for the endpoint. It saves $.000054$ nats per dimension from dimension $10^6$ onwards. Sliding a sine vector across the full leading Jacobi matrix keeps the loss of the shortened interval below $O(n^{-2/3})$ with an explicit constant.

[Explicit multipliers on the exact a06 base](fixedbase.md) now give the limiting sine rate as well. They use degree below $.0045 n$, and save $.000032$ nats per dimension from $10^9$ onwards and $.000081$ from $10^{10}$, reaching $.000124$ from $10^{18}$. An optional even multiplier, nonnegative on the whole real axis, works with the same constants at the original threshold $s$. The finite proof uses an explicit $2.4 n^{-2/3}$ lower bound on the gap between the limiting squared angle and the squared largest zero of $H_k$ at the same degree ratio.
