# Mixed radii in the angular inequality

[Weights and positive sums](../weighted.md) · [Common-neighbor bounds](../caps.md) · [Single radius](../shell/proof.md) · [Proof input](witness.json.xz)

This note gives the reduction to twenty sign checks. Use $N=7220$ for the kernel coefficients. The threshold for excluding a configuration can be higher than this parameter.

## Reduction to four radii

Use a center $p$ of any packing in dimension sixteen with separation at least two. Write $s$ for squared distance from $p$. For $i=0,1,2,3$ put
$$
 z_i=16370,\ 16357,\ 16345,\ 16335\quad\text{respectively},\qquad
 q_i=(z_i/16384)^2,\quad S_i=4/q_i,
$$
$$
   w_i=1,\quad 0.985,\quad 0.971,\quad 0.958
   \quad\text{respectively}.
$$
Retain $4\le s\le S_3$ and label a point by the least $i$ with $s\le S_i$. In the version using only the first three labels, retain $s\le S_2$. Assign weight $w_i$. Move each point out to $S_i$ in squared radius. Separation is preserved by the [outward rounding argument](../weighted.md). Apply the inversion of the new star. A vertex of label $i$ now has squared norm $q_i$ and weight $w_i$. Every distinct product is at most $1/2$. In particular no condition on the activity of a separation constraint is needed. The four squared radii are approximately $4.006845,4.013216,4.019111,4.024034$.

In the rest of the proof indices stand for individual neighbors. The letters $q,w$ still indicate the respective values at their labels. The pair variable is $t_{ij}=x_i\cdot x_j$ for inverted vectors $x_i$.

## Nonnegative sums

Define $A_{i;jk},B_{ij}$ below and $D_{ij}=A_{i;jj}$. Use the [ordered-triple formula](../weighted.md) with $a=(N-2)/(N-1)$ and one change. The expression is
$$
 a A_{i;jk}+
 \frac{a w_jD_{ij}}{M-w_i-w_j}+
 \frac{N-2}{N-w_i-w_j}\left(B_{ij}+\frac{w_i B_{ii}}{N-w_i}\right)
 +3(N-2)\sum p_{ij}\left(\frac{K_{ij}}{N-w_i-w_j}-\frac{J_{ij;k}}{w_k}\right).
$$
All indices are distinct. Here $M=7244$ if any of the three labels is 3, and $M=7220$ otherwise. Only the denominator of the rooted diagonal uses $M$. If total weight $n$ is at least 7244, or at least 7220 in the version with no label 3, the sum of this expression with weights $w_iw_jw_k$ is nonnegative. Indeed the pair and charge parts are covered by the Cauchy matrix argument since $n\ge N$. In the rooted diagonal, $D_{ij}\ge0$ and $M\le n$ so replacing $M$ by $n$ gives a lower bound. Now summing over $k$ restores the diagonal exactly. Since each weight is at most one, the threshold requires at least three indices.

## Polynomial data

Use normalized Gegenbauer polynomials $P_k^{(m)}$ in dimension $m$, with value one at one. Use $B_{ij}$ given by coefficients $\texttt{b}$, divided by $2^{144}$, on $P_k^{(16)}(t_{ij}/\sqrt{q_i q_j})$ for $1\le k\le72$. Each coefficient is nonnegative.

For $0\le r\le36$ define a vector polynomial $F_{ij,r}(u)$ using the array
$$
   \frac{\texttt{F}[r]+(1-q_i)\texttt{T}[r]+(1-q_j)\texttt{V}[r]}{2^{72}} .
$$
Rows are powers $0,\ldots,36-r$ of $u$. Columns are vector coordinates. Pad the two correction arrays with zeros after column four and set them to zero for $r\ge10$. Let $u=t_{ij}, v=t_{ik}, t=t_{jk}$ and
$$
 X=t-uv/q_i,\qquad Y=(q_j-u^2/q_i)(q_k-v^2/q_i).
$$
Take
$$
 A_{i;jk}=\sum_{r=0}^{36}
 \langle F_{ij,r}(u), F_{ik,r}(v)\rangle\,Y^{r/2}P_r^{(15)}(X/\sqrt Y).
$$
Use polynomial continuation at $Y=0$. The harmonic term is positive semidefinite in $j,k$ for fixed $i$ by projecting away from $x_i$ and applying the addition formula with an individual length factor. Its product with the vector Gram matrix is positive semidefinite. This establishes all required positivity.

## Geometric prices

Each $p_{ij}$ is a nonnegative integer coefficient in units of $2^{-42}$ times a triangular hat in $t_{ij}$. The standard 436 hats and the extra tilted list have the layout of the [contact proof](../../record/verification.md), enumerated by $\texttt{read_prices}$ in [cover.cpp](cover.cpp). For clarity the code uses internal types 0 through 12. For a fixed edge with product $t$ let $u,v$ be the two products with the third point $k$.

* For any linear combination $s=\alpha u+\beta v$ put $L=(\alpha^2 q_i+\beta^2 q_j)/2+\alpha\beta t$, with $i$ the endpoint of $u$ and $j$ the endpoint of $v$. The ordinary projection rule uses $K=L$ and $J=((s_+)^2-L)_+/(2q_k-1)$ by [the weighted projection estimate](../weighted.md).
* Type 1 uses the negative sum. Types 2 and 3 together use both signs of the difference, with a copy of the allowance for each sign. Type 12 averages the two orders of the given linear combination. Its direction coefficients are in units of $1/64$.
* For type 0 use the positive sum. When $L>15/16$ use $K=15(1-L)$ and $J=((s_+)^2-L)_+$ instead. This is the [mixed rank rule](../weighted.md) since each such hat ends at or below zero. This switch is determined by the pair alone. Types 4 through 10 use the positive sum and $r=\mathrm{type}-3$ in the [integer bound](../inversion.md), with the actual $L$. Thus $K=r(r+1-(r+2)L)_+$ and $J=((r+1)(s_+)^2-(r+2)L)_+$.
* Type 11 uses $(1+e(u+v-1))_+$. For mesh 64 use [the mixed cap calculation](../caps.md) with lower squared norm $q_3$. For mesh 128 use the adaptive slopes of [the inversion argument](../inversion.md).

Each inequality $\sum_{k\ne i,j}J_{ij;k}\le K_{ij}$ holds on the support of its hat. The price contribution to the **average over the six orders** is a sum over the three edges with no factor of $1/3$. This accounts for the factor three in the ordered formula.
## On each triple of labels

Take $\xi_0,\xi_1,\xi_2$ in cyclic edge order $01,12,20$ and use the necessary conditions
$$
 -\sqrt{q_i q_{i+1}}\le\xi_i\le1/2,\qquad
 q_0 q_1 q_2 +2\xi_0\xi_1\xi_2-\sum_i q_{i+2}\xi_i^2\ge0
$$
with indices modulo three. Here $q_i$ is indexed by the vertex of this triple. The task is to verify the average of the displayed ordered expression plus $2^{-30}$ is nonpositive throughout this domain. Any ordering of labels can be put in nondecreasing order by simultaneously permuting the vertices. All twenty multisets are needed.

[exact.py](exact.py) uses the Gegenbauer power formula from the [sphere check](../shell/input.py). At a root the $r$th harmonic factor is a sum of coefficients times $X^{r-2m}Y^m$. Multiply by the bivariate Gram polynomial, then cycle the three results. Compute the restored diagonal independently using $X=q_j-u^2/q_i$ for a repeated leg. For each unordered edge include half the sum over its orders, divided by three, and $2^{-30}/3$. Use Bernstein degrees 36 in each variable for the rooted terms and degree 72 for the univariate terms. Round each ordinate up to units of $2^{-42}$. The [other expansion](compare.py) first divides every product by the product of lengths. It rotates unequal legs through a Clenshaw recurrence for the rooted terms, uses Horner evaluation for the diagonal, and restores the original coordinates only in the polar conversion. It independently computes the geometric allowances and compares every integer given to the cover.

[cover.cpp](cover.cpp) applies [the contact subdivision proof](../../record/verification.md) with the following changes.

1. The input lengths have denominator $2^{14}$. This gives exact squared norms and length products in the product units $2^{-29}$, also allowing the exact average of two squared norms. The Gram ordinates have three distinct multipliers on the squares. Use a sorted-domain restriction only for axes opposite vertices of identical length and weight. Check symmetry of their integer polynomials first. The depth records the cyclic permutation of the axes for every calculation.
2. Bound the charges by the same affine supports. Multiply the allowance by $(N-2)/(N-w_i-w_j)$ and the negative charge by $(N-2)/w_k$, also dividing by $2q_k-1$ where specified. Every integer division rounding the value of a price term goes upwards. On a type 0 box straddling $L=15/16$, use either affine upper bound on the minimum and omit the extra reciprocal on the charge. This is safe because the actual positive charge before multiplying by the price is nonnegative. The tangent approximation itself can have either sign.
3. For the arithmetic sizes in the new step let $U=2^{29}$. Before multiplication by $N-2$, in units of $U^2$, the absolute cost of a squared tangent including its threshold is at most $3\cdot192^2+2\cdot96^2=129024$ for tilts. The two coefficients have absolute values at most 96, and the expansion is $p(2s-p)-L$ for a fixed nonnegative $p$. For ordinary or strengthened squares it is at most $8\cdot12+9\cdot2=114$. For ramps the bound is 767 by $-2\le u+v\le1$. All budgets are at most 18432 in these units. The product by $N-2$ and $U$ is below $2^{118}$. The division using $2q_k-1$ and the division using the weight enlarge together by less than $9/8$ before rounding, using $q_k\ge 4000/4025$ and $w_k\ge0.958$. For each of the three maxima $b$ above one has $b\cdot7218\cdot9/8+18433$ below $2^{30},2^{20},2^{23}$ respectively. These bounds absorb the rounding. Multiplying back by $U^2$ and shifting by 37 for tilts and 24 otherwise gives upper bounds $2^{51},2^{54},2^{57}$. The integer price is at most $2^{40}$ and the hat numerator at most $U$. The product therefore has magnitude at most $2^{126}$ and is rounded up after division by $2^{63}$. The remaining slope operations use widths below $2^{38}$ and at most 4096 charges. The other integer estimates in the contact proof apply unchanged. In the Gram test the multipliers on the squares and the product of the three squared norms have only decreased.

## Comparison with the kernel

By the [full-annulus comparison](../full/soft.pdf), for $x=(s-4)/2\in[0,1/80]$,
$$
 G_{5320}(\sqrt s)\le
 \frac{(1-x)(1-x/2)}{(1+x/2)^5}
 -\frac{x(1-x)}{800}-(5320-24576/5)\sin(\pi x)K(s).
$$
Use $K(s)\ge K(4.025)>373/10^6$ and $\sin(\pi x)\ge3.14 x$ by the cubic Taylor bound. After these replacements the right side is decreasing. Evaluate it at four and at each of the first three endpoints to cover each succeeding interval. [score.py](score.py) checks this with fractions, and checks the lower bound on $K$ by integrating $k(t)e^{-4.025\pi t}$ on $[1/16,2]$ only. Here $k$ is positive and increasing by [the shared-contact paper](../../../defect/interpolate/full/even/quad/reverse/pay/shared.pdf). In the first evaluation use the left endpoint of the seed and right endpoint of the exponential. In the second use the left endpoint of the seed with a different theta identity and integrate the exponential exactly. Both use ball arithmetic.
