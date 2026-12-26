# Endpoint stability and periodic equality in the full block theorem

Use the hypotheses on rotations and minimum separation of [the 14D theorem](../../lead/line/blocks.md). For this extension we assume the block decomposition for the five layers under consideration **including at the endpoint span or slightly beyond**. The hypothesis only for spans strictly below $1/2$ does not give that.

Let $s$ be twice the span of five occurrences. The theorem gives $s\ge1$. Normalize the heights by translating and dividing by the original span to give five numbers in $[0,1]$ including zero and one. Put
$$
 \eta=s^2-1,\qquad d=\text{second largest of the five distances to }\{0,1\}.
$$
Then
$$
 0\le\eta\le10^{-6}\quad\Longrightarrow\quad d\le 50000\eta. \tag{H}
$$
In particular at span exactly $1/2$ at least **four occurrences are on the two endpoints together**. Periodic equality of number density therefore forces four occurrences at each height of a grid of spacing $1/2$. We also give a linear bound on the total deviation of short strings of successive gaps from that grid. These are assertions about projected heights, leaving internal shifts and frames unrestricted within the stated packing model.

## A balanced cut of the height column

Use the two [common-frame weight lists](../../a17/line14.md#3-two-finite-statements) and the [exceptional single-block list](../../a17/three/README.md#weighted-rounding). In increasing order write the heights as
$$
 0=x_0\le x_1\le x_2\le x_3\le x_4=1.
$$
After reflection if necessary take $x_2\ge1/2$. Cut off indices 0 and 1 from the other three. For every weight $\lambda$ on the three lists, with **the first common-frame list used only if $x_1\le1/2$**, this cut satisfies
$$
 H_\lambda(x)=\sum_{i<j}\lambda_{ij}\left(c_{ij}-(x_i-x_j)^2\right)\ge d/16. \tag{1}
$$
The lists are closed under permutations, so this also holds for arbitrary labeling.

Write $x$ as the expectation of a random ordered vector $V$ whose coordinates are in $\{0,1/2,1\}$. Round each coordinate to one of the endpoints of its half-interval by comparing its fractional part in units of $1/2$ with the same uniform random number. This preserves order, fixes the three knots and preserves the restrictions on $x_1,x_2$. There are at most seven possible corner vectors. The short check [equality.py](equality.py) gives $H_\lambda(V)\ge0$, with at least $1/4$ if two or more coordinates equal $1/2$. It also verifies $\sum\lambda_{ij}\le72$, and the positive support is connected on all five vertices or is a complete graph on four.

Writing $z=V-x$, we have
$$
 H_\lambda(x)=\mathbb E\left[ H_\lambda(V)+\sum_{i<j}\lambda_{ij}(z_i-z_j)^2\right].
$$
When the support is connected, the sum of squares is at least $\max |z_i|^2/4$ by a path of at most four edges from a fixed endpoint. If $d\le1/4$, choose a coordinate at distance $d$ from the endpoints. Its variance is $d(1/2-d)\ge d/4$, giving (1). If $d\ge1/4$ and $H_\lambda(V)=0$, at least one of the two coordinates at depth at least $d$ is rounded to an endpoint. This gives $d^2/4\ge d/16$. Positive values of $H_\lambda(V)$ already give at least $1/4$ by integrality.

For a four-vertex support choose a supported coordinate of depth $u\ge d$. The support contains at least one fixed endpoint, so its sum of squares dominates this coordinate's squared error. If $u\le1/4$ use the same variance bound. Otherwise at a zero of $H_\lambda(V)$ every supported coordinate is at an endpoint. Indeed if a supported coordinate equals $1/2$, the six unweighted squared distances on these four vertices sum to at most $2+3/4$, by the three possible multiplicities of $1/2$ and the endpoints. Their cut cost is at least three, and these weights are all one. Thus with zero margin we have error square at least $u^2\ge d/4$. The positive-margin case is as before. This proves (1).

## Uniform costs close to the endpoint

We check the modifications to the [block reduction](../../lead/line/blocks.md) and its cited proofs. Write $v$ for a normalized height gap, and $D$ for squared internal distance. Do not stretch. Now
$$
 4D\ge7-\eta,\qquad 4D+v^2\ge8-\eta. \tag{2}
$$

Every pair still shares an axis by the same averaging bound $4D\le13/2$ in its absence. The block replacement for $4+1$ uses only that fact. In the first pair estimate of the reduction, $m>13/20$ and four differing three-spaces remain excluded by the strict numerical margins there. With at most three such spaces the bound on $c-3km/5$ is at most $2.9$ by the integer dimension constraint. Thus $Q\ge (4-3k/5)m$ and $4D\le c+\sum t$ as before. Here $k$ counts the exceptional blocks and $m$ includes all residuals as in that proof.

The listed losses of varying blocks now sum to at most $4+10\eta$. They are rational with denominators dividing 90, using the same fixed upper charges per frame type, so their sum is at most four. If the sum equals four, the loss from the normalized height column is at most $10\eta$. Since $\sum v\le6$, this gives
$$
 d\le\sum_{i=1}^3 2x_i(1-x_i)\le\sum_{i<j}v_{ij}(1-v_{ij})\le10\eta.
$$
Otherwise we have the original list of remaining cases.

### Preliminary charges

In each remaining case redefine $m$ to be the maximum on the **pair's shared internal axes**, and $Q$ their squared sum. For the residual block cost $c$ of that pair,
$$
 Q\ge3-c+4m-\eta.
$$
Here $m>1/2$. Indeed with zero, one or two differing exceptional blocks the upper bounds on $Q$ are respectively $13m^2,10m^2,7m^2$ when the other axes agree. For one varying plane or three-space with a shared axis the bound is $11m^2$ and $c\le2/5$. The ordinary three-space uses $10m^2$ and $c\le5/6$. Each quadratic comparison is strict against $3-c+4m-\eta$ at both ends of $[0,1/2]$.

Write $W_a(t)=(a+4)t^2/(a+4t)$ and $p_a=2(1-W_a(t)-W_a(1-t))$. The original proof for each case uses the prescribed $0<a\le3-c$ on each shared internal axis, possibly different across axes. The gain over $Q$ is at least
$$
 \frac{4(1-m)Q}{3-c+4m}\ge4(1-m)-\eta,
$$
since $4(1-m)\le 3-c+4m$ here. Each preliminary pair demand is therefore at least $8-2\eta$ including height. Every preliminary total loss allowance $C$ becomes $C+20\eta$. In the [common-frame rows](../../a17/line14.md#2-four-scalar-bounds), switching rows on a column with excess loss at least $\gamma$ still saves that amount in each individual budget, so this convention applies to **each** row.

For every lower threshold on $m$ used in the original proofs, [scalar.py](scalar.py) checks the strict comparison with $-10^{-6}$ on the lower bound on $Q$ and $+20\cdot10^{-6}$ on the loss allowance. The monotonicity on $[1/2,1]$ still follows since each expression uses decreasing functions $p_a(m)$, multiplied by a positive decreasing factor of the form $(3-c-\eta)/m^2+4/m-b$ with $0\le b\le3$, or takes the minimum of such bounds. The single-block within-group estimate adds a positive multiple of $p_3(m)$.

### Final scalar charges

The [independent rational calculation](scalar.py) verifies the original scalar profiles, with $0\le\alpha\le1$, $0\le\beta\le2$ throughout the slabs. The explicit formulas beyond the slabs have these bounds as well. In the common-frame, exceptional single-block and exceptional double-block proofs, the extra charge pays at least $4(1-m)-41\eta$. Indeed the lower bound on $Q$ loses $\eta$ with coefficient $\alpha$, and the upper bound on the available loss increases by $20\eta$ with coefficient $\beta$. All terms in the concavity test on the three within-group axes of [the single-block estimate](../../a17/three/scalar.md) are unchanged. In the double-block proof with at most one differing block take $\alpha=(1-m)/m$, $\beta=8\alpha/3$. Thus the final pair costs meet at least
$$
 8-42\eta . \tag{3}
$$
The normalized height may always be charged at its exact squared difference $v^2$ when the integer argument only requires a weighted bound for that column.

## Completing the cases

* **One plane.** In [the planar proof](../../lead/line/README.md#the-remaining-split), the distinguished loss at $1/4$ still exceeds $2/5+20\eta$. Replace the error $2/15$ by $(2/5+20\eta)/3$ and the demands eight by $8-2\eta$. Cross counts remain at least eight, within counts in total exceed 25, and the same contradiction follows.
* **Three classes.** In [the three-class proof](../../a53/three/README.md), a negative preliminary balance is impossible since it would be at most $-1/90$. The common squared sum, allowing $b$ shared axes in the rotating block, is at least $3-c-\eta+4m-bm^2$. The check gives $m>.9$ as before. The piecewise conversion uses $1+20\eta$ in place of one and $3-c-\eta$ in place of $3-c$, and [scalar.py](scalar.py) checks the remaining strict margin. Thus even using (3) and total final error allowance $1+420\eta$ the integer counts are at least seven across groups and five within. In $3+1+1$ the count on the three same-frame edges is at least $3(8-42\eta)-6-3(1+420\eta)/2>16$. The two parity contradictions persist.
* **Two exceptional blocks.** In [the double-block argument](../../lead/line/double.md) the common-column allowance becomes $2/3+420\eta$. Therefore $R_e\le1/3+210\eta$ and $\sum R_e\le1+630\eta$. The upper bound on $d_e$ there increases by an additional $42\eta$ in view of (3). The integer differences are still nonnegative since $7/9+252\eta<1$. Summing on the same union of at most six edges would give $6\le4+1+8/9+(630+6\cdot42)\eta<6$.
* **Common frame or one exceptional block.** Suppose $d>50000\eta$. Use the [common-frame proof](../../a17/line14.md) or [eleven-column proof](../../a17/three/README.md), with (3), rounding the common internal columns by exactly the same simultaneous inequalities. In the common-frame case switch to the next row whenever needed as before. Also switch voluntarily from the first row if $x_1\ge1/2$ in the order of (1). This is permitted because the height column then has excess loss at least one. Indeed convexity bounds $\sum W_3(v)$ by the maximum on the four ordered vertices with all three interior entries in $\{1/2,1\}$. That maximum is $4.4$, and $\max p_3\le.6$. Thus the saving of $.20$ is available.

  In either proof round **height itself** by (1), paying its exact squared differences. The strictly positive weighted gain $d/16>72\cdot42\eta$ restores every strict inequality required by the corresponding count lemma, because each weight sums to at most 72. In the aligned case this contradicts the multiset bound directly. In the exceptional case this proves (2) of the eleven-column proof with strict sign, giving the same unique count and the strict three-point contradiction. These exclude $d>50000\eta$.

This proves (H).

## Consequences for projected gaps

Now assume one common decomposition of the stated kind, or assume its existence separately for every five occurrences of span at most $\sqrt{1+10^{-6}}/2$. Take $N\ge5$ consecutive occurrences in an interval of length $L$. Double the heights and write $g_i$ for their successive gaps, $i=1,\ldots,N-1$. Put $s_i=\sum_{k=0}^3g_{i+k}\ge1$ and $\epsilon_i=s_i-1$ for $1\le i\le N-4$. Then
$$
 \sum_{i=1}^{N-4}\min_{j=1,2,3,4}\|(g_i,g_{i+1},g_{i+2},g_{i+3})-e_j\|_1
 \le 21\cdot10^6(8L-N+4)+6. \tag{4}
$$
Here $e_j$ are the four coordinate vectors. The coefficient is conservative.

For $i\le N-7$ let $E_i=\max_{0\le h\le3}\epsilon_{i+h}$. If $E_i\le4\cdot10^{-7}$, (H) on all four windows gives at most one occurrence at distance above $100001 E_i$ from both endpoints in each window, since $50000(1+E_i)(2+E_i)<100001$. Also $|g_{j+4}-g_j|=|s_{j+1}-s_j|\le E_i$ for $i\le j\le i+2$. Among the four gaps starting at $i$, at most one can exceed $100002 E_i$. Otherwise rotate to start at one large gap so the second is at position three or four, possible by choosing their longer cyclic separation. In the actual window starting there each of those two gaps is above $100001 E_i$, by the bound on repeated gaps. There are then at least two occurrences between the gaps too far from both endpoints. Thus the distance from a coordinate vector is at most $(6\cdot100002+1) E_i$, using the sum $s_i$.

For larger $E_i$ bound the distance by $2+E_i\le5000001 E_i$. Since $\sum E_i\le4\sum\epsilon_i$, and the last at most three windows cost at most six plus their excesses, (4) follows from $\sum\epsilon_i\le8L-N+4$.

If the projected multiset is periodic and number density is four, its occurrence density is eight by the bounded-tile count. The mean $s_i$ is one, so all $s_i$ equal one. The argument for $E_i=0$ gives every four doubled gaps equal to a coordinate vector. Periodicity of the gaps with period four follows by subtraction of consecutive sums. This gives the claimed equality pattern. Only the exact endpoint case of (H) is needed here, so the five-layer hypothesis at spans at most $1/2$ suffices for periodic equality.
