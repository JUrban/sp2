# A positive span gap for an exceptional three-space, including both coupled cases

**Theorem.** Consider the [one exceptional three-space split](../../../a17/three/README.md), optionally with [one](../../../lead/line/coupled/README.md) or [two](../../../a17/rotation/coupled/README.md) Hadamard blocks as there. For five full $D_{13}$ layers at separation $\sqrt2$ in these configurations, the height span satisfies
$$
 \boxed{\operatorname{span}>\tfrac12\sqrt{1+10^{-6}}.}
$$
In particular even the endpoint span is impossible. The new ingredient is that nearly saturating **both** three-point bounds severely limits the outside pair of the exceptional block.

## Near equality in the three-point bound

In the [three-point theorem](../../../a01/three/analytic.md), write
$$
 \Lambda=2\mathbb Z^3+(2/3)\mathbb Z\mathbf1,\quad
 B(x)=\operatorname{dist}(x,\Lambda)^2,\quad g(t)=(t+t^2)/2.
$$
For each pair of points put $d_i=\operatorname{dist}(x_i-y_i,2\mathbb Z)$ and
$$
 L=\sum d_i,\qquad E=\sum d_i(1-d_i),\qquad A=\sum g(d_i)=L-E/2.
$$
Take three points $x_i$ (the index now labels the point), with all three pair costs $A\ge3/8$ and sum $S$. Use $\mu=1/3600$, $\delta=.004$. Suppose for some $z$
$$
 S+\sum_{i=1}^3 B(x_i-z)\ge9-\mu. \tag{1}
$$
We will show that every pair difference modulo two is within $\delta$ in each coordinate of a binary vector of weight two, and each $B(x_i-z)\ge1-2\delta$.

Translate by $-z$ for this paragraph and use the notation of the three-point proof. Every $L\ge1/2$. In fact no $L$ can exceed $57/20$. Otherwise both endpoint values of $B$ cannot be at least $1-\mu$, since then the two prism coordinates $c,c'$ have magnitudes at least $\sqrt{1/3-3\mu}>23/40$. The difference of these coordinates is farther than $3/20$ from every odd integer, contrary to the sum of the three signed differences modulo two. Discard the endpoint with $B<1-\mu$. The remaining pair has $L\le57/20$, since all three $L$ sum to at most six and each is at least $1/2$. For that pair $B(x)+B(y)\le2+E$ and $S\le6-E$ as in the three-point proof. This contradicts (1).

Consequently each pair has nonnegative defect $e=2+E-B(x)-B(y)$. By (1),
$$
 6-\sum_{\rm pairs}L+\tfrac12\sum_{\rm pairs}e\le\mu.
$$
In particular $e\le2\mu$. For this pair use the parameters $a,b,t,V,F$ of [the three-parameter inequality](../../../a01/three/analytic.md#the-three-parameter-inequality). Then
$$
 4\le F\le4+9e\le4+18\mu.
$$

Express the parameters as the mean of a random vertex of their closed cell in the proof, with the constraints $1/2\le L\le57/20$ imposed. Write $V',F'$ for the values at this vertex. On this cell $F$ is a sum of concave quadratic terms including $\sum_i\phi_3(V_i)$, each of these last three having quadratic coefficient $-1$. Thus
$$
 \mathbb E(F'-4)+\mathbb E\|V'-V\|^2\le18\mu=1/200. \tag{2}
$$

The vertex analysis there gives the following more explicit dichotomy.

* At a new level vertex $F'\ge102/25$. At an original vertex with nonintegral $t$, $F'\ge5$. With integral $t$ all terms are integers.
* A vertex with $F'=4$ has one of two distance triples up to permutation, $(2/3,2/3,0)$ or $(1,1,0)$. Indeed if any $V'_i$ is nonzero modulo three, exactly two must be, and $t$ must be even and $a,b$ integers. The three $V'_i$ are then even. Otherwise $a=b=1/2$, and the equality requires even $t$, forcing $t=4$ and $V'=(6,3,3)$.

Call these last vertices good. By (2) their combined mass is at least $1-(1/200)/(2/25)=15/16$. Some good $v$ in $V$-coordinates satisfies $D:=\|V-v\|<.075$, since $(1/200)(16/15)<.075^2$. Every vertex with $V'\ne v$ is at distance at least $1/2$ from $v$. Indeed the original $V'$ have half-integer coordinates, and new vertices differ in $L$ by more than $1/2$ while $L$ is $1/\sqrt3$-Lipschitz in $V$. Therefore
$$
 D\le\mathbb E\|V'-v\|\le2\mathbb E\|V'-v\|^2
 \le 2(1/200+D^2).
$$
Since $D<.075$, this gives $D\le.01/.85<.012$. The distances are those of $V_i/3$ modulo two up to permutation and sign. They differ by at most $\delta$ from the indicated distance triple.

If even one pair had the first type of triple, we would obtain $\sum L\le16/3+9\delta<6-\mu$. Thus all three pairs have the second type, so $E\le3\delta$ on each. Solving the three relations $B(x)+B(y)=2+E-e$ gives $B(x)\ge1-(3\delta+4\mu)/2>1-2\delta$ for every point. This proves the assertions.

## The outside pair

The three binary differences above sum to zero modulo two, since the total possible coordinate error is $3\delta<1$. They are therefore the three distinct weight-two vectors. Permuting indices if necessary, there exists $y$ such that
$$
 x_i\equiv y+e_i+q_i\pmod{2\mathbb Z^3},\qquad \|q_i\|_\infty\le\delta .
$$
Here $e_i$ are coordinate unit vectors. For example take $y=x_1-e_1$ after labeling the supports of the two differences from $x_1$ by $\{1,2\},\{1,3\}$. This choice depends only on the triple.

For every $z$ satisfying (1), $B(y+e_i-z)\ge1-8\delta$ for each $i$. Indeed $B$ is a minimum of three sums of three squared circle distances and hence is $6$-Lipschitz for the maximum norm. Let $r$ be a nearest residual of $y-z$ modulo $\Lambda$, $m=\max|r_i|$, $Q=\|r\|^2$. Then $Q\le11/9$ and $B(y+e_i-z)\le Q+1-2|r_i|$ by choosing the sign of the unit displacement. Hence
$$
 2m\le\min(11/9,3m^2)+.032.
$$
First $m<.63$, then $m(2-3m)\le.032$ gives successively $m<.30$, $m<.03$, $m<.017$.

If both outside points $z,z'$ satisfy (1), their difference consequently lies within $.034$ of $\Lambda$ in each coordinate. In the outside frame $I-2J/3$ the lattice $\Lambda$ is invariant, since it is the sum of the two doubled integer grids in these frames. The absolute row sums of the change of frame are $5/3$. Thus all three outside-pair distances modulo two in the outside frame are at most $2/3+.034\cdot5/3<.73$. Its final cost is less than $3g(.73)<1.9$.

We also have $S\ge6-\mu-9\delta/2$. Applying the original three-point upper bound to both stars, the total final charge of all ten pairs in this block is therefore strictly below
$$
 18-S+1.9\le13.9+\mu+9\delta/2<13.92. \tag{3}
$$

## The near-endpoint count

Assume a contrary window and put $\eta=10^{-6}$. Normalize the doubled heights by dividing by $\sqrt{1+\eta}$, giving a column of span at most one. For each normalized gap $v$, $4D\ge7-\eta$ and $4D+v^2\ge8-\eta$. Use [the perturbed scalar estimates](../height.md#uniform-costs-close-to-the-endpoint) as detailed at the end of [the coupled audit](README.md#endpoint-stability). They need only those two inequalities. The final charges with the same $f$ for the height column and the exact same profiles for every other column meet pair demands $8-42\eta$. In particular the exceptional block's total charge is at least
$$
 80-420\eta-11\cdot6=14-420\eta,
$$
since the other columns each cost at most six and each Hadamard block at most 24.

Apply the same simultaneous cut rounding on all ordinary columns. The necessary weighted inequalities now have lower bound $-72\cdot42\eta>-1/300$. The [checker](count.cpp) in `near` mode allows $-1/300$ throughout. This includes the crude first filters. For every remaining case it verifies that the large-triangle bound is in use, and **both** complete graphs on the triangle and one outside point give exactly zero surplus with the weighted upper bounds. The assigned exceptional-block upper bound is nine on each of them. The six edge demands on each graph imply that the actual exceptional charge there is at least $9-6\cdot42\eta>9-\mu$. Thus (1) holds for each outside point. Now (3) contradicts the preceding total lower bound, proving the theorem.

| Hadamard triples | Cut multisets per placement | After crude filter, summed over placements | Cases after including block types and triangle alternatives | Survivors, both graphs tight |
|---:|---:|---:|---:|---:|
|0|167960|25|100|1|
|1|11440|3315|450840|16|
|2|220|6447|110475792|16|

Use the [audit instructions](README.md#replay) and run the compiled checker with argument `near`. The output is [near.log](near.log). The scalar checks are in [scalar.py](../scalar.py).

## Other small blocks

Under the [decomposition solely into blocks of dimension at most three](../../../lead/line/blocks.md), the same strict span gap follows whenever at least one exceptional $3+2$ three-space is present. Indeed by [the perturbed reduction](../height.md#uniform-costs-close-to-the-endpoint) at $\eta=10^{-6}$ we may remove lone outliers, preserving the exceptional split, and the varying blocks' total loss is at most four. The exceptional block costs a loss at least $5/3$. Each other remaining varying block loses at least three, except for another exceptional $3+2$ split with the same minimum loss $5/3$. Thus there can only be one exceptional block, now excluded above, or two, excluded by [the perturbed two-block argument](../height.md#completing-the-cases).
