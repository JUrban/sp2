# A joint certificate at 79 near directions

This strengthens the [finite-set volume theorem](README.md) by replacing $0.003000$ with **$0.003400$**. The resulting volume per center exceeds $12.911692144812513$. The density is strictly below **0.400235129686405** and, using also [a19](../a19/README.md), strictly below **0.400203110876030**. The [same verifier](verify.py) checks both results. We use the notation and units of the main proof.

## 1. Combining the pair and triple inequalities

Restrict to any 79 near directions. The original verifier keeps separate bounds on $a(u)+r$ and $W(x,y,z)$. Here we use their sum over a triple, allowing more flexibility in how the pair terms are distributed. Use the same definitions in section 3 of the main proof with [the new coefficients](fused.json), increasing degree 6 to degree 10, so the $l$th Chebyshev list ends at $10-l$.

For sorted angular coordinates $x\le y\le z$ of a triple define
$$
 \sigma(x,y,z)=
 \begin{cases}
 -10^6\sum_{j=0}^2 f_j(x,y,z),& x\le0.22\ \text{or}\ x+y+z\le1.19,\\
 0.31,& x\ge0.49,\\
 0,&\text{otherwise}.
 \end{cases}
$$
This is at most the available $\tau$. For $x\le0.22$ use Cauchy–Schwarz against a weighted sum of the three directions with weights $1,1,0.4$, where the first two have cosine $x$. A point in all three caps would imply
$$
 2.4^2\le 1.67(2+2x+0.16+0.8(y+z))\le1.67(2.44+0.16+1.6\cdot0.51),
$$
which is false. Thus the overlap vanishes. The other cases are in the main proof.

Write $P(u)=a(u)+r$ locally. The [joint verifier](fused.py) proves
$$
 W(x,y,z)+\tfrac1{77}\sum_{u=x,y,z}(P(u)-q(u))\le\sigma(x,y,z)+0.00018 .
$$
Each pair occurs in exactly 77 triples. By the same harmonic positivity as before,
$$
 \sum_{i<j}q(u_{ij})+\sum_{i<j<k}\sigma_{ijk}
 \ge \binom{79}2 r-79c-\binom{79}3\,0.00018>2454 .
$$

The verifier partitions each axis at $-1,-0.91,-0.87,-0.40,0.22,0.25,0.30,0.49,0.50,0.51$. It lowers the constant 45 to 40 on the interval ending at $0.49$. Each actual charge formula is covered, including its endpoint by the appropriate adjacent interval. The verification on the sorted boxes uses the same two Bernstein tests and infeasibility tests as in section 5 of the main proof. For the new additive pair terms, form $(P-q)/77$ on each interval, express it in the first-kind Chebyshev basis with domain rescaled to $[-1,1]$, and replace all terms above degree 12 by the sum of absolute values of their coefficients. This gives a pointwise upper bound because $|T_i|\le1$ there. The exact degree-12 polynomials are added to the three respective axes. The scale of upward rounding is $10^8$.

## 2. Contributions outside the joint certificate

On the entire graph, each near pair contributes a further $0.008$ by [the strengthened pair test](PAIRS.md). For exactly 79 near directions we also use [a44's estimates](../a44/d6/SHARP.md) on the same cliques. The refined triple perturbation there gives $\tau>0.333$ throughout $[0.48,0.51]^3$. Each three-clique therefore leaves at least $0.023$ available in addition to $\sigma$. With $K_3$ counting ordered three-cliques, a44's combination of the recurrences of [the four-clique proof](CLIQUES.md) now gives
$$
 10^6J_x+0.023K_3/6+\sum W_*(u_{ij})+6000\mathcal E>498.7+69 .
$$
The sum runs over unordered near pairs. The [arithmetic check](sharper.py) computes the multipliers exactly before testing the charge bounds. The coefficients of $H_0,H_1,H_2$ in this combination are $2(aB+bb_1),28(ab_2+b),364a$ respectively, with $a=0.1672/24,\ b=0.023/6$ in the notation of the clique proof.

The same script independently checks the numerical inputs to the triple perturbation. For the regular integral it uses [a44's Hermite upper bound](../a44/d6/LI.md). In the notation of [the triple proof](TRIPLES.md), set $t=x_1^2+x_2^2+x_3^2$ so $q_0=8t-2$. Apply Hermite interpolation to the quartic envelope as a function of $t$, at the simple node $1/3$ and double nodes $4/9,2/3,8/9$. The signed derivative checks give a nonpositive seventh derivative, hence the interpolation error (function minus polynomial) is nonpositive on $[1/3,1]$. To average the interpolant, use the exact moments
$$
 \mathbb E t^n=\frac{2n!}{(2n+2)!}\sum_{i+j+k=n}
 \frac{(2i)!(2j)!(2k)!}{i!j!k!}
$$
from simplex integration. This gives regular volume below $44.025$ in millionths. The derivative check uses the expanded cube and gives $119$ as needed.

## 3. Cases

Write $m$ for the middle count and $n$ for the near count. For $m\ge3$ or $n\le74$ the main proof already gives more than 3400. If $m=2$ and $n\ge75$, mix the two marked inequalities with prices 90 and 270 equally for each mark, then average the two marks. This gives price 90 per incident pair, at most 90 total overcount between the marks, and with (3) in the main proof gives at least $(1399+4178)/2-90+1727$.

Suppose $m\le1$ and $n\ge75$.

* For $n=75,76$, use the $k=78$ radial bound and (3), giving more than $1475+2\cdot1325-1200+1727$. For $n=77$ the corresponding sum exceeds $1475+1325-1200+1933$.
* For $n\ge78$ with one middle neighbor the marked inequality and (3) give more than $1399+2038$.
* With no middle neighbors, $n=78$ gives more than $1475+2038$. For $n\ge80$ use the $k=80$ radial bound with the joint inequality on any 79 directions, giving more than $986+2454$.
* For $n=79$ with no middle neighbors, the $k=79$ radial bound covers the $6000\mathcal E$ charge. Adding the joint bound and the remaining contributions gives more than
$$
 365+2454+498.7+69+0.008\binom{79}2>3400.
$$

This proves the claimed improvement by the summation and density argument in the main proof.
