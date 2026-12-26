# A scalar estimate for the three-axis split

Number the layers $0,\ldots,4$, and use $A=\{0,1,2\}$, $B=\{3,4\}$. In the three varying axes take the two frames to be $I$ on $A$ and $I-\tfrac23J$ on $B$, where $J$ is the all-ones matrix. All shifts are arbitrary. As in the [parallel-layer argument](../line14.md), assume a packing of five full $D_{13}$ layers at separation $\sqrt2$, in a span strictly below $1/2$. Multiply heights by two and stretch slightly, keeping the span below one. On each pair $e$, write $D$ for squared distance between the internal shifts modulo the sum of the translation lattices. The resulting height difference $v$ satisfies $4D+v^2\ge8$, strictly when the heights differ, and $4D>7$.

Use ten common internal columns and the height column. For a common internal column write $t$ for the circular distance of doubled shifts modulo two. In the varying block let $x$ be the physical vector of doubled shift differences, in the coordinates of the first frame. Use the block cost
$$
 b_e=\begin{cases}
  \operatorname{dist}(x,H)^2, & e\text{ mixed},\\
  \sum_{i=1}^3 g(t_i), & e\text{ within one group},
 \end{cases}
 \quad H=2\mathbb Z^3+\tfrac23(1,1,1)\mathbb Z,\qquad
 g(t)=\tfrac12(t+t^2).
$$
Here $t_i$ uses the common frame of the pair, applied in the varying block. Let $f$ be piecewise linear at $k/20$, with knot values $t^2$ through $k=10$, followed by the following values multiplied by $10^{-4}$.
$$
3035,\ 3650,\ 4325,\ 5050,\ 6050,\ 7400,\ 8300,\ 8950,\ 9500,\ 10000.
$$

**Claim.** Every pair satisfies
$$
 4D\le b_e+\sum_{\text{ten common internal axes}} f(t).
$$
Also $f(v)\ge v^2$ and a mixed pair has $b_e\le11/9$.

## Preliminary budget

On a mixed pair the sum of the doubled integer grids in the varying block equals $H$ by the formula for the relative frame. To bound its squared distance, average over the three diagonal translations modulo two. In each coordinate the three circular distances have average square at most $11/27$, by convexity between antipodal breakpoints. At a breakpoint the distances are $1,1/3,1/3$.

Let $Q$ and $m$ be the sum of squares and maximum of the $t$ on the ten common internal axes, including also the three varying axes for a within-group pair. Put $c=b_e$ on mixed pairs, $c=0$ otherwise. We have
$$
 7<4D\le c+Q+4(1-m),\qquad Q>3-c+4m. \tag{1}
$$
On mixed pairs first realize the distance to $H$ by arbitrary integer vectors on the varying block. The two remaining required parities can be realized by any common-axis difference of the correct sum parity. Rounding with at most one flip at a largest residual gives (1). For a within-group pair apply the same parity argument on all thirteen axes.

Define
$$
 w(t)=\frac{52t^2}{16+36t},\qquad
 w_0(t)=\frac{7t^2}{3+4t},\qquad
 p(t)=2(1-w(t)-w(1-t)),\quad u(t)=1-w_0(t)-w_0(1-t).
$$
Since $w_0\le w\le t$, (1) gives a budget for $4D+v^2$ using $w$ on the eleven common columns, $w_0$ on the varying axes of a within-group pair, and $b_e$ on a mixed pair. Indeed on a mixed pair the extra charge over $Q$ is at least $4(1-m)Q/(16/9+4m)\ge4(1-m)$. Within one group use denominator $3+4m$ instead.

Each common column costs at most six with loss at least $p(t)$ for any one pair by the [circle loss argument](../cover13.md#circle-costs-and-their-loss), which uses only convexity and $0\le w(t)\le t$. In each varying axis the $A$ triangle costs at most two and the $B$ pair at most one, with loss at least $u(t)$ on any distinguished within-group edge. For the triangle the other two distances sum to at most $2-t$ and cost at most $1+w_0(1-t)$ by convexity. Summing the charges gives an available loss
$$
 C=11\cdot6+3\cdot3+6\cdot11/9-80=7/3 .
$$
For each pair,
$$
 \sum_{\text{ten common internal axes}} p(t)+
 \sum_{\text{varying axes on a within-group pair}}u(t)\le C . \tag{2}
$$

## Maximum residual

Writing $z=t(1-t)$ and $a=16/9$, one has $p(t)=2a(2a+4)z/(a(a+4)+16z)$ and $u(t)=30z/(21+16z)$. Both are concave and symmetric. We have $u\le p$ and each divided by $t^2$ decreases for $t>0$. By (1) we must have $m>1/2$, since $Q\le13m^2$ within groups and $Q\le10m^2$ across groups. On mixed pairs (2) is at least $(16/9+4m)p(m)/m^2$. Within groups it is at least
$$
 (3+4m-3m^2)p(m)/m^2+3u(m)
$$
by bounding the varying-axis square sum by $3m^2$. Both lower bounds decrease on $[1/2,1]$ and exceed $C$ at $m=.82$. Hence $m>.82$.

## Conversion to the stated costs

For $m$ in a slab $[l,r]$ between $.82$ and $.98$, use the following triples $(R,G,E)$.
* On mixed pairs use $(16/9+4l,4(1-l),C)$.
* Within groups use both $(3+4l,4(1-l),C)$ and $(3+4l-3r^2,4(1-l)-3r(1-r)/2,C-3u(r))$.

It suffices to find $\alpha,\beta\ge0$ satisfying
$$
 \alpha R-\beta E\ge G\quad\text{for each listed triple},\qquad
 f(t)-(1+\alpha)t^2+\beta p(t)\ge0\qquad(0\le t\le r). \tag{3}
$$
Indeed, the extra charge above $Q$ on common internal axes is bounded below using (3). On each varying axis within a group add
$$
 g(t)-(1+\alpha)t^2+\beta u(t),
$$
whose minimum on $[0,r]$ is at $0$ or $r$ by concavity. Thus the total extra charge is at least $\alpha Q-\beta C$ plus, within groups, three times that minimum. The first inequalities in (3) ensure this pays $4(1-l)$ for either endpoint choice, using (1) and (2).

The [rational check](check_scalar.py) uses 160 slabs of width $.001$ in each case. For any $\alpha$ we may take $\beta$ equal to the minimum of $(\alpha R-G)/E$ over the applicable triples. Imposing nonnegativity of each expression and testing the last inequality in (3) with each expression in turn at all knots through $r$ and at $r$ gives linear inequalities in $\alpha$. The script finds a nonempty interval. Concavity on each knot interval proves (3) throughout.

For $m\ge.98$ take $\alpha=1-m$ and $\beta=3(1-m)/5$, with $l=r=m$. After factoring out $1-m$, the mixed comparison follows from $16/9+4m-3C/5\ge4$. For within-group pairs the second comparison follows from
$$
 3+4m-3m^2-3C/5\ge 2.6>4-3m/2,
$$
and the first is immediate. The check verifies at the knots through $.95$ that
$$
 f(t)-t^2\ge\bigl(t^2-3p(t)/5\bigr)/50.
$$
This extends between knots by concavity of the difference. Since $f(t)\ge t^2$, the last inequality of (3) follows through $.95$. Above $.95$ use $f(t)=t$ and $t-t^2\ge(1-m)t^2$ for $t\le m$. This proves the claim. $\square$
