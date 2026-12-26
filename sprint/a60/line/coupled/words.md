# The same span gap with arbitrary half-integral four-space blocks

In the [positive gap theorem](gap.md) we may allow **any partitions** in the at most two four-dimensional blocks. It suffices that on each four-space all relative matrices are half-integral. Four-space blocks with four or more equal frames can even have an arbitrary remaining frame. The explicit bound $\operatorname{span}>\sqrt{1+10^{-6}}/2$ is unchanged. This uses a two-interval version of the [supplement argument](../../../a53/four/supplement.md) to retain the quantitative margin.

The half-integral condition makes each pair either identical as axis frames or related by a half-sign matrix. Indeed a nonintegral unit column has four entries $\pm1/2$, so no integral unit column can coexist with it. With four equal frames use those axes in all comparisons, making adjustments in this block on a site with that frame. In particular any one outlier can be given translation zero in this block, using one of the two or more common internal axes outside all blocks for the eventual joint parity correction. A three-element class gives the Hadamard triple block of the preceding theorem.

When every class has at most two members, assign the five layers the [binary words](../../../a17/rotation/mixed.md#application-to-a-split-into-two-pairs-and-one-singleton)
$$
 (0000,1111),\qquad (0011,1100),\qquad 0101
$$
so each two-element class gets one antipodal pair and the singletons fill the remaining slots. Call this a word block. Its four columns are balanced cuts with charges zero or one in all profiles. Each pair gets either four or two, the latter possible only with a change of frame.

## Pair costs

Use the [coupled lift and parity construction](README.md#lift-choices-and-parity) with fixed residuals on all other blocks. If a word block has charge four, its own rounding absorbs parity via $4r^2+4(1-r)\le4$. Any other word block can pay its own squares, using a lift with residuals summing to at most two by complementation if its charge is two. If there are two word blocks and both charges are two, fix such a lift on each. Their squares total at most $4r$, with $r$ the maximum on those eight axes. A single parity flip costs at most $4(1-r)$ there. Thus in either case squared costs suffice outside the word blocks.

There remains one word block with charge two. Put $c=11/9$ and $b=0$ on a differing $T$ pair, or $c=0$ and $b=3$ otherwise. Write $c'$ for the actual squared residual on the differing pair, or zero on an agreeing pair. Thus $c'\le c$. Let $Q,m$ be the sum of squares and maximum over the $6+b$ other internal coordinates, including any prescribed lifts on a Hadamard triple block. The ordinary pair estimate becomes
$$
 7-\eta\le4D\le2+c'+Q+\min(2(1-m),4(1-m)^2),\qquad \eta=10^{-6}.
$$
For the linear term choose the lift with sum at most two. If $r\ge m$ is the maximum over that lift and the other $6+b$ coordinates, its square sum plus parity is at most $2r+4(1-r)\le2+2(1-m)$. The quadratic term is the [complementary-lifts lemma](../../../a17/rotation/mixed.md#a-quadratic-parity-penalty), which depends only on the four word residuals and $m$. All parity flips are still permitted, just as on the other coupled pairs.

We have $Q\ge3-c+2m-\eta$ and $m>1/2$ by $Q\le(6+b)m^2$ and endpoint comparisons. On the other $6+b$ coordinates the preliminary charges $W_d(t)=(d+4)t^2/(d+4t)$ use $d=16/9$ on the first six and $d=3$ on the agreeing $T$ axes. Thus $d\le2(3-c)$. The gain above $Q$ is at least
$$
 4(1-m)Q/(2(3-c)+4m)\ge2(1-m)-\eta.
$$
This pays the preliminary parity term up to $\eta$, retaining $c'$ on $T$. The usual total loss allowance $C=7/3+20\eta$ follows, counting the word columns as four ordinary columns of zero loss.

## Two scalar intervals

For final charges an outside pair on a Hadamard triple block can use its four there to correct parity. On all other pairs let $p=2(1-W_{16/9}(t)-W_{16/9}(1-t))$. By the [loss estimates](README.md#loss-and-weights),
$$
 \sum_{\rm first\ six} p(t)+\tfrac12\sum_{\rm agreeing\ T}p(t)\le C,
$$
since $1-W_3(t)-W_3(1-t)\ge p(t)/2$. Also
$$
 Q\ge R_c(m):=5-c-4(1-m)^2-\eta.
$$
These imply $m>.75$. For $b=0$, $6m^2<R_c(m)$ at both endpoints of $[.5,.75]$, enough by convexity of the difference. For $b=3$ the loss is at least $(R_0(m)/m^2-3/2)p(m)$, decreasing on this interval and equal to $1029554/390625>C$ at $.75$.

Use $f$ of the [three-space scalar estimate](../../../a17/three/scalar.md) on the first six coordinates and $g(t)=(t+t^2)/2$ on the agreeing $T$ axes. The following table certifies the required gain. In each row $m\in[l,r]$, and $j$ runs over $1,\ldots,20r$.

| $l$ | $r$ | $\alpha$ | $\beta$ | $\min_j h(j/20)$ |
|---:|---:|---:|---:|---:|
| .75 | .85 | .25 | .27 | $3177/1595584$ |
| .85 | .90 | .10 | .10 | $25483/3450500$ |

Here $h(t)=f(t)-(1+\alpha)t^2+\beta p(t)$. The last column follows by substitution. Since $h(0)=0$ and $h$ is concave on each subinterval between knots, $h\ge0$ through $r$. On the agreeing $T$ axes the corresponding difference $g(t)-(1+\alpha)t^2+\beta p(t)/2$ is concave throughout and bounded below by the minimum of its endpoint values. Thus the gain above $Q$ is at least
$$
 \alpha R_c(l)-\beta C+b\min\{0,g(r)-(1+\alpha)r^2+\beta p(r)/2\}.
$$
Subtracting $4(1-l)^2$ gives lower bounds $.0019,.0695$ respectively for $b=0,3$ on the first row and $.0454,.0906$ on the second, by substitution. For $m\ge.90$, both $f(m)-m^2$ and $g(m)-m^2$ exceed or equal $4(1-m)^2$ by concavity of the differences on the two knot intervals and evaluation at $.90,.95,1$. This pays the quadratic term.

The original final charge allowance $42\eta$ per edge therefore suffices. The exact [near-endpoint count](gap.md#the-near-endpoint-count) applies with each word column already a balanced cut. This proves the extension.

The table and the constants in [the span proof](gap.md) are verified by [constants.py](constants.py) using rational arithmetic.
