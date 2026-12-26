# Using the diagonal term on incomplete triangles

Take the hypotheses and notation of [the common-neighbor bound](common-neighbors.md) with the [layer extension](layers.md), optional [vector shift](vector.md) and [15-dimensional projection](projected.md). In particular $a,b,d$ are squared lengths, $x=(a+b-d)/(2\sqrt{ab})$ and $y=2(1-x)$. This refinement applies only when we group all the caps before bounding the charge on the long edge of a triangle.

## Two cutoffs

Use $0<h\le H<1$ with $1+H$ below all inner cutoffs. The field called `guard` stores $H$. The partition in $y$ starts strictly above every inner and outer cutoff and ends below 4. With $x\le1/2$ require $p_i(x)\le0$ outside that partition and $p_i(x)\le\theta_i(H)f_i(x)$ on it, where
$$
 \theta_i(s)=\tfrac12\big(1-(1+s)^{-k_i}\big).
$$
By the original argument, a positive contribution at a wedge with two inner sides and a missing opposite side implies $e=ab-1<H$. For clarity, $q(a)+q(b)\le1+q(a)q(b)=1+(1+e)^{-k_i}$, so the subtracted fraction is at least $\theta_i(e)$. The contributing wedge has $a,b$ inner in **all** records and $d\ge y$ beyond every outer cutoff. At this wedge one can therefore add all the records, with no terms previously used for the complete triangles or the mixed-layer tests.

Write $t=1/(1+e)$, $m=\min_i k_i$, $\Lambda=\sum_i\alpha_i>0$, and put
$$
 C_s(t,x)=\Lambda^{-1}\sum_i\alpha_i t^{k_i-m}
        \left(p_i(x)-\theta_i(s)f_i(x)\right).
$$
The pooled charge, divided by $\Lambda$, is at most $t^m C_s(t,x)$ for any $0\le s\le e$, since $f_i\ge0$. If $h<H$ require $C_h\le0$ throughout the partition and $1/(1+H)\le t\le1/(1+h)$. Consequently a positive pooled charge implies $e<h$.

## Bounds within one rectangle

Use a second partition, with endpoints from $0$ to $h$, for the values of $e$. On a rectangle $u\le e\le v$, $L\le y\le R$ check a nonnegative rational price $b$ by
$$
 (1+u)^{-m}C_u(t,1-y/2)\le b,\qquad
 \frac1{1+v}\le t\le\frac1{1+u}.
$$
This bounds the normalized charge because $t^m\le(1+u)^{-m}$ wherever the upper estimate is positive. Each checker uses Bernstein coefficients in $t$, followed by one-variable polynomial signs. The two procedures use different expansion formulas as in the [pooled proof](projected.md).

Put $z=\sqrt{1+e}$. Then
$$
 d=zy+(\sqrt{a}-\sqrt{b})^2,\qquad
 d\le y+e+(y-2)(z-1).
$$
The second estimate uses $a+b\le2+e$. On $e\in[0,1]$ one has $1+e/2-e^2/8\le z\le1+e/2$ by squaring. It follows that $d$ lies in the interval
$$
 \left[L(1+u/2-u^2/8),\
   R(1+v/2)+\max(0,2-R)v^2/8\right].
$$
Both endpoint expressions use monotonicity on the indicated positive ranges.

For an ordered pair at squared distance $d$ select a rectangle of largest price among those whose displayed intervals contain $d$. Take zero charge if none do. Every contributing center has $e<h$, even if it belongs to a different rectangle. Apply the [projected count](projected.md) with the **common** parameter $h$ and the selected interval's left endpoint $D$. This gives at most $K(D,h)$ contributing centers. It suffices to check
$$
 P(sd)\exp(-sd/2)\le -\Lambda b K(D,h)
$$
on the displayed interval for each positive price. The costs of overlapping intervals enter through a maximum. The proof of the short-edge inequalities and the passage to the density are unchanged.

[fit_bands.py](fit_bands.py) proposes the polynomials, multipliers and prices. [bands.py](bands.py) checks the angular budgets and produces the intervals for the first replay. [cross_mid.py](cross_mid.py) implements the corresponding checks separately. The search mesh and the heuristic selection of linear constraints have no role in either replay.
