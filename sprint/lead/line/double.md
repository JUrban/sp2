# Two exceptional three-spaces

We finish the [proof for independent rotations](blocks.md) by excluding two exceptional $3+2$ splits, with arbitrary partitions. We first sharpen the parity estimate on the seven internal axes shared by all five layers. Then we round them and the stretched heights by the same cuts. Controlling the **sum** of errors over any chosen set of edges is important here, in addition to the error at each edge separately.

## Estimating the common columns

Use the preceding proof's notation on a pair. Let $j=0,1,2$ be the number of blocks where the two frames differ. Put $c=11j/9$. On the $13-3j$ shared internal axes write $Q=\sum t^2$ and let $m$ now be the maximum on **just these axes**. Correcting parity there gives
$$
 7<4D\le c+Q+4(1-m),\qquad Q>3-c+4m.
$$
Write
$$
 W_d(t)=\frac{(d+4)t^2}{d+4t},\qquad
 p_d(t)=2(1-W_d(t)-W_d(1-t))
 =\frac{4d(d+2)t(1-t)}{d(d+4)+16t(1-t)}.
$$
Put $a=5/9,\ b=16/9$ and $p=p_a$. Use $W_a$ on the eight common columns including stretched height and $W_b$ on the axes inside any block where the pair agrees. Pay $11/9$ for a differing block. This covers $4D+v^2$, by [the parity argument](README.md#projected-gaps-and-rotation-cost), since $d\le3-c$ on every charged shared axis. Each common column costs at most six and loses at least $p(t)$ for the distinguished pair. Each agreeing group inside a rotating block has at most three members. In each coordinate there a triangle has cost at most two and a two-element group at most one. These groups lose at least $p_b(t)/2$ on any distinguished internal edge by convexity, as the other two distances in a triangle sum to at most $2-t$. All losses are relative to the upper charges just stated.

Thus on each pair, writing $I$ for the seven common internal axes and $J$ for those in agreeing blocks, we have
$$
 \sum_{I}p(t)+\tfrac12\sum_J p_b(t)\le
 C:=8\cdot6+2(3\cdot3+6\cdot11/9)-80=2/3.
$$
Both $p_d$ are concave and symmetric and $p_d(t)/t^2$ decreases, directly from the formulas. For $j=2$ this gives $m>0.895$, since $C\ge Qp(m)/m^2$ and $(a+4m)p(m)/m^2$ is decreasing and exceeds $C$ at $0.895$. For $j\le1$ it gives $m>0.8$, using $\min(p,p_b/2)$ and $b+4m$ in place of $p$ and $a+4m$. In both cases the claim about decrease follows by cancellation for $p_d(t)(d+4t)/t^2=4d(d+2)(1-t)/(t(d+4-4t))$, and for $p_a$ with $b+4t$ by the extra decreasing factor $(b+4t)/(a+4t)$.

## A piecewise linear charge

Let $f$ be linear between the knots $k/10$, with knot values
$$
 (0,1,4,9,17,26,37,50,69,91,100)/100.
$$
It majorizes $t^2$. We claim
$$
 4D\le c+\sum_I f(t)+\sum_J t.
$$
The following finite arithmetic is in [double.py](double.py), using exact fractions.

For $j\le1$ let $\alpha=(1-m)/m$. We have $t-t^2\ge\alpha t^2$ on $[0,m]$. Also
$$
 f(t)-t^2\ge\alpha(t^2-\tfrac83 p(t)),\qquad 0\le t\le m.
$$
Up to $0.8$, use $\alpha\le1/4$ and check at the knots for $\alpha=1/4$ and $0$, extending by concavity between knots. For $0.8\le t\le0.9$ use $\alpha\le(1-t)/t$, and check $t-f(t)\le(8/3)(1-t)p(t)/t$ by intervals of width $1/1000$, taking the left endpoint on the left and right endpoint on the right, since both decrease. Above $0.9$ use $f(t)\ge t$. The excess over $Q$ is thus at least $\alpha(Q-8C/3)\ge4(1-m)$.

For $j=2$ we have $J=\varnothing$. It suffices to find $\alpha,\beta\ge0$ with
$$
 \alpha(a+4m)-\beta C\ge4(1-m),\qquad
 f(t)-t^2\ge\alpha t^2-\beta p(t)\quad(0\le t\le m).
$$
For $m\in[l,u]$, with $l=0.895,0.896,\ldots,0.979$ and $u=l+0.001$, set $\beta=(\alpha(a+4l)-4(1-l))/C$. Intersect the interval $[4(1-l)/(a+4l),10]$ for $\alpha$ with the second set of linear inequalities at all knots through $u$ and at $u$ itself. Concavity between knots suffices, and all intersections are nonempty. For $m\ge0.98$ take $\alpha=1-m$ and $\beta=0.7\alpha$. The first inequality holds, and for $t\le0.9$ the second follows by checking at the knots with $\alpha=1/50$ and $0$. For $t\ge0.9$ use $f(t)\ge t$. This proves the claimed charge.

## Rounding and the final contradiction

Use $f$ for every common column, including height. In one column write $q_e=f(t_e)$ and $L=6-\sum q_e$. For five phases of period two there is a cut separating two indices from three, with indicators $z_e$, such that
$$
 L\ge0,\quad q_e-z_e\le L/2,\qquad
 \sum_{e:z_e=0}q_e\le 3L/2 .
$$
For completeness the [checker](double.py) uses the [ordered circle triangulation](../../a17/line14.md#5-verification-of-the-rounding-lemma) on mesh $1/10$. Fix one phase at zero and sort the rest. On each simplex their pair differences lie between successive multiples of $1/10$, so the inequalities are affine. All 10,626 vertex masks are computed by clearing denominators of 100. In all 160,000 simplices the bitwise intersection at the five vertices contains a cut.

Summing the charges gives $\sum L\le C=2/3$ by the same budget as above, now using $t$ in each agreeing block. Write $N_e$ for the sum of the eight cut indicators on edge $e$ and $R_e$ for the positive part of $\sum q_e-N_e$ there. Thus $R_e\le1/3$ and $\sum_eR_e\le1$, using $q_e\le1$ on cut edges.

Let $d_e$ be the sum of $1-t$ on the $3(2-j_e)$ axes in agreeing blocks. From the separation requirement
$$
 8\le N_e+R_e+\tfrac{11}9j_e+3(2-j_e)-d_e
$$
we obtain
$$
 d_e\le N_e-(2+2j_e)+R_e+\tfrac29 j_e .
$$
Since $R_e+2j_e/9\le7/9$, each integer $N_e-(2+2j_e)$ is nonnegative. They sum to $48-20-2\cdot12=4$, as each exceptional split has six mixed edges.

Take the union of the two triangles on the size-three classes, one triangle from each block. This set of edges has $\sum d_e\ge6$, because in each of the three coordinates of each triangle the three circle distances sum to at most two. Over this same union $\sum j_e\le4$, because its edges from one triangle can cross the other partition at most twice. Summing the last displayed inequality now gives
$$
 6\le4+1+8/9<6,
$$
the desired contradiction. $\square$
