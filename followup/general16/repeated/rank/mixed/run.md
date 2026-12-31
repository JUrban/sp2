# A single test of arbitrary order on the checkerboard

Let $Z$ be two-separated on $L=D_{16}^+$. Let $y$ be any point outside $\frac12 L$ with $\sin(\pi|z-y|^2/2)$ of one common weak sign for $z\in Z$. Then $256\overline\rho(Z)\le40/3$. Thus the checkerboard estimate of the [two-generator paper](../plane.pdf) holds for **all** orders greater than two, including infinite order. No translation or integrality assumption on the test.

Use [the notation and counting proof](../checkerboard.md). Write $K$ for the order modulo $L$ and $k$ for the order modulo $D_{16}^*$, so $K=k$ or $2k$ at finite order. For $K=4,8$ the earlier [one-point paper](../../anchor/phase/onepoint.pdf) suffices. For infinite order use the indicated proof, in which endpoints have density zero. It remains to handle $k=3$ and all $k\ge5$. Suppose $h_0+h_1>5/3$. Write $h=\min h_j>2/3$, $H=\max h_j\le1$. Then $u_0+u_1<1/3$. We give the opposite bound.

If no axis is extreme, meaning all $0<b<1$, the previous argument suffices. Otherwise $ky$ has integer coordinates after interchanging layers by translating both sets by the all-half vector if needed. This is automatic for even $k$, since on an extreme axis $2y_i$ is integral and $ky\in D_{16}^*$. Put $r$ equal to the fraction of nonextreme axes.

## Orders from five upwards

On each nonextreme axis, in units of $1/16$, the total contribution to the two unpaired counts is at least
$$
                        \tfrac12 h+cH \ \ge\ 1/3+c,
$$
where $c=1/(k+1)$ for odd $k$, $c=1/4$ at six, and $c=\min(1/6,2/(k+2))$ for other even $k$. Indeed the larger of $b,1-b$ gives at least $1/2$ by the run length, unless both are $1/2$, when both give $1/3$. For the smaller one use that it is at least $1/k$ or $2/k$ respectively. At six the pair is $1/3,2/3$. Finally $H>5/3-h$ gives the last bound.

Write $n=16(1-r)>0$ for the extreme count. On each extreme axis the layer with $b=1$ contributes every occupied point except possibly endpoints. At odd $k$ only one layer pays, so by the endpoint count the total is at least $\max(0,(1-r)2/3-1/k)$. Combined with $r(1/3+c)$, this is at least $(1-3/(2k))(1/3+c)\ge1/3$ for $k\ge5$.

At even $k$, suppose there are $s$ axes of one extreme type, $n-s$ of the other, with $s\ge n/2$. The endpoint part of *each* $h_j$ is at most $16/(sk)$ by the injection of the positive steps along the $s$ axes. Thus the extreme part is nonnegative and at least
$$
  (sh+(n-s)H)/16-n/(sk).
$$
This is concave in $s$, so it is at least the minimum of the two end values. The extreme contribution is therefore at least
$$
 \min\left(\max(0,(1-r)2/3-1/k),\;\max(0,(1-r)5/6-2/k)\right).
$$
Including the nonextreme axes gives at least $(1-12/(5k))(1/3+c)\ge1/3$ for every even $k\ge6$. For the last check substitute six and eight, then use $c=2/(k+2)$.

## The remaining order three on the sublattice

On the integer layer each nonextreme axis has $b=2/3$, on the half layer $b=1/3$. Only the half layer has axes with $b=1$. Thus
$$
 h_0\le \frac{1}{1+r/2},\qquad h_1\le\frac{1}{1+r/4},
 \qquad h_1\le\frac{4/3}{2-3r/4}.
$$
Indeed $h_j+u_j\le1$ and the endpoint loss on the half layer is at most $1/3$. The sum of the first and the smaller of the last two bounds is convex on either side of the switch $r=8/13$. Checking $0,8/13,1$ gives at most $5/3$. This completes the proof.
