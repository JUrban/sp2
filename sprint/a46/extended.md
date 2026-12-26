# A gap-dependent one-pair theorem for D7 layers in 9D

At separation $\sqrt2$ let the planar sites carry complete $D_7$ layers in independently rotated frames. Write $R=1/\sqrt2$. For sites $p,q$ with identical translation lattices, write $S(p,q)$ for the sum of absolute coordinatewise rounding errors between shifts, in their common frame. Their axes agree up to signs and permutations by the dual axis test.

**Theorem.** Suppose each triple in some open radius-$R$ disk contains at least one pair with identical translation lattices and
$$
 S(p,q)\le
 \begin{cases}
 \max(142/125,\,1+15a/16),&a<1/2,\\
 \min(19/10,\,11/4-5a/4),&a\ge1/2,
 \end{cases}
 \qquad a=|p-q|^2-1 .
$$
Then the upper number density is at most one. The [four-shift construction](../../local/d7-four-shift-fibers.md) attains it. This strictly weakens the [single-pair hypothesis](../a07/wedges.md) even in the common-frame case.

For instance take shifts $0,u,h$ where $u=(1/2,1/2,1/2,2/5,0,0,0)$ and $h$ has seven half entries. Set squared planar gaps in the order $0u,0h,uh$ to $3/2,1/4,5/4$. The squared internal gaps are $91/100,7/4,76/100$, so the layers fit. The right triangle has circumradius $\sqrt{3/8}$. The three rounding sums are $19/10,7/2,8/5$. Only the first pair qualifies, and none qualifies under the fixed $9/8$ or $3/2$ cutoffs. The configuration can be repeated at large period.

## Geometry

Select all qualifying pairs of projected length below $\sqrt2$. The retained sets $V_p$ from the [single-pair construction](../a07/wedges.md) have multiplicity at most two off boundaries. We show $|V_p|\ge1$ individually. Since the cutoff on $S$ never exceeds two, all selected lengths are at least one by the rounding estimate below.

Use the signed side splitting of [the mixed proof](../a07/mixed.md). Every circular sector or half-side ending on the circle contributes at least its angular width divided by $2\pi$. At any interior corner with selected neighbors $q,r$, put
$$
 X=1+a=|p-q|^2,\quad Y=1+b=|p-r|^2,\quad
 c=|q-r|^2,\quad \theta=\angle qpr.
$$
Here $0<\theta<\pi/2$ because the two signed widths have absolute value below $\pi/4$. It suffices to show
$$
 W(\theta)=\frac{2\sqrt{XY}-(X+Y)\cos\theta}{8\sin\theta}
 \ge\frac{\theta}{2\pi}.
$$
Summing and applying the [planar and cube count](../a01/README.md) then proves the assertion. Signed widths matter because we do not require $c\ge |X-Y|$.

## Bounds for the pair of neighbors

The three translation lattices agree since both pairs at $p$ qualify. For a selected edge let $m$ be its maximum coordinate rounding error, $Q$ the sum of squares, $D$ the squared internal distance and $w$ the distance to the odd integer coset. The two numbers $D,w^2$ equal $Q,1-2m+Q$ in some order. Since $Q\le m S$,
$$
 D\le\max(1,S/2).
$$
For any upper bound $s$ on $S$ in $[1,2)$ we have
$$
 w^2\le\min\left(\frac{s a}{2-s},\ 1-\frac{(2-s)(1-a)}s\right).
$$
Indeed when $w^2=Q$, the inequality $a\ge1-D\ge(2-s)m$ proves the first bound, and $Q\le s/2$. When $D=Q$, one has $a\ge1-s/2$ and $w^2\le1-(2-s)Q/s$ proving the second bound. The two displayed affine bounds cross at $a=1-s/2$ with value $s/2$, the first having larger slope.

Put $L=142/125$ and $T=L(2-L)/7$. For $a<T$ the cutoff is $L$, and $w^2=Q$ is forced. The bound just proved gives $w<L/\sqrt7$. Since $m\ge w/\sqrt7$,
$$
 a\ge 2w/\sqrt7-w^2,\qquad
 S\le\sqrt7 w\le 1-\sqrt{1-7a}.
$$
The larger root is excluded because it exceeds $L/\sqrt7$. Use the corresponding estimates for $b$.

Given upper bounds $u,v$ on the two odd-coset norms and $s,t$ on their rounding sums,
$$
 c\ge c_0=\max\{1/4,\ 2-(u+v)^2,\ \min(1,2-(s+t)/2)\}.
$$
Indeed the $D_7$ covering radius gives $1/4$. Subtracting odd approximations gives the second term. The last uses the circle triangle inequality for the rounding sums and $D\le\max(1,S/2)$.

## Finite angular check

Order $a\le b$. When $b\le1/16$, the same estimate $w\le 2a$ applies as in the [first analytic corner check](../a07/wedges.md). When $a,1-b\le1/16$, one has $s+t\le 1-\sqrt{9/16}+11/4-5(15/16)/4<2$, so $c\ge1$ as required for the second analytic check there. Those two derivations carry over directly.

Run `venv/bin/python sprint/a46/extended.py` with assertions and python-flint. It splits the sorted triangle according to the cuts $0,T,1/2,1$ in each variable and covers the six parts by respectively 29, 553, 922, 8224, 4882, 465 terminal boxes in lexicographic order. The first band uses its bounds as limits from below at $T$ and the middle band does the same at $1/2$. The right band always handles the actual transition point.

On a box with lower endpoints $a,b$ and upper endpoints $A,B$ the estimates for each edge use its upper endpoint for its gap argument and the largest cutoff on its band interval. The bound for $w^2$ is nondecreasing in each of $a,s$ separately. With the resulting $c_0$ put
$$
 z_* = \frac{2+A+B-c_0}{2\sqrt{(1+a)(1+b)}}.
$$
This bounds $\cos\theta$ above. The checker verifies $z_*<1$, $\pi(2+a+b)>4(1+z_*)$, and $W(\arccos z_*)>\arccos z_* /(2\pi)$ using $2\sqrt{(1+a)(1+b)}-(2+A+B)z_*$ as a lower numerator. Unresolved squares or rectangles are divided in four. Arb arithmetic encloses the functions throughout. Since $W'(\theta)\ge (X+Y)/(8(1+\cos\theta))$, these tests imply the desired inequality on the entire box, completing the proof.
