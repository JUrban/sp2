# Charging runs of short vertices in seven dimensions

The occupied fraction of any congruent-ball packing in dimension seven has supremum **strictly below 0.316305213356520**. This follows from an exterior-volume fraction of at least $1/2000$ at squared crop radius $R=81/50$, together with the external local cropped-volume and Fourier certificate used in [the previous bound](../../flags/direct7.md). This is a working proof subject to independent review.

Run `venv/bin/python -B sprint/a05/blocks.py` from the project root with assertions enabled and python-flint installed. The [replay](blocks.log) uses exact rationals and Arb real balls. This supersedes [the first estimate](initial.md) in this directory.

## 1. Averaging at a vertex

Use the [periodic reduction and flag geometry](../../flags/README.md), with unit balls. Four consecutive squared radii $s,b,c,q$ correspond to the three-face, two-face, edge and vertex of a flag. Their minima are $s_0=8/5,b_0=5/3,c_0=12/7,a=7/4$. Use the volume of each flag simplex as weight. The exterior fraction of a simplex means the fraction lying outside the ball of squared radius $R$ about its initial site.

Throughout the calculation express fractions in millionths. The target is $P=500$. Set $H=1.804$, $J=1.825$ and $U(z)=4-4/z$. A vertex is short for $q<H$, long otherwise. The [turn estimate](../a02/README.md) §2 applies with $n=7$, $E=64(H-a)=3.456<4$ and second weight $31/100$. Its check passes with 96 boxes, so each two-face has at most four short vertices.

For $a\le q<J$ take a certified interval $[x,y]$ containing $q$, with its interior wholly on one side of $H$. Use the [successive transfer](transfers.md) to lower bound the mean excesses $b-b_0$ and $c-c_0$ at the vertex by $B,C$. It also supplies a bound for $s-s_0$. With these means the [four-radius minorant](four.md) gives a lower bound $F$ for the mean exterior fraction, in millionths. Assign to each flag at this vertex
$$
 T=F+\alpha(C-v)+\eta(B-u),\qquad u=b-b_0,\quad v=c-c_0 .
$$
Here $\alpha,\eta$ are nonnegative and common to the interval. Thus the mean assigned value at the vertex is at most $F$. For short vertices the checker obtains the coefficients from the table in [blocks.py](blocks.py), interpolating at the interval midpoint and rounding down to integers. For $H\le q<J$ take $\alpha=3040,\eta=3440$.

For $J\le q<1.93$ the same mean estimate on eight intervals permits assigning $T=980$ uniformly. For $q\ge1.93$ the flag comparator with $(s_0,b_0,c_0,1.93)$ gives the same lower bound even individually, without assuming the vertex is simple. Thus over a period the true exterior volume in millionths is at least the sum of the assigned values weighted by flag volumes.

## 2. Conditions at each incidence

Fix a flag prefix through a two-face. The remaining weights are proportional to doubled incidence triangle areas $w$. When there is a short vertex, the face pivot is interior. At either endpoint of an edge with a short endpoint, the edge pivot is interior and the angle $\beta$ of the incidence triangle at the face pivot satisfies
$$
 w=\sqrt{(c-b)(q-c)},\qquad
 \beta=\arctan\sqrt{(q-c)/(c-b)} .
$$
This follows by orthogonality using the short endpoint, even for the opposite incidence if long. All incident triangle angles at the face pivot sum to $2\pi$, including zero for degenerate triangles.

The following functions depend only on $b$ or on $b,c$, so their values agree at both ends of a transition edge. Set
$$
 \begin{aligned}
 D&=10.61-118.2u, & K&=148-1650u,\\
 L_3&=-11.6+357v-9u-1664v^2, &
 L_4&=-19.2+580v-165u-1664v^2,\\
 \beta_0&=\arctan(\sqrt3/2),& G&=24.5 .
 \end{aligned}
$$
In a face with a short vertex $b\le U(U(H))$ and hence $D,K>0$. Write $M=w(T-P)$. For short incidences the checker proves the five inequalities
$$
 M\ge K(\beta-\pi/4),\quad
 M\ge-D,\quad M\ge L_3,\quad
 M\ge-D+G(\beta_0-\beta),\quad M\ge L_4+G(\beta_0-\beta).
$$
For long incidences it proves $T\ge P$ and, at short–long transitions, both inequalities
$$
 M\ge2D-L_3,\qquad
 M\ge3D-L_4+G(\pi-4\beta_0-\beta).
$$

## 3. Summing around the face

If every vertex is short there are at most eight incidences, so summing the first short inequality gives $\sum M\ge0$. If all are long the conclusion follows from $T\ge P$.

Otherwise take each maximal run of $j$ consecutive short vertices, together with the two adjacent long incidences. Different runs use disjoint incidences even when the intervening long vertex is unique.

* For $j\le3$, use $M\ge-D$ on the $2j-2$ short incidences internal to the run. At each transition the two endpoints together pay at least $L_3+(2D-L_3)=2D$. Thus the total is nonnegative.
* For $j=4$, use $-D+G(\beta_0-\beta)$ at the six internal incidences. At each transition use the inequalities containing $L_4$ at both ends. The terms in $D,L_4$ cancel, leaving $G(2\pi-\sum\beta)\ge0$, with angles summed over this run and its adjacent long incidences only.

All unused long incidences contribute nonnegatively. Summing over prefixes proves that the global mean assigned fraction is at least $500$ millionths. The proof uses the mean over the period and imposes no pointwise exterior improvement on individual cells.

Finally use [the earlier density conversion](../../flags/direct7.md) with $p=1/2000$ and $h=(p-0.0002805474856)/1.01$. The certified rational upper endpoint $79867066372521144387/252500000000000000000$ is strictly less than the displayed density bound.

## 4. Checking the incidence inequalities

For each interval $[x,y]$ the long test $T\ge P$ uses $c\le U(y)$ and $b\le U(U(y))$ when $y\le J$, and is automatic above $J$. The angular tests use
$$
 q\in[x,y],\qquad c_0\le c\le U(\min(y,H)),\qquad
 b=b_0+r(U(c)-b_0),\quad 0\le r\le1.
$$
This includes every short incidence and every long transition incidence in the interval because a short endpoint bounds both $c$ and $b$. For $q\ge J$ it suffices to check transitions at $q=J$ since $T=980>P$, $w$ increases, and the targets decrease weakly as $\beta$ increases.

The code bisects the $c,r$ rectangle, evaluating each residual (left side minus right side) at the four corners with Arb enclosing the whole $q$ interval. To interpolate, along either coordinate line parameterized by $[0,1]$ one needs an upper bound on the absolute second derivative divided by eight. The sum of the two such bounds controls bilinear interpolation by applying the ordinary one-dimensional remainder twice. The code only accepts a rectangle when the corner lower bound exceeds this sum. Failed attempts can trigger subdivision of the radial interval and recomputation of all assignments.

Here are the derivative bounds in `err`. First treat $b,c$ as affine along a line. Write $X=c-b$, $Y=q-c$, $f=T-P$, and
$$
 l=\tfrac12(X'/X+Y'/Y),\qquad d=\tfrac12(Y'/Y-X'/X).
$$
Then $w'=lw$, $w''=-d^2 w$,
$$
 \beta'=wd/(X+Y),\qquad
 \beta''=-\left(l+\frac{X'+Y'}{X+Y}\right)\beta',\qquad
 (wf)''=-w(d^2 f+2l(\alpha c'+\eta b')) .
$$
The second derivative of any right side in §2 is bounded in absolute value by
$$
 148|\beta''|+3300|b'\beta'|+3328(c')^2.
$$
These are direct bounds on the displayed coefficients and their derivatives. Varying $r$ at fixed $c$ gives affine $b$. Along a $c$ line with $r$ fixed one must add the chain-rule term $|b''|$ times a bound for the partial derivative of the residual in $b$. Use $b'=4r c'/c^2$, $|b''|=8r(c')^2/c^3$, with partial derivative bound
$$
 \left|w\left(\frac f{2X}+\eta\right)\right|
 +\frac{148w}{2X(X+Y)}+1650+520 .
$$
Indeed $|\beta-\pi/4|<1$, $|K_b|=1650$, and the nonangular coefficients in $b$ are bounded by $3(118.2)+165<520$. Every test uses outward ball arithmetic or exact rationals. A failed test at the subdivision limit aborts the verification.
