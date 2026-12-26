# A larger cutoff for shifts with a gap in their projected distances

Assume common $D_7$ translation lattice, arbitrary shifts, and the normalization of the [one-pair theorem](wedges.md). Here is a complementary sharp criterion.

1. Each triple in some open radius-$1/\sqrt2$ disk has at least one pair with $S\le3/2$.
2. Every pair with $0<S\le3/2$ has projected squared distance at least $5/4$.

Then the upper number density is at most one. For shifts in a common translate of $\tfrac12\mathbb Z^7$ the second condition is automatic, since one to three half-integral coordinates yield squared internal distance at most $3/4$. The first condition in that case asks for one edge per local triple of binary Hamming distance at most three after reduction modulo $\mathbb Z^7$. More generally the second condition is automatic if the indicated differences can be rounded to even sum, since the sum of squared errors is then at most $S/2$. The [four-class construction](../../local/d7-four-shift-fibers.md) attains one.

## The only potentially deficient corners

Use all pairs with $S\le3/2$ and projected length below $\sqrt2$ as edges. As in [the geometric argument](wedges.md), off boundaries there are at most two retained regions over a point. Call the edges integral for $S=0$ and ordinary otherwise. An integral edge has squared length at least one and shifts differing by the odd coset. Ordinary edges have squared length at least $5/4$.

We use the same area accounting with a signed convention. Traverse the boundary of each region counterclockwise, splitting a side at the orthogonal projection of its site onto the supporting line. Even if this point lies on the extension of the side, the two signed triangle areas add to the original area, and the two signed angular widths also add because each lies in $[-\pi/4,\pi/4]$. At a circle endpoint the piece is positive by orientation on the supporting line. At each interior vertex where the two sides correspond to neighbors $q,r$ of $p$, the two half-side widths sum to $\theta=\angle qpr$ by the rotation of the outward normal. This angle is in $(0,\pi/2)$ because both absolute widths are strictly below $\pi/4$. The two signed areas sum to
$$ W=\frac{2\sqrt{XY}-(X+Y)\cos\theta}{8\sin\theta},\qquad
 X=|p-q|^2,\quad Y=|p-r|^2,\quad c=|q-r|^2.$$
Indeed the signed length on the first bisector from its projected midpoint is $(\sqrt{Y}-\sqrt{X}\cos\theta)/(2\sin\theta)$, with the corresponding reversed roles on the other.

Both incident edges cannot be integral, since then $q,r$ have identical shifts and are separated by at least $\sqrt2$. Two ordinary edges have $c\ge1/2$ because $S(q,r)\le3$ and the squared internal distance is at most $\max(1,S(q,r)/2)$. In the mixed case take $pq$ integral. Then $S(q,r)=S(p,r)$ and $c\ge5/4$.

In each of the following ranges $W>\theta/(2\pi)$.

| $X$ lower bound | $Y$ lower bound | $c$ lower bound |
|---|---|---|
| $5/4$ | $5/4$ | $1/2$ |
| $1$ | $7/4$ | $5/4$ |
| $1$ | $5/4$ | $7/4$ |

To check run `venv/bin/python sprint/a07/mixed.py` from the repository root with python-flint. It verifies 1384, 70 and 55 rectangles respectively by the [angular derivative test](wedges.md). On a rectangle with lower endpoints $x,y$, upper endpoints $U,V$ and squared separation lower bound $d$, use $z_*=(U+V-d)/(2\sqrt{xy})$ as the cosine upper bound. The code checks $z_*<1$, $\pi(x+y)>4(1+z_*)$, and the target inequality at that cosine using $2\sqrt{xy}-(U+V)z_*$ as numerator lower bound. It subdivides unresolved rectangles in four.

Thus a deficient corner requires a mixed triangle with
$$1\le X<5/4,\qquad 5/4\le Y,c<7/4.$$

## Regrouping the mixed triangle

Let $o$ be the vertex of the retained region of $p$ giving this corner. It is the circumcenter of $p,q,r$ of radius $\rho<1/\sqrt2$. The triangle is acute. No fourth site in the closed circumdisk can be an edge neighbor of any of $p,q,r$.

To prove this claim, let $v$ be such a site. Every distance to the three sites is below $\sqrt2$. If $v$ is selected at $p$ or $q$ then it is selected at both, since those two have shifts differing by an integer. It cannot be integral to either, since then its shift equals one of their shifts modulo $D_7$. Thus both gaps to $p,q$ have square at least $5/4$, and that to $r$ at least $1/2$ by $S(v,r)\le3$. If $v$ is selected only at $r$, that edge must be ordinary as an integral one would imply selection at $p,q$. Thus its gap to $r$ has square at least $5/4$, and both others at least $1/2$. In either case every square is at least $1/2$, and on each of the pairs $p,r$ and $q,r$ at least one square to $v$ is at least $5/4$.

For a chord or segment of length at least $d\ge1/\sqrt2$ between two points in the closed circumdisk, half the smaller angular separation at $o$ is at least $\arcsin(d/\sqrt2)$. This follows by increasing both radii to $1/\sqrt2$ in the cosine rule. No point involved can be $o$ itself. Write $\alpha,\beta,\gamma$ for half the three successive angular gaps between the original points, corresponding respectively to $pq,pr,qr$. They are the angles opposite those edges and sum to $\pi$. In particular $\alpha\ge\pi/4$, $\beta,\gamma\ge B=\arcsin\sqrt{5/8}$.

If $v$ is in the $pq$ sector it forces $\alpha\ge\pi/3$. Thus one of $\beta,\gamma$ is at most $\pi/3$, implying $X\ge\min(Y,c)\ge5/4$. In the $pr$ sector it forces $\beta\ge\pi/6+B$ and $\alpha\le5\pi/6-2B$. Hence
$$
 \frac{Y}{X}=\frac{\sin^2\beta}{\sin^2\alpha}
 \ge\frac{36+12\sqrt5}{46-6\sqrt5}>\frac74,
$$
again impossible. The $qr$ sector is symmetric. This proves the claim.

All three sites therefore have their retained regions meeting at the corner, without extra ties, since they are pairwise selected. The six incident half-sides together account for exactly the acute triangle, of total angular width $\pi$ and area at least $1/2$. Indeed the squared sides are in $[1,2]$, where the Heron polynomial is nondecreasing in each argument, and $(1,5/4,5/4)$ gives area $1/2$. Group each such triangle once. A corner has a unique pair of incident neighbors and cannot be needed in two groups. Every ungrouped corner meets the target individually. The circle pieces and arcs meet it as well. This gives summed retained area at least the number of sites, and the [same multiplicity and density argument](wedges.md) finishes the proof.
