# A half-grid bound away from short integral neighbors

Use the [hybrid rule](README.md) with all qualifying edges in [the gap-dependent selection](../../a46/extended.md). Suppose all shifts lie in the same translate of $\tfrac12\mathbb Z^7$ and the translation lattice is common. Call a pair integral if the shift difference belongs to $\mathbb Z^7$.

**Lemma.** At any projected site $p$ with every other integral neighbor at distance at least $59/50$, even the hybrid region restricted to the disk of radius $D=59/100$ has area greater than $1.003$. No restriction on the other sites' integral neighbors is needed.

## Conflict overlaps

Write $k$ for the Hamming distance between doubled shifts modulo two. For $k>0$ the squared internal distance is exactly $k/4$ since any half-integral coordinate lets one correct parity. The minimum projected square is $h=2-k/4$. For another site with type $g$, the Hamming distance between these two sites is at most $\min(k+l,14-k-l)$ with $l=8-4g$. Put
$$
 c(h,g)=\max(5/2-h-g,h+g-2).
$$
Their projected separation squared is at least $c(h,g)$ if their own difference is nonintegral, and at least one for an integral difference, the latter possible only when $h=g$. Thus set $c_0(h,g)=c(h,g)$ for $h\ne g$, and $\min(1,c(h,g))$ otherwise as a lower bound for all pairs.

Only neighbors at radii $x<2D$ can be nearer than $p$ in this disk. They have $h\in\{1/4,1/2,3/4,1,5/4\}$. Every such neighbor is unselected at $p$ since the cutoff for $S=k/2$ stays below $3/2$ for $x<2D$. Two of them can be in conflict, meaning unselected with each other at a point where both beat $p$, only if their mutual Hamming distance is at least three, hence $c(h,g)\le5/4$. Indeed at that point their distance is below $2D$. For any conflicting pair one of $h,g,c(h,g)$ is at least one. This follows by checking the five possible types. No conflict can cause loss inside radius $1/2$.

On a test circle about $p$ of radius $d\in[1/2,D]$ a neighbor at distance $x<2d$ has a shadow of half-width $f(x)=\arccos(x/(2d))$ in which it beats $p$. For a conflicting pair with distances $x,y$ and squared separation bound $c=c(h,g)$, the sum of half-widths minus the angular separation is at most
$$
 \delta(x,y)= f(x)+f(y)-\arccos\frac{x^2+y^2-c}{2xy}.
$$
Ignore pairs with $\max(h,g,c)\ge 4d^2$. For the others the cosine argument lies strictly between $-1$ and one on the rectangle $[\sqrt h,2d]\times[\sqrt g,2d]$, by direct substitution of the five types.

The maximum of $\delta$ is attained with at least one variable at its lower endpoint. Indeed the sign of its partial derivative in $x$ is the sign of
$$
 (1-\sqrt c/d)x^2-y^2+c,
$$
by comparing the cosine of the angle at the first neighbor to $x/(2d)$. For $c=1/4$ the two types must be $1,5/4$, so this is strictly negative. For $c\ge1/2$ it is also negative at $x=2d$ since $2d-\sqrt c<1/2\le y$. An interior maximum would require both partial derivatives zero. Subtracting the two equations then gives $x=y$ and $x^2=d\sqrt c$. At this point increasing $x$ and decreasing $y$ by the same small amount makes the first partial strictly positive and the second strictly negative since $2-\sqrt c/d>0$. This excludes a maximum. When $y=\sqrt g$ the maximizing first variable is $\sqrt h$ unless $c>g$ and $\sqrt{d(c-g)/(\sqrt c-d)}$ is larger, in which case take this latter value. Interchange the types to check the other boundary.

## Charging the overlaps

Write $A$ for the types through one, $B$ for type $5/4$. Let $M_{AA},M_{AB},M_{BB}$ be the maxima of zero and the preceding overlap estimates over each indicated type pairing. Take
$$
 w=M_{AA}/2,\qquad v=\max(M_{AB}-w,M_{BB}/2).
$$
At each end of an $A$ shadow charge angular width $w$ and at each end of a $B$ shadow charge $v$, limited to that shadow. This covers every conflict overlap. In fact orient the shorter interval between the two bearings from left to right. The right end of the left shadow and the left end of the right shadow are at most the sum of their charges apart whenever the shadows intersect. Restricting the two end pieces to the actual shadows leaves their common intersection covered, even under containment. The half-widths are below $\pi/2$.

With $s=d^2$ divide $[1/4,D^2]$ into 256 equal parts and use the charges at the upper endpoint throughout each part. Every pairwise overlap requirement is nondecreasing with the test radius, so that one simultaneous choice suffices per part. The [directed arithmetic check](empty.py) gives
$$
 \frac{\int w\,ds}{D^2-1/\pi}<0.239,\qquad
 \frac{\int v\,ds}{D^2-1/\pi}<0.147 .
$$
Here and below the integrands use the step values. Assign angular radii $0.249$ to type $A$ and $0.170$ to type $B$. These arcs centered at the bearings are disjoint by $c_0(h,g)$. The same script checks the corresponding cosine inequalities at the four corners of each rectangle of radii, sufficient by separate convexity of $x^2+y^2-2xy\cos\theta$. Hence the sum of angular radii is at most $\pi$. Since area equals angular width times $ds/2$, the retained area is at least
$$
 \pi D^2-0.961\pi(D^2-1/\pi)>1.003.
$$
Run `venv/bin/python sprint/a07/hybrid/empty.py` from the repository root with python-flint.
