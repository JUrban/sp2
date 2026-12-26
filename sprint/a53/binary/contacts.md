# Extra contacts forced at a limiting mixed triangle

Use the [binary labels and projected distances](../../a46/hybrid/binary/README.md).
A tile in this note is a unit square whose four vertices have one binary
label, or an isosceles triangle of squared sides $1,5/4,5/4$ with the
base endpoints of one binary label and the apex at Hamming distance
three from it.

**Local lemma.** Let
$$
 p=(-1/2,0),\quad s=(1/2,0),\quad t=(0,1),\quad O=(0,3/8)
$$
give a mixed tile and its circumcenter. Suppose a second tile contains
$O$ and has no vertex among $p,s,t$. Then that tile is the mixed
triangle with vertices
$$
 q=(0,0),\qquad r_{\pm}=(\pm1/2,1).
$$
The apex $q$ is complementary to $p,s$ and both base vertices are
complementary to $t$. This provides four projected distances $1/2$
and three projected distances one between the rows.

Translate labels by XOR so that $p,s$ have label 0 and $t$ has
weight three. Every point of the second tile lies within $1/\sqrt2$
of some vertex. This follows by the square diagonal split or from
the circumcenter identity
$\sum \lambda_i|z-v_i|^2=R^2-|z-o|^2$
at a convex combination $z=\sum \lambda_i v_i$ of vertices on the
circle $(o,R)$. Choose such a vertex $q=(x,y)$ for $O$ and put
$W=x^2+y^2$. Write $A=H(q,p)=H(q,s)$, $B=H(q,t)$. We have
$A+B\ge5/4$ since the sum of distances in Hamming space to the
two labels is at most eleven, with the case of identical labels
also satisfying the inequality. The distance comparisons imply
$$
 |x|\le W+1/4-A,\qquad
 (W-23/64)\,4/3\le y\le(W+1-B)/2,\qquad
 W\le 47/40-3B/5 .
$$

Suppose $q$ is not complementary to $p$, so $A\ge1/2$. Apply the
following lower bounds $a,b$ for $A,B$.

| Case | $a$ | $b$ | Range of $W$ |
|---|---:|---:|---|
| $B=1/4$ | $1$ | $1/4$ | $[3/4,41/40]$ |
| $B=1/2$ | $3/4$ | $1/2$ | $[1/2,7/8]$ |
| $B\ge3/4$ | $1/2$ | $3/4$ | $[1/4,29/40]$ |

Throughout each range $|y|\le(W+1-b)/2$ by the lower and upper
bounds above. Consequently
$$
 W\le (W+1/4-a)^2+(W+1-b)^2/4.
$$
This fails strictly at both endpoints of each interval and hence
everywhere by convexity after subtracting $W$. Therefore $q$ is
complementary to $p$, so $A=1/4$, $B=1$. Then $|x|\le W$,
$y\le W/2$ and $W\le23/40$. Positive $y$ is impossible since
it would imply $W\le5W^2/4$. Thus $y\le0$, $W\le23/64$ and
$|y|\le1/\sqrt2-3/8<1/3$. It follows that
$$
 W\le W^2+y^2,\qquad W\le (64/41)y^2\le (64/123)|y|.
$$

Some vertex $r=(X,Y)$ of the second tile has $|r-t|^2<3/4$.
If $t$ is inside, use the covering radius observation. Otherwise the
segment $Ot$ meets a boundary edge. If both endpoints were at squared
distance at least $3/4$ from $t$, every point of the edge would have
squared distance at least $3/4-(5/4)/4=7/16$ by the squared-distance
formula for a convex combination of two points. This exceeds
$|O-t|^2=25/64$.

Consequently $r$ cannot have the label of $q$. It differs from $q$
in three positions and has weight four. Its Hamming distance from
$t$ is odd and exceeds five, so $r$ is complementary to $t$.
In particular $|q-r|^2=5/4$ by the tile shape. Set $Z=X^2+Y^2$.
The comparisons at $p,s,t$ give
$$
 |X|\le Z-3/4,\qquad
 (Z+1/4)/2<Y\le (Z+3/4)/2.
$$
It follows that $Z\ge5/4$. Indeed $Z\ge3/4$ and
$$
 0\le (Z-3/4)^2+(Z+3/4)^2/4-Z
   =\tfrac54(Z-5/4)(Z-9/20).
$$
Hence $Y>3/4$ and $|X|\le |x|+\sqrt{5/4}<3/2$. Therefore
$$
 5/4=|q-r|^2\ge Z-2W+(3/2)|y|
 \ge 5/4+(3/2-128/123)|y|.
$$
This forces $y=W=0$ and $Z=5/4$. The preceding inequalities for $X,Y$
are then sharp, giving $r=(\pm1/2,1)$.

It remains to determine the third vertex of the second tile. By
reflection take $r=(1/2,1)$. Write $w=(h,k)$ for the third vertex.
Since $O$ is in the convex hull of $q,r,w$ and is not on $qr$,
we must have $h\le0$.
If $w$ has the label of $q$, then $|w|^2=1$ and
$|w-r|^2=5/4$, so $h/2+k=1/2$. The only solution with $h\le0$
is $(-3/5,4/5)$, whose squared distance $2/5$ to $t$ is below one.
Otherwise $|w|^2=5/4$ and $|w-r|^2=1$, giving $h/2+k=3/4$.
The only solution with $h\le0$ is $(-1/2,1)$ as claimed.

## Use in a zero-slack patch

If every sector at the relevant sites is a square half-sector or
a limiting critical corner, and every open set has full double
coverage almost everywhere, a second tile as above exists.
At a short side shared by two equal binary labels the selected
half-plane competitors are the same except for the two sites.
Thus both cells have exactly the same bisector segment there.
At a square half-sector ending at radius $1/\sqrt2$ the matching
half-sector is another square one, since a critical corner ends at
radius $5/8$. The paired halves at each vertex therefore complete
the square with all four corners present. Alternatively, with
$p=(0,0)$ and the two perpendicular unit neighbors $(1,0),(0,1)$,
the equal-label cell at $(1,0)$ must have a square corner at
$(1/2,1/2)$ and hence a neighbor at $(1,1)$. Each mixed sector
already lies in its critical triangle.

Take points tending to $O$ with full double coverage off the tile's
bisectors. At most one covering site is among $p,s,t$, since they
are pairwise selected. Any other covering site belongs to a sector
in an elementary tile containing the point. Passing to a subsequence
fixes that tile by local finiteness. It contains $O$ in its closure.
It cannot share a vertex with the first tile since its covering site
$q$ lies within $1/\sqrt2$ of $O$ and the first part of the proof
forces the complementary label of $p$. This label differs in seven
or four positions from each first-tile label. All vertices of the
other tile are at Hamming distance at most three from $q$.
The argument needs full coverage in this neighborhood in addition
to equality of the angular charges.
