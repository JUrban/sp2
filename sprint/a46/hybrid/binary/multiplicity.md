# Multiplicity at most two

Use the [assignment and notation](README.md). Three retained sites covering $z$ off ties would form a negative triple since selected pairs cannot both be retained. At least one distance to $z$ exceeds $D$, as otherwise the farthest of the three would be excluded by rule 1.

## Sites retained above radius D

Write $d=|p-z|>D$. A site retained there has one of the following supports.

* A same-binary-label site $s$ with $1\le |ps|^2\le T$ and
$$
 d^2\le |s-z|^2\le T(1-\sqrt2 d)+d^2,\qquad \angle pzs\ge\pi/2.
$$
* A pair $s,t$ with the same binary label as one another, each at Hamming distance three from $p$. Here $d\le0.633$ and both $s,t$ are within $0.715$ of $z$.

In a short-side sector let $X=|ps|^2$. The angle at $p$ from $s$ toward $z$ has cosine at least $\sqrt{X/2}$ since the bisector ends at radius at most $R$. Therefore the projection of $s-p$ onto this ray is at least $X/\sqrt2\ge d$. This yields the right-angle bound. Also
$$
 |s-z|^2\le X(1-\sqrt2 d)+d^2\le T(1-\sqrt2 d)+d^2.
$$
The lower bound holds because $z\in V_p$.

Consider a sector of a critical mixed triangle. Its circumradius is at most $0.633$. Indeed the squared circumradius
$$
 L(X,Y,c)=\frac{XYc}{4XY-(X+Y-c)^2}
$$
increases in each squared side of these acute triangles. The derivative in $X$ has the sign of $X^2-(Y-c)^2$, and the other tests are symmetric. Evaluate at $(1.02,1.28,1.28)$. By convexity every point of the corner sectors has site distance at most the circumradius, since this holds at their vertices.

When $p$ is on the short edge take the short neighbor as the desired companion. Otherwise take both short-edge endpoints. In either case let $x$ be the squared distance to the companion under consideration, $y$ the square to the other vertex and $b$ the opposite squared side. Here $y\in[T,1.28]$. Let $w=(x+y-b)/(2\sqrt{xy})$, $u=\sqrt y/(2D)$. The angle from the companion to the ray through $z$ is at most $\arccos w-\arccos u$. Indeed the ray is inside the corner wedge, and the other vertex cannot be nearer to $z$ than $p$. Hence a lower bound for the projection of the companion's displacement onto the ray is
$$
 P=\sqrt x\left(wu+\sqrt{(1-w^2)(1-u^2)}\right).
$$
The routine `critical` in [multiplicity.py](multiplicity.py) checks $P>0.633$ and $x+D^2-2DP<0.715^2$ on the two parameter boxes. For $D\le d\le0.633$, $x+d^2-2dP$ decreases, so the companion is within $0.715$ and the angle at $z$ is at least a right angle. In the first case $T(1-\sqrt2 d)+d^2\ge0.715^2$ on this range. In the second the two label distances to $p$ must be three, as the corresponding squared gaps are below $1.5$.

## Angular exclusions

All sites of a negative triple lie at radius between $0.15$ and $R$ from $z$, since each has at least one incident gap of square at least $3/4$ and $\sqrt{3/4}-R>0.15$. Any one incident to a pair with $H=1/2$ has another incident gap of square at least one, so its radius exceeds $0.29$. Companions in the first case have radius at most $0.75$, since $T(1-\sqrt2 d)+d^2$ decreases on $[D,R]$ and is below $0.75^2$ at $D$.

We bound angular distances using $G$ from [the verification notes](README.md). In the angular lower bounds below we may replace actual radii by their upper endpoints. For a triple with only first-kind supports, all gap squares are at least $3/4$ except comparisons across the potential weak pair with $H=1/2$. For that pair, including its companions, the endpoint test holds since $0.75^2-0.29^2<1/2$. In the second-kind test below all radii used are between $0.15$ and $0.715$, and $0.715^2-0.15^2<1/2$. Thus after omitting a possible comparison of square $1/4$ the same test applies.

**Second-kind support.** Assume first that $p$ has this support and $q,r$ are the other two retained sites. Add both companions. Their label differs from those of $p,q,r$ since they are selected with $p$ but $q,r$ are not. Enumerate their common label of weight three after normalizing $p$ to zero. If one of $q,r$ is complementary to the companion label, omit that site from the test, leaving four points. Only one can be complementary since the labels are distinct. All comparisons then have squared lower bound at least $1/2$. Use radii $0.633$ for $p$, $0.715$ for both companions and $R$ for the remaining original sites. The routine `apex` checks the 55 resulting signatures. In every cyclic order the sum of the angular lower bounds on successive pairs exceeds $2\pi$, a contradiction.

**Two or three first-kind supports.** Add a companion for each site of radius above $D$. They are distinct, since the original sites have distinct labels. Use upper radii $R$ for the supported sites, $0.75$ for their companions, $D$ for any unsupported original site. For each adjacent original-companion pair in the cyclic order use at least $\pi/2$ as well as the gap bound. The routine `multiple` excludes every cyclic order by the same angular sum comparison. The supported sites can be put first in the labeling since all ordered signatures are enumerated.

**Exactly one first-kind support.** Let $p$ have companion $s$, and put $a=H(s,q)$, $b=H(p,r)$ and $j=H(q,r)$. If $p,s$ are adjacent in cyclic order, name the others so that the order is $p,s,q,r$. On an interval $[x,X]$ for $|p-z|^2$, put $M=T(1-\sqrt{2x})+x$. The routine `first_order` excludes that order by verifying
$$
 \pi/2+G(M,D^2,a)+G(D^2,D^2,j)+G(X,D^2,b)>2\pi.
$$
If the pair is not adjacent, one of $q,r$ lies on a smaller arc between their bearings. For $u=|p-z|^2$, $v=|s-z|^2$, the routine `split_order` checks
$$
 G(u,D^2,1/2)+G(v,D^2,1/2)>G(u,v,T).
$$
Here $G(u,v,T)$ is an upper bound since the companion gap has square at most $T$. On a box use the upper endpoints on the left and the lower on the right, with $D^2\le u\le1/2$ and $u\le v\le0.75^2$. This too is impossible, completing the proof.
