# Sharp bound from a single pair in each local triple

Take full parallel $D_7$ layers over the plane in nine dimensions at separation $\sqrt2$. Write $R=1/\sqrt2$. Let $S(p,q)$ be the sum of absolute coordinatewise rounding errors for the difference between the shifts at two planar sites.

**Theorem.** Suppose each triple of sites lying in an open disk of radius $R$ has **at least one** pair with $S\le9/8$. The upper number density is at most one. There is no consistency or parity requirement on the selected pairs. In particular it suffices that each pair of projected distance below $\sqrt2$ have $S\le9/8$ or $S>7/3$, since the three circular distances in any coordinate sum to at most one. The [four-shift lattice](../../local/d7-four-shift-fibers.md) attains the bound.

The theorem is complementary to [local coloring](../a01/README.md), where a larger small-error cutoff of $3/2$ can be used if the pairs are locally consistent. For example, take shifts $0,t,-t$ with $t=(1/7,\dots,1/7)+e_1$ on an isosceles triangle of squared sides $8/7,8/7,10/7$. The two incident differences at zero have $S=1$ and the remaining difference has $S=2$. The two-selected-edge pattern violates the parity rule for this choice of edges. Rounding gives precisely these squared side minima. The circumradius is below $R$.

## Geometric criterion with no shifts

Let $F$ be any finite planar set. Choose a graph of pairs of lengths in $[1,\sqrt2)$ meeting every triple contained in an open $R$-disk. For each vertex $p$ and each pair of selected neighbors $q,r$, write
$$X=|p-q|^2,\quad Y=|p-r|^2,\quad c=|q-r|^2,\quad \theta=\angle qpr.$$
Require
$$
 c\ge |X-Y|,\qquad
 W(X,Y,\theta)=\frac{2\sqrt{XY}-(X+Y)\cos\theta}{8\sin\theta}
 \ge\frac{\theta}{2\pi}\quad(0<\theta\le\pi/2).
$$
The first test applies to all angles and excludes zero angle for distinct sites. Then
$$|F|\le 2\,\operatorname{area}\left(\bigcup_{p\in F} B(p,R)\right).$$

**Proof.** Keep at $p$ the closed disk of radius $R$ intersected with half-planes of points no farther from $p$ than from each selected neighbor. Off boundaries, no point belongs to three retained sets because every relevant triple contains a selected edge.

Each retained set has area at least one individually. To see this decompose it from $p$ into circular sectors and triangles to the straight sides. Each bisector segment contains the midpoint of the corresponding edge, since $c\ge|X-Y|$ makes that midpoint at least as close to $p$ as to every other selected neighbor. Split at these midpoints. Each circular sector contributes $1/4$ per radian. A half-side ending on the circular boundary contributes $\sin(2\phi)/8\ge\phi/(2\pi)$ at angular width $\phi=\arccos\sqrt{X/2}\in[0,\pi/4]$.

At each interior corner pair the two incident half-sides together. Their angular widths sum to $\theta<\pi/2$ since both widths are strictly below $\pi/4$. The sum of their triangle areas is $W$, by placing $q-p=(\sqrt X,0)$ and $r-p=\sqrt Y(\cos\theta,\sin\theta)$ and intersecting their bisectors. This argument also applies if other redundant half-planes touch the corner. Thus all pieces together contribute at least $2\pi/(2\pi)=1$, proving the criterion.

## Controlling two selected neighbors

Select every pair of distance below $\sqrt2$ with $S\le9/8$. For one such pair let $m$ be its maximum coordinate rounding error and $Q$ the sum of squared errors. Let $D$ be its squared internal distance and $w$ the distance of its shift difference to the odd integer coset. Then $Q\le9m/8$ and
$$D=Q\quad\text{or}\quad D=1-2m+Q,$$
according as the rounded sum is even or odd. Thus $D\le1$ and $X=1+a\ge 2-D\ge1$. We claim
$$
 w\le f(a)=
 \begin{cases}
 (1-\sqrt{1-7a})/\sqrt7&0\le a<9/64,\\
 \sqrt{9a/7}&9/64\le a\le1.
 \end{cases}
$$
In the odd case $w^2=Q\le9a/7$ follows from $a\ge2m-Q\ge7m/8$. In the even case $a\ge1-Q\ge7/16$ and $w^2=1-2m+Q\le1-7(1-a)/9\le9a/7$. For $a<9/64$ only the odd case occurs, with $2w/\sqrt7-w^2\le a$. The larger root is excluded since $w\le\sqrt{9a/7}<9/(8\sqrt7)$ while that root exceeds $9/(8\sqrt7)$. This proves the claim. In particular $f$ is nondecreasing. If $a\le1/8$ then $S\le\sqrt7 w\le1-\sqrt{1/8}<7/8$.

For a second selected neighbor write $Y=1+b$ with $a\le b$. By subtracting the two odd approximations, and separately by using $S(q,r)\le S(p,q)+S(p,r)$ and the rounding bound $D\le\max(1,S/2)$,
$$
 c\ge\max\left(2-(f(a)+f(b))^2,\
 \begin{cases}1 & a\le1/8,\\ 7/8 & a>1/8.\end{cases}\right).
$$
In particular $c\ge b-a$. It remains to check $W\ge\theta/(2\pi)$.

## Angular check

Put $z=\cos\theta$ and $F=W-\theta/(2\pi)$. On $0<\theta\le\pi/2$,
$$
 \frac{\partial W}{\partial\theta}=\frac{X+Y-2\sqrt{XY}z}{8(1-z^2)}
 \ge \frac{X+Y}{8(1+z)}.
$$
Hence if $\pi(X+Y)\ge4(1+z_*)$ for an upper bound $z_*$ on $z$, it suffices to check $F$ at $\arccos z_*$.

* For $0\le a\le b\le1/16$, put $T=a+b$. Here $f(a)\le2a$ and likewise for $b$. Thus $z\le(T+4T^2)/2\le3T/4$. Using $\sqrt{XY}\ge\sqrt{1+T}\ge1+T/2-T^2/8$, $\sin\theta\le1$ and $\theta\le\pi/2-z$ gives
$$8F\ge T-T^2/4-(2+T-4/\pi)z\ge0.$$
* For $a,t=1-b$ both in $[0,1/16]$, use $c\ge1$, so $z_*=(2+a-t)/(2\sqrt{XY})<3/4$ and the derivative test passes. Put $D_*=4+4a-(a+t)^2$. At $z_*$ the angle equals $\arctan(\sqrt{D_*}/(2+a-t))$. By $\sqrt{D_*}\le2+a$ and the tangent bound for arctangent at one,
$$
 W=\frac{2+3a+t-(a+t)^2}{8\sqrt{D_*}}
 \ge\frac18+\frac{2a+t-(a+t)^2}{8(2+a)},\qquad
 \frac{\theta}{2\pi}\le\frac18+\frac{t}{4\pi(2+a-t)}.
$$
The first lower bound dominates the last upper bound since $(a+t)^2\le(a+t)/8$.
* For all remaining pairs run `venv/bin/python sprint/a07/check.py` from the repository root with python-flint. It covers $0\le a\le b\le1$ by dyadic squares, skipping the two analytic cases. A box with upper endpoints $A,B$ gives the lower bound $c_0$ above with $A,B$ replacing $a,b$. Thus
$$z\le z_*=\frac{2+A+B-c_0}{2\sqrt{(1+A)(1+B)}}.$$
Indeed the displayed quotient with fixed $c_0$ is nondecreasing in both arguments throughout the box since $c_0\ge|a-b|$ holds throughout. The checker verifies the derivative test and the angular inequality at $z_*$ with Arb enclosures, using lower endpoints for $\sqrt{XY}$ and upper endpoints for $X+Y$ in the numerator of $W$. Unresolved squares are split in four. The replay visits 1083 terminal squares including the analytic cases.

This proves the geometric criterion's hypotheses. Applying it in large squares and using covolume two of each layer gives the stated density bound by the [cube count](../a01/README.md).

For an independent arithmetic replay run `venv/bin/python sprint/a07/independent.py`. This replaces the Arb test by rational bounds, rounding square roots down with integer square root at scale $10^9$ and adding $10^{-9}$ for upper bounds. It rounds $z_*$ upward at the same scale before the derivative and wedge tests. For the target angle at that enlarged cosine $z$ it uses
$$
 \frac{\arccos z}{2\pi}\le \frac14-\frac{1}{2(3.14160)}
 \sum_{k=0}^{9}\frac{\binom{2k}k z^{2k+1}}{4^k(2k+1)}.
$$
This follows from the first ten positive terms of the arcsine series and $\pi<3.14160$. The derivative test uses $\pi>3.14159$. This replay also verifies 1083 terminal squares.
