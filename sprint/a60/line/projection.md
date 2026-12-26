# Projected rounding for two arbitrary cubic frames

Let $L,L'$ be two orthogonally positioned cubic integer grids in dimension $r$ through zero, with **no shared coordinate line**. Set
$$
 H=\overline{L+L'},\qquad q=\operatorname{rank}(L\cap L'),\qquad d=r-q.
$$
Write $c$ for four times the squared covering radius of $H$, i.e. $4\sup_x\operatorname{dist}(x,H)^2$. The following bounds hold in every dimension.
$$
 c\le q/2. \tag{1}
$$
In either frame count the number $f$ of its axes whose unit vector has only rational entries in the other frame. If $d>0$, then
$$
 c\le \frac f2 +\frac13\left(r-f-\frac{d^2}{r-f}\right). \tag{2}
$$
In particular if every coordinate of one frame has infinite translation image modulo one on the other grid, the bound is $(r-d^2/r)/3$. This improves on averaging the individual coordinates by also projecting the rounded errors onto the continuous complement.

## Proof

Work in the frame of $L=\mathbb Z^r$. Let $V$ be the largest subspace contained in $H$ and $P$ its orthogonal projection. As in [the three-space argument](../../lead/line/three.md#reducing-to-a-short-list), $H\cap V^\perp$ is a full lattice in $V^\perp$ with dual $L\cap L'$, so $\dim V=d$. The compact group $H/L$ is a finite union of translates of the image of $V$. Indeed the projection of $L$ into $V^\perp$ spans that space and lies in the lattice $H\cap V^\perp$, hence has finite index there. Consequently $Pe_i=0$ exactly on the $f$ rational axes.

Fix $x$ and take $h$ uniform on $H/L$. Write $z_i$ for the representative of $x_i+h_i$ in $[-1/2,1/2)$ and $z=(z_i)_i$. Since $z-Pz\in x+H$,
$$
 \operatorname{dist}(x,H)^2\le\mathbb E\|z\|^2-\mathbb E\|Pz\|^2.
$$
Each rational axis has a finite translation image of order $n\ge2$, since a trivial image would make a coordinate unit vector integral in the other frame. Its mean square is at most $1/12+1/(6n^2)\le1/8$, by convexity between antipodes with the maximum computed at one antipodal point. Every other coordinate is uniform and contributes $1/12$.

Partition the nonzero projected vectors $Pe_i$ into parallel classes. For two vectors from different classes the two coordinate projections of $V$ together fill the plane, so the two residues are jointly uniform on the two-torus. Thus the corresponding errors have product expectation zero. For one class $S$ of size $s$ write $Pe_i=b_i u$, $u$ a unit vector, and put $B=\sum_{i\in S} b_i^2\le1$ since $b_i=u_i$. We claim
$$
 \mathbb E\left(\sum_{i\in S} b_i z_i\right)^2\ge \frac B{12s}. \tag{3}
$$
Average also over translations $h\mapsto h+tu$ for $0\le t\le T$. For fixed $h$ the sum inside the square is piecewise affine with slope $B$ and at most $s+T\sum|b_i|$ jumps. Over an interval of length $l$ a function of slope $B$ has square integral at least $B^2l^3/12$. Summing over the intervals by convexity and dividing by $T$ gives a lower bound
$$
 \frac{B^2 T^2}{12(1+s+T\sum|b_i|)^2}.
$$
By invariance this bounds the expectation in (3) for every $T$. Letting $T\to\infty$ and using $(\sum|b_i|)^2\le sB$ proves (3). No independence among the parallel coordinates is needed.

Now sum over the classes. The mean projected square is the sum of the left sides in (3), since cross-class products have mean zero. We get
$$
 c\le f/2+\frac13\sum_S(s-B/s).
$$
Use $\sum B=\operatorname{tr}P=d$ and $\sum s=r-f$. By Cauchy, $(\sum B)^2\le(\sum B/s)(\sum Bs)\le(\sum B/s)(r-f)$, giving (2). Also
$$
 (s-B/s)/3\le(s-B)/2
$$
because $s\ge(3-2/s)B$ for each positive integer $s$ and $B\le1$. This gives (1), including $d=0$ when all classes are absent.

## A weaker 14D hypothesis

In [the rank theorem](rank.md) one may replace the rank restriction on each pair of residual dimension $r\ge4$ by
$$
 c\le(r-4/r)/3 . \tag{4}
$$
This criterion is for nonrationally related pairs. Require also that all rationally related pairs have $r\le3$. It suffices in (4) to use the cost of the actual shift instead of the covering cost. By (1) and (2), either of these two easy conditions suffices for a pair of dimension $r\ge4$.

* The residual intersection rank is at most $\lfloor 2(r-1)/3\rfloor$.
* Every residual axis of one frame has some irrational coordinate in the other frame.

Indeed a nonrational change has $d\ge2$. If there were $r-1$ independent common integer vectors then the vector of their maximal minors with alternating signs would be a common integer vector perpendicular to them. This follows by the determinant formula for its pairings and orthogonality, allowing an overall sign. Full rank forces rationality. The second condition thus gives (4) by (2). The first gives the stronger $(r-1)/3$ by (1).

For the proof use the same incidence notation $k,h,\ell$ and rational classes as in [rank.md](rank.md). At residual dimension $r\ge10$ the same convexity argument as in [residual.md](residual.md#pair-charge) excludes the pair, so $c\le3$ for all surviving pairs. At $k\ge4$ each pair across rational classes now saves at least $4/(3k)$ from the nominal charge $r/3$, using the previous two- and three-dimensional estimates when $r\le3$. The single rational class argument is unchanged. For multiple classes there are at least four cross pairs and at most four exceptional pairs. Thus the nominal bound $5k+(h-\ell)/3$ becomes
$$
 5k+(h-\ell)/3 + 8/9-16/(3k).
$$

For $k=4$ the same saving $4/9$ as in the rank proof applies. Exclude $h=k$ by the same replacement and $h=k-1,\ell=0$ by the common-line argument. At $k=5$ this leaves $h-\ell\le3$, giving an upper bound below $6k-4$. At $k\ge6$ use $h-\ell\le k-1$. The upper bound is again below $6k-4$ since $2k-11-8/3+16/k>0$ for all integers $k\ge6$. This proves the claimed extension. The [height bound](height.md) continues to hold under the same span convention. The strict margins in the new cases exceed $.1$, compared with a possible $20\eta$ total charge error.
