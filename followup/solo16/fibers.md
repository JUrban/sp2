# Barnes–Wall optimality with holes in the layers

Work at minimum distance $\sqrt2$, and write $E=E_8$ in its covolume-one normalization. We use Viazovska's [sharp 8D theorem](https://arxiv.org/abs/1603.04246). Compare [Salmon, Theorem 16](https://arxiv.org/abs/2607.25254) for parallel translated full layers, the [rotated-layer argument](../../sprint/a17/layers.md) and its [9/10 threshold](../../sprint/a47/vacancies.md).

**Theorem.** Split 16-space orthogonally into two 8-spaces. Above each occupied point in the first factor, the centers in the second factor form a subset of some isometric copy of $E$. Each copy may have its own orientation, shift and pattern of deletions. Suppose that in each layer the lower limiting fraction of template sites retained in expanding centered internal cubes exceeds $6/7$. Then the packing has upper density at most
\[
 \frac{\pi^8}{8!\,16}.
\]
Barnes–Wall attains the bound. There is no uniform margin requirement across layers. No compatibility of the *completed* templates is assumed.

If all pairs of layers have the same translation lattice or have translation lattices whose duals intersect only at zero, it suffices to retain more than $1-\pi^4/240=0.594128\ldots$ in each layer. The second alternative holds for almost every relative orientation. For a common translation lattice alone more than half suffices.

The conclusion concerns this restricted class. In particular it says nothing about a decomposition with one site per fiber.

## An overlap score

Fix an ordered pair of layers and identify their templates with $X=E$ and $Y=b+L$, where $L$ is an orthogonal image of $E$. Write $X',Y'$ for their retained subsets. Translating the cubes a bounded amount has no effect on the limiting fractions. Let $e_X,e_Y$ be the upper limiting fractions deleted. Call the pair separated if **every** retained cross distance in the internal coordinates exceeds 1. We show that separation is impossible under the stated assumptions.

Put $f(u)=(1-|u|^2)_+$ and $g(y)=\sum_{x\in X} f(y-x)$. For any set of points of mutual separation at least $\sqrt2$, the sum of $f$ about any point is at most 1. Indeed, for the $k>0$ contributing displacement vectors $z_i$,
\[
 k\sum |z_i|^2 \ge \sum_{i<j}|z_i-z_j|^2\ge k(k-1).
\]
In a separated pair, terms charged from $Y'$ must land on missing $X$ sites. Hence, writing $Q$ for the expanding cube,
\[
 \limsup \frac{1}{|Q|}\sum_{y\in Y'\cap Q}g(y)\le e_X. \tag{1}
\]
All such estimates may enlarge a cube by a bounded strip, of negligible relative size since each template has bounded fundamental domain and covolume one.

If $L^*\cap X^*=\{0\}$, the average of $g$ on the full $Y$ equals its torus average. To see this, average any nonconstant $X$-periodic Fourier character along $Y$ and translate by a vector of $L$ on which the character is nontrivial. The boundary error vanishes. Approximate the continuous $g$ uniformly by trigonometric polynomials. Thus $e_X+e_Y\ge\int_{\mathbb R^8} f=\pi^4/120$ by (1) and $g\le1$. Almost every rotation satisfies the dual condition since there are countably many nonzero vector pairs. If $L=X$, match by translating by a shortest shift of length at most one. Separation forces $e_X+e_Y\ge1$.

## Where the score can be small

The lattice $X$ has even squared norms and covering radius 1. One proof of the covering bound uses $X=D_8\cup((1/2)^8+D_8)$. Round to the integers and let $a_i$ be the absolute residuals, $m=\max a_i$. If $\sum a_i\le2$, correcting parity if needed gives squared distance at most $1-2m+\sum a_i^2\le1$. Otherwise apply this argument after the half shift. The point $(1,0,\ldots,0)$ witnesses equality.

For every $y$, choose $h$ such that $y$ belongs to the convex hull of the nearest $X$ sites to $h$. Indeed maximize $\operatorname{dist}(h,X)^2-|h-y|^2$ over $h$. This is a locally finite minimum of affine functions, tending to $-\infty$ at infinity. If $y$ were outside the convex hull at a maximizer, a separating direction would strictly increase all the active functions. Distinct nearest sites have squared distance 2 or 4.

* If all mutual squared distances are 2, the vertices form a regular simplex with at most nine vertices. With barycentric coordinates $p_i$ for $y$, set $t=\sum p_i^2$. The squared distance to vertex $i$ is $1+t-2p_i$. This also works for a single vertex.
* In the presence of squared distance 4, the covering bound forces an antipodal pair about $h$, so $2h\in X$. All nearest sites come in antipodal pairs $h\pm v_i$ with orthonormal $v_i$ by evenness. Write $u=y-h$ and $p_i=|\langle v_i,u\rangle|$. Then $\sum p_i\le1$, $t=\sum p_i^2=|u|^2$, and the nearer site in each pair has squared distance $1+t-2p_i$.

In both cases let $s_i=(2p_i-t)_+$ and $S=\sum s_i\le g(y)$. If $n$ is the number of coordinates, then
\[
 4t\le nt^2+2tS+S^2,\qquad
 2t\le t+\tfrac12(t+S)S. \tag{2}
\]
The first follows from $2p_i\le t+s_i$. For the second, multiply this last inequality by $p_i$ and sum, using $p_i\le(t+S)/2$.

For $g(y)<1/2$, the second inequality forces $t<1/6$. In the simplex case summing $2p_i\le t+s_i$ gives $2\le9t+S$, forcing $t>1/6$, a contradiction.

In the antipodal case $n\le8$ and $8t^2-3t+1/4\le0$ on $[1/8,1/6]$, contradicting (2) if $t\ge1/8$. Thus every point with $g(y)<1/2$ admits the antipodal description above with
\[
 h\in\tfrac12 X,\qquad r=|y-h|<1/\sqrt8,\qquad
 g(y)\ge r\big(\sqrt{4-7r^2}-r\big). \tag{3}
\]
In particular $g(y)<2/5$ implies $r<1/4$ and $g(y)\ge(8/5)r$. For $1/4\le r\le1/\sqrt8$ the right side of (3) is at least $2/5$ by squaring, and for $r\le1/4$ the factor in parentheses exceeds $8/5$.

## A displacement or a common offset

First suppose $2L\not\subseteq X$. There is some $v\in L$ with $\operatorname{dist}(2v,X)\ge1/2$. Here is an elementary proof. Suppose all nonzero classes of $2L$ modulo $X$ have shortest lengths below $1/2$. No such length can be at most $1/4$, since one can take the first positive multiple reaching $1/2$, whose unreduced length is at most $3/4$ and whose distance to every nonzero lattice vector is at least $\sqrt2-3/4>1/2$. No length in $[1/4,(\sqrt2-1/2)/2]$ works either, by doubling. Thus a nonzero shortest representative $w$ has length $s>(\sqrt2-1/2)/2$. There is a nonzero $\alpha\in X$ with $|2w-\alpha|<1/2$. Necessarily $|\alpha|^2=2$. Hence $\langle w,\alpha\rangle>s^2+7/16$ and
\[
 |3w-\alpha|^2<3s^2-5/8<1/8 .
\]
This forces $3w\in X$. But $w=2v-x$ with $x\in X$, so $3|w|^2$ is an even integer by evenness of $L,X$ and integrality of $\langle 6v,x\rangle$. This contradicts $0<3s^2<3/4$.

For such a $v$, (3) gives
\[
 \min(g(y),2/5)+\min(g(y+v),2/5)\ge2/5.
\]
Indeed, if both scores are smaller, their two distances to half-lattice points sum to at least $1/4$. Average over $Y$, discard missing $Y$ sites and apply (1). This yields $e_X+(2/5)e_Y\ge1/5$, impossible when both are below $1/7$.

Now let $2L\subseteq X$. Among retained points $y$, those of score at least $1/2$ have upper density at most $2e_X$. All others have a **common** offset $u=y-h$ by (3), since differences of offsets belong to $\tfrac12 X$ and have length strictly less than $1/\sqrt2$. For $u=0$, all the antipodal neighbors of each such $y$ are at distance one and hence missing. There are exactly 16 of them. The axes span the ambient space, since otherwise a small perpendicular displacement of $h$ would put it at distance greater than one from the whole lattice, contrary to covering. Each $x$ is incident to at most 16 such $y$ by the orthogonal or antipodal alternative, so this class has upper density at most $e_X$.

For $r=|u|>0$ send from each of these $y$ to the nearer endpoint $x$ of each axis the weight $\langle v_i,u\rangle^2/r^2$ whenever $2|\langle v_i,u\rangle|>r^2$. Only missing sites receive it. Omitted axes lose at most $8r^2/4<1/4$ in total, so each sender dispatches at least $3/4$. At any fixed receiver $x$, the unit vectors $x-h$ are pairwise orthogonal or antipodal since the $h$ differ by vectors of $L$. An antipodal pair cannot both contribute since $\langle x-h,u\rangle>0$. By Bessel's inequality the incoming sum is at most 1. Thus the low-score class has upper density at most $4e_X/3$. It follows that $1-e_Y\le(2+4/3)e_X$, also impossible.

## Back to 16 dimensions

If the distance of two base positions were $d<1$, their retained internal sets would have cross distances at least $\sqrt{2-d^2}>1$. The argument above excludes this. Therefore the base has minimum distance at least one, so its upper number density is at most 16 by the 8D theorem. Each template has number density one with a uniform boundary error from its bounded fundamental domain. Counting in expanding product cubes gives upper number density at most 16 in dimension 16. The same holds for balls by covering them with large cubes and then letting the cube side tend to infinity. For clarity, the base bound is uniform over cube positions, since a finite base patch in a cube of side $a$ repeats with period $a+1$. Multiplication by the volume of a radius-$1/\sqrt2$ ball gives the claim. The [full Barnes–Wall layers](../../sprint/a17/layers.md) give equality.
