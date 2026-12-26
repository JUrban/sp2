# A density deficit controls full stars throughout the packing

For a packing $Y$ at separation $\sqrt2$ and a site $p$, define
$$
 b_Y(p)=\min\left(1,\inf_{U,(p_r)}\max_{r\in R}\|p_r-p-Ur\|\right),
$$
using orthogonal $U$ and distinct $p_r\in Y\setminus\{p\}$. This is a local quantity in $[0,1]$ since any list improving on one lies within radius $1+\sqrt2$. It vanishes precisely on exact full stars.

**Corollary.** In dimensions five through seven let $V_0$ denote the volume per lattice site, respectively $2,\sqrt3,\sqrt2$. Under any hypothesis below, in every ball $B$ of radius $L\ge1$,
$$
 \#(Y\cap B)+c\sum_{p\in Y\cap B} b_Y(p)
 \le \frac{\operatorname{vol}(B)}{V_0}+O(L^{n-1}). \tag{1}
$$
The sum includes **all** sites and the boundary constant is uniform over the allowed packings and ball centers.

| Hypothesis | $c$ |
|---|---:|
| [Explicit tolerances](explicit.md), either incomplete stars or defect degree | $10^{-7}$ |
| [Regular triangle](triangle.md), exact or sufficiently small positive tolerance | $10^{-7}$ |
| [Extended incomplete stars](extension.md), exact or sufficiently small positive tolerance | $10^{-26}$ |

The coefficients are conservative. In particular any sequence of growing balls approaching the optimal density has mean full-star error tending to zero. This also applies when the packing varies with the ball.

## Proof

In the first two rows use the [local volume estimate](volume.md) on $X=Y$ with $F$ empty. Outside $H$, $b_Y(p)\le e(p)$ by using the neighbors selected in the minimizing list for $e$. On $H$ use $b_Y\le1$. The disjoint clipped cells occupy at most the volume of the ball of radius $L+2$.

For the last row use the assignments and moved set $X$ of [the extended result](extension.md), §§4–5. All these estimates hold for all late terms of any sequence with tolerance tending to zero, which suffices by contradiction for some uniform positive tolerance. Use $H,F,e$ on $X$. Write $M$ for the moved images in $X$. In the following comparisons counts and sums are in $B$ up to $O(L^{n-1})$. All changes of ball radius are by fixed constants and both packings have spacing at least $1.4$. Every member of $M$ is within 45 of $H$, and each member of $F$ within 47. Thus $|M|,|F|\le10^{14}|H|$ by disjoint balls of radius $.7$. In particular the $10^7\delta |F|$ cost at $\delta=3\cdot10^{-32}$ is at most $3\cdot10^{-11}|H|$.

Each unmoved $p$ outside $H$ and farther than $3/2$ from $M$ satisfies $b_Y(p)\le e(p)$ since the entire list realizing $e(p)$ consists of unmoved sites. The remaining terms are bounded by one each. Fewer than $120000$ sites lie within three of each moved image. Since the assignment displacements are at most three,
$$
 \sum b_Y(p)\le \sum e(p)+|H|+(1+120000)|M|
 \le \sum e(p)+2\cdot10^{19}|H|+O(L^{n-1}).
$$
Hence $10^{-26}\sum b_Y$ is covered by the positive terms $5\cdot10^{-5}\sum e+5\cdot10^{-7}|H|$ of the volume estimate after accounting for $F$. Bounded displacement preserves the site count up to the boundary error. This proves (1).

## Equality for stationary packings

Suppose a translation-invariant probability law on packings satisfies one of the hypotheses almost surely and has intensity $1/V_0$. Taking expectations in (1), the expected measure $\mathbb E\sum_{p\in Y} b_Y(p)\delta_p$ is translation-invariant and locally finite, hence a constant multiple of volume. That constant must vanish by letting $L$ tend to infinity. Nonnegativity and a countable cover by balls imply that almost surely every site has an exact full star. The hypotheses guarantee nonemptiness. Orientation propagation and the covering radius then force a single lattice up to isometry almost surely. No ergodicity assumption or measurable selection of the auxiliary assignments is needed.
