# Exclusion strips around maximal checkerboard bundles

Normalize center separation to $\sqrt2$. A bundle is a set of full checkerboard copies at one height. The [union theorem](../geometry/unions.md) gives maximal sizes four, eight, and sixteen for $D_{13},D_{14},D_{15}$ respectively. In the following cases a maximal bundle has internal covering radius at most $\sqrt{7/4}$.

- Four $D_{13}$ copies with common axes and half-integer relative translations.
- Eight $D_{14}$ copies with independently chosen orientations and arbitrary translations.
- Sixteen $D_{15}$ copies with common axes and arbitrary translations.

In each case other layers, with any orientations and translations, must be at height distance at least $1/2$ from the bundle. As a result, when every occupied height consists of a bundle of the indicated type, the sharp line-layer bounds on the full number density in dimensions 14, 15, and 16 are respectively **4, 8, 16**. The common-grid constructions in the union theorem attain them. The bundle restrictions do not impose a common grid or common offset across heights.

## A rounding upper bound

For the magnitude $a\in[0,1/2]$ of a rounding residual set $w(a)=7a^2/(3+8a)$. If a point has squared distance $D\ge7/4$ from $D_j$ and residual magnitudes $a_i$, then $D\le\sum_i w(a_i)$. Indeed $D\le1-2m+Q$ for $m=\max a_i$, $Q=\sum a_i^2$, hence $Q\ge3/4+2m$. As in the [layer argument](../geometry/rotated-layers.md), this gives

$$\sum_i(w(a_i)-a_i^2)=\sum_i\frac{a_i^2(1-2a_i)}{3/4+2a_i}\ge1-2m.$$

We use that $w$ is convex, $w(a)\le a/2$, and $w(1/4)=7/80$.

## The D14 and D15 cases

For $D_{14}$, the equality statement of the union theorem balances the offsets on every axis across the frames containing it. Fix any target point. Relative to that point the magnitudes of rounding residuals on each axis are equally often $a$ and $1/2-a$. Their mean $w$ cost is at most $1/8$. Thus the mean over the eight frames of their total $w$ costs is at most $14/8=7/4$. The preceding rounding bound rules out that the target belongs to none of their radius-$\sqrt{7/4}$ covering balls.

For $D_{15}$, common axes and equality in the union theorem give sixteen half-integer phase vectors with pairwise Hamming distances exactly eight after scaling by two and reducing modulo two. In fact distance at least eight is required and the sum of all distances is at most $15\lfloor16^2/4\rfloor=960$, which is exactly eight times the number of pairs. Take the sign matrix $S$ of these binary vectors. The rows have inner products 15 with themselves and $-1$ with different rows. Thus $SS^{\mathsf T}=16I-\mathbf1\mathbf1^{\mathsf T}$, $S^{\mathsf T}\mathbf1=0$ and $S^{\mathsf T}S=16I$.

For a target, the two phase choices on coordinate $i$ contribute $w(a_i)$ and $w(1/2-a_i)$. Let $p_i$ be their mean and $v_i$ their signed half difference. The costs over the sixteen copies form the vector $(\sum_i p_i)\mathbf1+Sv$. The entries of $Sv$ sum to zero and their squared sum is $16|v|^2$. If the minimum entry is $-c$, adding $c$ to every entry makes them nonnegative with sum $16c$. The squared sum of the new entries is at most $(16c)^2$, implying $c\ge|v|/\sqrt{15}\ge\sum_i|v_i|/15$. Hence some cost is at most $\sum_i(p_i-|v_i|/15)$. If $A=\max(a_i,1/2-a_i)$ and $B=1/2-A$, convexity of $w$ gives

$$14w(A)+16w(B)\le14/4.$$

Indeed the maximum over $0\le B\le1/4$ occurs at an endpoint, and the values there are $14/4$ and $30(7/80)$ respectively. This is equivalent to $p_i-|v_i|/15\le14/(8\cdot15)$. The total cost bound is $7/4$.

## The D13 case

Write the four half-integer phases as binary words by scaling by two and taking parities. For each coordinate the four bits are constant, singleton, or balanced as a multiset. The sum of pairwise distances is at least 48. Relative to the maximum contribution four of each coordinate, a constant coordinate loses four and a singleton loses one. Thus if there is a constant coordinate all remaining coordinates are balanced, and the mean cost over the four copies is at most $1/4+12/8=7/4$. If there are at most two singleton coordinates and no constant, a singleton contributes at most $3/16$ to the average and all other coordinates at most $1/8$, so again the average is at most $7/4$.

To treat the remaining patterns, let $s$ be the number of singleton coordinates, and let $b_P$ count the balanced coordinates having the split given by a partition $P$ into two pairs. The sum of the Hamming distances within the two complementary pairs of split $P$ is $s+2(13-s-b_P)$ and is at least 16. Thus $b_P\le5-s/2$. For $s=3$ this gives at most nine balanced coordinates instead of the required ten. For $s=4$ the three split counts are all three. Every pair of words has distance eight because the total distance is now 48. In particular there is one singleton of each minority word, by subtracting the balanced-coordinate contribution six from each pair's distance.

For the remaining case, round the target to a coordinatewise nearest half-integer point, and write $u_i\in[0,1/4]$ for its displacement magnitude on each coordinate. Relative to its binary word, a constituent word has $H$ far coordinates, with rounding residual magnitudes $1/2-u_i$, and the other coordinates have magnitude $u_i$. The four counts $H$ have equal parity, since every constituent pair has Hamming distance eight. Their sum is at most $2\cdot9+3\cdot4=30$. For any word with a far coordinate the squared torus distance satisfies

$$D\le H/4+\frac14\sum_{\rm near}u_i-\frac34\sum_{\rm far}u_i+2\min_{\rm far}u_i. \tag{1}$$

Here the last term corrects parity on a far coordinate, and the two linear estimates follow by squaring the residuals with $u_i\le1/4$. In applying (1), we can distribute the last term over the far coordinates according to any nonnegative weights $r_i$ summing to one. Thus in an average of (1) with word weights $\lambda$, the coefficient of $u_i$ is nonpositive if the far word weight $p_i$ on that axis satisfies

$$\sum_{\rm far}\lambda r_i\le(p_i-1/4)/2. \tag{2}$$

If some $H\le2$, its $w$ cost is at most $H/4+(13-H)7/80<7/4$. If $3\le H\le5$, use uniform parity weights over its far coordinates in (1). The coefficient there is nonpositive, leaving $D\le H/4+(13-H)/16\le7/4$.

There remain the following possibilities.

- **At least two counts six.** Choose two of them with equal weights. They have two coordinates far for both, three near for both, and eight split evenly over the two words. Distribute each word's parity weight equally across its four far split coordinates. The split contributions in the sum of (1) are nonpositive. Both-far contributions are nonpositive and both-near contributions total at most $3/8$. Thus the sum of the two squared distances is at most $3+3/8<7/2$.
- **Counts $6,8,8,8$.** Their sum is 30, so each singleton axis has three far words. Put weight $1/2$ on the low word and $1/6$ on each high word. Allocate the low word's parity weight equally across its three far singleton axes. The weighted allocations from this word are $1/6$ each. Allocate each high word weighted amounts $1/24$ to the singleton axis where the low word is near and $1/16$ each to its other two far singleton axes. The resulting total allocations on individual singleton axes are $1/8$ on the low-near axis and $7/24$ on the other axes, exactly their capacities in (2). Balanced axes have no correction and far weight at least $1/3$. The weighted mean of the counts $H$ is seven, giving the desired bound.
- **All counts seven.** Put equal weights on the four words. Each word has at most one far singleton axis where it is the only far word, because such an axis is its unique minority coordinate. Distribute parity weight equally among the other far axes of each word, at least six. A coordinate with $k\in\{2,3\}$ far words receives unweighted parity allocations totaling at most $k/6\le(k-1)/2$, which is exactly the allowance in (2) after undoing the word weights. A coordinate with only one far word receives none. Thus the average squared distance is at most $7/4$.
- **Counts $7,7,7,9$.** Again each singleton axis has three far words. Average over the three low words. For each, allocate parity weight $3/8$ to the singleton axis where the high word is near and $5/16$ each to the other two far singleton axes. This saturates the capacities in (2), giving weighted totals $3/8$ when all three low words are far and $5/24$ when two are far. Each balanced axis has at least one far low word, receives no parity allocation, and has far weight at least $1/3$. The mean squared distance is at most $7/4$.

These exhaust the count vectors with minimum at least six, since all counts share parity and their total is at most 30. They establish the covering-radius claim for the last bundle type.

## Continuous perturbations of the D13 bundle

The covering bound for the four-copy $D_{13}$ bundle persists when its four shifts are independently within coordinate sup norm $1/256$ of the four shifts of a common-axis half-integer packing bundle. The perturbed copies must themselves form a packing. Thus the exact line-layer bound four holds when all levels are such perturbed maximal bundles, even if their common internal orientations and overall offsets change freely between heights.

To prove this, a binary bundle with no constant axis and at most one singleton axis has mean $w$ cost at most $12/8+3/16=27/16$. The function $w$ is 1-Lipschitz on the rounding interval, since $w'(a)=7(6a+8a^2)/(3+8a)^2\le1$ there. Perturbing its phases changes the mean by at most $13/256$, still giving a mean less than $7/4$.

For the remaining three binary bundle types, call a pair of words tight if their Hamming distance is eight. With one constant axis and no singleton axes, or with four singleton axes, every pair is tight by summing Hamming distances. With two singleton axes and no constant axis, the eleven balanced axes have split counts $4,4,3$. For each split of count four, both complementary pairs must be tight since their Hamming distances sum to 16. The two singleton axes therefore have different minority words, and these two are the unique nontight pair, of distance ten. This follows by adding their singleton incidences to the balanced-axis distances: pairs of a split counted four have balanced distance seven and need one singleton incidence, while the two pairs of the split counted three have balanced distance eight and get either zero or two singleton incidences.

On each coordinate draw edges between tight pairs of words differing in their bit on that coordinate. The graph on a balanced axis is connected because it is $K_{2,2}$ with at most one edge removed. With four singleton axes these graphs are also connected, being stars. With two singleton axes, the graph on each singleton axis consists of the star joining its minority word to two grouped majority words, and one isolated majority word. The isolated word is the minority word of the other singleton axis. On a constant axis all perturbations are free.

Write $u_{ab,i}$ for the absolute difference of the two perturbations on coordinate $i$ and $F$ for the sum of $u_{ab,i}$ over differing-bit coordinates of tight pairs. For each tight pair, correcting parity on its farthest rounding residual costs at most $2/8$ times the sum of $u_{ab,i}$ on differing bits. Its full squared distance is at least two by hypothesis, and upper-bounding the squares on those coordinates therefore gives

$$ (3/4-2\epsilon) F\le\sum_{\rm tight\ pairs}\sum_{\rm agreeing\ bits} u_{ab,i}^2,\qquad \epsilon=1/256.$$

Let $\Delta$ be the spread of the four perturbations on the constant axis, if present. In the two-singleton case choose a grouped majority word as anchor on each singleton axis and let $\Delta$ be the sum of the two absolute isolated-word displacements from their respective anchors. In the four-singleton case set $\Delta=0$. On a coordinate, any two perturbations in a connected component of its graph differ by at most the sum of its edge displacements. Every tight pair with agreeing bits therefore differs by at most the edge sum on that axis plus its free-axis contribution to $\Delta$. Since there are six pairs and $u_{ab,i}\le2\epsilon$, the right side is at most $12\epsilon(F+\Delta)$. Rearranging gives $F\le12\epsilon\Delta/(3/4-14\epsilon)<\Delta/8$ if $\Delta>0$, and $F=0$ otherwise.

Approximate the bundle shifts by absorbing one perturbation per connected coordinate into a common coordinate offset. On a singleton axis with an isolated word, keep its displacement from the anchor as a free parameter, and on a constant axis keep all four perturbations. The resulting idealized bundle differs from the original in mean $w$ cost by at most $F$, by the same edge-path estimate and the Lipschitz bound. The idealized cost has mean at most $7/4-\Delta/8$. On a constant axis this follows from $w(a)\le a/2$ and the triangle inequality for the circular distances from any point to the two extreme offsets, whose separation equals the spread $\Delta\le2\epsilon$. On a singleton axis with free displacement $b$, its four offsets after a common shift are $0,0,b,1/2$. Distances from any point to the antipodal pair $0,1/2$ sum to $1/2$, and distances to $0,b$ sum to at most $1-|b|$, by the triangle inequality for their antipodes. The mean $w$ cost is therefore at most $3/16-|b|/8$. Balanced axes always contribute at most $1/8$. The four-singleton case is unperturbed up to a common translation because $F=0$, so the preceding binary covering proof applies directly there. In the other two cases the mean for the true bundle is at most $7/4-\Delta/8+F\le7/4$. The pointwise rounding bound gives the claimed covering radius.
