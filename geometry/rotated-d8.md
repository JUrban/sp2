# Independently oriented D8 layers in dimension nine

**Theorem.** Split space as $\mathbb R\times\mathbb R^8$ and take separation $\sqrt2$. Allow any union of layers, each a translate of an independently chosen orthogonal image of $D_8$ in a hyperplane perpendicular to the first axis. Layers need only satisfy the packing constraint, with no common internal period. The sharp upper number density is **one**, attained by a laminated packing $\Lambda_9$. This includes arbitrary mixtures with independently oriented $E_8$ layers, counting each $E_8$ as two $D_8$ layers. In fact every interval of length below one contains at most two layer occurrences with multiplicity.

The result extends [the common-lattice argument and equality classification](../local/d8-line-fibers.md). Here a pair of layers means disjoint sets of sites, even if they share the same height.

## Different orientations force a gap larger than one half

Measure internal distances in coordinates of the first layer $D_8$. Write the second as $t+UD_8$ with $U$ orthogonal. If $UD_8\ne D_8$, then
$$
 \inf_{z\in t+UD_8}\operatorname{dist}(z,D_8)^2<7/4 .
$$
To prove it call coordinate $i$ varying if some vector of $UD_8$ has noninteger coordinate $i$. A nonvarying row of $U$ lies in $D_8^*$, which consists of integer vectors and vectors with all coordinates half-integral. This follows by testing the generators $e_i\pm e_j$. Its norm is one so it is a signed coordinate vector. Consequently there are at least two varying rows. Otherwise the remaining row would be forced by orthogonality and the whole matrix would be a signed permutation preserving $D_8$.

For any $z$ let $a_i$ be the distance of its $i$th coordinate to the nearest integer. Select two varying rows, say 1 and 2, and set $m=\max_{3\le i\le8}a_i$. Round all coordinates to nearest integers, correcting parity if necessary on a coordinate attaining $m$. Therefore
$$
 \operatorname{dist}(z,D_8)^2
 \le a_1^2+a_2^2+6m^2+1-2m\le a_1^2+a_2^2+3/2.
$$
Average over translations by $UD_8$ modulo $\mathbb Z^8$, using uniform Haar measure on the closure of this subgroup. The coordinate projections are uniform on closed circle subgroups, translated by the corresponding coordinate of $t$. A varying row gives either the whole circle, with mean squared rounding error $1/12$, or a regular $k$-gon with $k\ge2$. The latter mean is at most
$$
 \frac1k\sum_{j=0}^{k-1}(-1/2+j/k)^2
 =\frac1{12}+\frac1{6k^2}\le\frac18 .
$$
Indeed consecutive representatives in $[-1/2,1/2]$ are an arithmetic progression, and the sum of squares is convex in the starting point, with equal maxima at the two extremes. All rounding error functions used here are continuous on the torus. Thus the infimum is at most the resulting mean bound.

If there are at least three varying rows, pull out three squares instead. Then $5m^2+1-2m\le5/4$, giving $5/4+3/8=13/8$. If there are precisely two varying rows, they are supported on the two coordinate axes left after the six signed coordinate rows. Neither circle projection can have order two, since twice that row would belong to $D_8^*$ with support at most two. It would be integral of squared length four, hence twice a signed coordinate vector. This contradicts variation. Thus both means are strictly below $1/8$, proving the strict bound. In particular any two layers with projected gap at most $1/2$ have identical translation lattices.

## Three layers

Suppose three occurrences span less than one, with successive gaps $a,b$. At least one neighboring pair has projected gap below $1/2$. In its common orientation take the two coset labels and the coordinates of **one arbitrary point** of the third layer as a triple in $\mathbb R^8/D_8$. For each pair the torus distance squared is at least $2-g^2$, with $g=a,b,a+b$ respectively, because both layers of the common pair contain their whole cosets. This does not require the third point's layer to have their orientation.

The [torus inequality](../local/d8-line-fibers.md) now gives
$$
 8\ge 12-2(a^2+b^2+(a+b)^2)>8 .
$$
This contradiction proves the local claim. In an interval of length $L$ there are at most $2L+O(1)$ occurrences by the two-step gap bound. Each layer has internal number density $1/2$ and a uniform $O(L^7)$ error in an eight-dimensional cube, since any rotated fundamental tile has the same diameter. As in the common-lattice argument, counting in aligned cubes and covering growing balls gives the upper density. The alternating $E_8$ construction there proves sharpness.

## Equality with a periodic set of layer heights

If the multiset of heights is periodic and equality holds, all two-step spans equal one by averaging. This includes the case of a periodic packing, because translation by a period with nonzero projection carries every slice to a slice of the same internal density. Heights are therefore $k,k+s$ for integers $k$ and fixed $0\le s<1$, after a translation.

For $s=0$ each pair has the same translation lattice by the gap result. Its two shifts differ by a half-integer hole class, so its union is an $E_8$ layer. Successive such layers must have internal distance at least one, and this condition suffices.

For $0<s<1$ apply the three-label argument to any three consecutive occurrences spanning one. A neighboring pair with gap at most $1/2$ shares its translation lattice. The two shorter differences have coordinatewise distance sums totaling at least $8-2(s^2+(1-s)^2)>6$. The remaining difference, between endpoints, has sum below two and torus distance at least one, forcing the odd integer class by the torus inequality. This holds for **every** point of the third layer. That layer is contained in the indicated coset, and equality of covolumes forces equality of the two layers' translation lattices. Propagating gives a common lattice for the whole packing. The [explicit two-offset classification](../local/d8-line-fibers.md) therefore applies.
