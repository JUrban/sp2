# Remove the even unimodular extension

December 31, 23:52 UTC. Target the conclusions of [mixedrank](../mixedrank.pdf) for *all* even $K$ with two-primary discriminant group on at most two generators. Assume some squared distance has denominator divisible by four and mass at least 15.999. The earlier theorem on [twice odd denominators](../../../mixed/twice/finish/README.md) suffices otherwise.

## Initial reduction

Use Sections 2–3 of mixedrank, enlarging K via singular order-two elements as before. $g=\sqrt{|G|}$ need not be integral. In the equal-exponent case nothing changes. In the unequal-exponent case $m>n$, address $m=2,n=1$ separately. Both first parities must occur since otherwise all differences have two-primary self-product order at most two. The order-two element of the first factor has $\kappa=0$ on it since its half norm is half-integral. Testing across the first parities still forces $c_i\ge1$ throughout. This gives exactly the same exceptional fiber analysis.

Any totally singular subgroup extends to one of maximum size. Indeed for any other totally singular subgroup $A$, $J+(A\cap J^\perp)$ has size $|A||J\cap A^\perp|/|J\cap A|$. Choose $H$ a singular subgroup of maximum size and a heaviest row among all their translates. Write $L$ for the resulting even lattice, $V=g/|H|$ for its covolume, $\Delta=V^2$ its Gram determinant. Translate a site to zero on the row. Its mass $F>12.76$ by the large row proof. Also $F<15.6$ by the anchor theorem. When $\Delta$ is even the split plane exception is impossible since its maximal totally singular subgroups have square-root order, and the same is true on its primary component alone. Thus $F\ge12.999$ at any even determinant. If $\Delta$ is a power of four, $L$ has an even unimodular extension by the earlier [extension argument](../../../odd/layers/outside.pdf), so K has one as well.

## Count an entire conflict set

For a fixed label i on the row of positive weight $v_i$, take all exterior sites incompatible with i. For any two of them $y,y'$ and all $x,x'$ in i,
$$
            (x-x')\cdot(y-y')\in2\mathbb Z .
$$
Let $U$ be the full span in $K/2K$ of differences from label i, $d$ the dimension of its image in the nonsingular quotient of dimension fourteen, and $r$ the rank of the product on U. In the finite group $K^*/2K$ with perfect pairing $x\cdot y/2$, the whole set is in a translate of $U^\perp$. Its normalized half-frequency table has norm at most
$$
      2^{-r/2},\qquad r\ge 2d-14.
$$
Indeed the radical has size $|U|/2^r$ and the index is $|U|$. This does not require the quadratic restrictions to extend from differences to the span.

Since $v_i\le2^{d-6-c_i}$, the norm times $v_i$ is at most $2^{1-c_i}$. The first frequency estimate on the conflict set has relative norm at most $\max v_j$ over conflicting j, hence after multiplication by $v_i$ at most $4\cdot 2^{-c_i}$. With the usual entrywise bound by the first real part plus twice the sine cost this gives
$$
 v_i\cdot\text{(mass of the whole conflict set)}\le8\cdot2^{-c_i}.
$$
Within any row at most $1/8$ of its ambient labels can have zero rank by the split plane exception. Hence any set of exterior sites each incompatible with mass at least $A>0$ on the row has total mass at most $4.5/(VA)$ after summation. Without rank zero one can use 3 in place of 4.5.

## Count the compatible layers

If an exterior y has any compatible layer, let k be the order of its character on L. Shift by a compatible $x_0\in L$ so $Q(y-x_0)\in\mathbb Z$. Then $k(y-x_0)\in L^*\cap K^*$ has even squared norm, hence belongs to L by maximality. Thus $k\ge2$ equals the order of $y+L$ in $K^*/L$. The kernel $C_y$ has index k. Adjunction of $y-x_0$ to $C_y$ gives an even lattice of the same volume V, since $k(y-x_0)\in C_y$. In particular the total exterior mass on the new row is at most the incompatible mass on the old one.

When $k=2,4$ count by cyclic subgroups of order $k$ in $K^*/L$. For a generator $y+L$ the ambient coset splits in k choices of compatible layer. Each has $|H|/k$ ambient labels, and its incompatible part on the row has $(k-1)|H|/k$ labels. At four combine the two generators, pairing a choice of compatible layer with the same compatible layer on the negative coset. The chosen sites on both sides lie in the same new row since $2x_0-y$ is its negative representative relative to $x_0$. With $h=1,2$ generators respectively, incompatible mass $A$ and combined exterior mass b, this gives
$$
            b\le A,\qquad bA\le h(k-1)/(k^2 V^2).
$$
Indeed conflicts have nonzero primary quadratic value, as $ky\in L$ and this order is a power of two. Use the good product from mixedrank. Keep the square-root bound on one choice. The remaining $k-1$ choices each have $A\ge F/2$. There are at most three cyclic subgroups at two and six at four.

For larger orders use the [rounded occupancy lemma](../../../odd/integer/integer.pdf), bounding the compatible mass by $256/(Vk\lceil16/(Vk)\rceil)$. In the range $\Delta=20,21,24,25$ this is at most $256/(5V)$ for $k=3$ or $k\ge5$. At $\Delta=68$ to 100 use $256/(3V)$ for all $k\ge3$. At $\Delta\ge257$ use $128/V$ for all orders. Empty layers are harmless. Count the remaining exterior mass by the full conflict set bound.

## Determinants

By root counts as in [oddall](../../../oddall/odd.pdf) the above ranges and the powers of four should exhaust all determinants when $F>12.76$, and $F\ge12.999$ at even determinant. Apply a first round using $F\ge12.76$ and only the lower V and upper $F\le\min(15.6,256/(V\lceil16/V\rceil))$ in each range. In the first range we get $F>14$ then $F>14.38$ versus the upper 14.311. The second range gives $F>15.58$ versus upper 15.523. The last gives $F>15.93$ against 15.6. Need exact arithmetic and review.
## A real form with only fourteen characters

Suppose there are fourteen real vectors $u_i$ with even integral Gram matrix of odd determinant, and $u_i\cdot(x-y)$ integral for all sites. There is no condition on the remaining two real coordinates. For rational full difference lattice $M$ the $u_i$ are in $M^*$, and can be extended to a full even K in $M^*$ by adjoining two sufficiently divisible vectors. Its Gram rank is at least fourteen modulo two.

For the complementary sign and mass above 15.999 first apply [the endpoint reduction](../../../endpoint.pdf). Its real packing lies in finitely many offsets of a rational lattice $\Lambda$. Some one offset has positive upper density, so its differences span, making each $u_i$ rational in $\Lambda$. Put a site at zero. In Section 3 of that paper one can make $\Lambda$ sufficiently divisible so that all pairings with $u_i$ are integral and choose all offsets $f_j$ from actual sites. The periodic approximation preserves the fourteen characters exactly. Indeed $r u_i\in\Lambda$ for some integer r. With even m and perturbations $|v_b|\le C\delta/m$ one has $mr\,u_i\cdot v_b/2$ integral since all moved offsets have integral half product with $m\Lambda$. Take $\delta$ small enough to force zero. Then the rational periodic theorem applies to each approximant.

A gap conclusion is possible even for an isolated nonintegral pair. Use tolerance tending to zero and block size tending to infinity. All surviving approximants have integral squared distances. If two distinct rational groups of offsets survive in the block, take a fixed survivor in another group for each nonempty part. The mixed character of that part is within $O(\delta)$ of a translate of the four residues modulo one at every survivor since its squared distances have moved by at most $O(\delta)$. The uniform equidistribution in the endpoint proof rules this out for a part of appreciable size, by taking the blocks sufficiently large after choosing $\delta$. Thus each sufficiently large block has just one group. Within the group no distances moved, and each coset pair has constant squared distance modulo four. Take a subsequence with exactly the same nonempty parts. The original sites on all those parts therefore have integral squared distances and upper uniform mass exceeding 15.9 by averaging balls in the blocks. Now [large](../../../anchor/large.pdf) forces all original squared distances integral. This is a grid-free statement in the complementary sign with two real degrees of freedom left over.
