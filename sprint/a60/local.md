# A local hypothesis for the near-half-grid theorem

**Theorem.** In the [near-half-grid theorem](../lead/layers/tolerance.md) one may instead assume, for an absolute $e>0$, that
$$
 |p-q|\le 6/5
 \quad\Longrightarrow\quad
 \operatorname{dist}(\sigma_q-\sigma_p,\tfrac12\mathbb Z^7)\le e,
 \tag{L}
$$
where $\sigma$ is the actual shift of a full $D_7$ layer. No common origin is needed. The same finite bound $|F|\le 2|\bigcup_{p\in F}B(p,R)|$ holds, hence the upper number density is at most one. A global translate condition would follow from (L) with a tolerance proportional to graph diameter on a connected finite set. Such a loss is unnecessary.

Here and below use the notation and assignment from [the proof](../lead/layers/tolerance.md). We give the changes required to that proof, including how to avoid inconsistencies of labels around large loops. All distances on shifts use the Euclidean metric. Hypothesis (L) makes sense on classes modulo $D_7$ since $D_7\subset\tfrac12\mathbb Z^7$.

## Local labels

The projected separation is always at least $1/2$. In fact if $m\le1/2$ is the largest absolute coordinate error on rounding a shift difference to an integer, the squared distance to $D_7$ is at most $7m^2+1-2m\le7/4$, allowing one parity correction. Consequently bounded planar disks contain uniformly bounded numbers of sites.

Call a pair of distance at most $6/5$ a link. Use a second graph on pairs of distance $<\sqrt2$ whose shift difference is within $8e$ of the half-grid. This graph includes every link, and every pair of distance $<\sqrt2$ connected by a path of at most eight links. The unique nearby half-grid difference, modulo $D_7$, specifies the Hamming distance and, at distance zero in bits, the relative parity. On this graph make exactly the selected bisector cuts and final diagonal deletions of the near-half-grid proof. Ignore pairs outside the graph. Use the same inner rule up to $D$ because every pair in a radius-$D$ disk is a link. All compact directions come from links. For matching groups use relative labels on their union, requiring the six sites connected by links within the union. This last condition is automatic in the small neighborhood of the indicated six positions by the side lengths and midpoint contacts.

Here is the consistency argument used throughout. On any connected set of at most, say, 100 vertices of the second graph, take one shift as origin. Sum the chosen half-grid differences along a spanning tree and use the actual shifts minus these representatives as errors. Each error has norm at most $800e$. On every other edge in this set the representatives give the same label difference as the graph, since two half-grid vectors within $1608e<1/2$ coincide. The actual shifts can first be lifted to $\mathbb R^7$, so the vector assertion applies directly. Thus all separation inequalities, even on nonedges within such a set, hold with the resulting labels and errors. The choice of root changes the common label translation. On the pairs of equal word relative parity is unchanged. For testing the six-site error use actual differences of errors, which are independent of tree on such a set by the same uniqueness. Only sets of at most nine sites are required in each comparison below.

## Why the multiplicity proof remains local

Suppose three sites retain an off-boundary point $z$ after deletion. If they are within distance $D$ of $z$, all are linked and the original inner rule suffices. For each of the three with distance $>D$, add its support as in [the multiplicity proof](../a46/hybrid/binary/multiplicity.md), using one companion for a first-kind support or both for a second-kind support. Call the resulting set $H$. It has at most nine sites, all at radius at most $.75$ from $z$. Each supported site is linked to its companions, and the angular distance from it to each companion is at least $\pi/2$. For the second kind this follows from the same projection lower bound $>.633$ used in that proof. A companion cannot equal another retained site, because its edge to the supported site is selected and cut. All these assertions use only the individual edge or triangle.

**Claim.** $H$ is connected by links. Otherwise every point in $H$ has radius in $[.45,.75]$, since its distance to any member of a different component exceeds $1.2$. The following lower bounds on angular distances at $z$ follow from the cosine rule, taking the maximum cosine over the corners of the indicated radial rectangles.

| Pair | Smaller angle exceeds |
| --- | ---: |
| arbitrary distinct points in $H$ | $38^\circ$ |
| different components | $106^\circ$ |
| different components, one radius at most $.6$ | $125^\circ$ |

Indeed the upper cosines are respectively $7/9$, $-.28$, $-.575$. The bounds follow also from the alternating Taylor estimates for cosine through degrees ten and twelve. There are at most three components since every companion has a link to a retained site. All unsupported retained sites are linked to each other. With three components at least two retained sites are supported, so $|H|\ge5$. In cyclic order at least three gaps switch components and the sum exceeds $3(106^\circ)+2(38^\circ)>360^\circ$. With two components four switches are already impossible. Thus the two components occur as contiguous runs.

If both runs contain a supported site, each run spans at least $90^\circ$, giving a contradiction with two switches of over $106^\circ$ each. Otherwise one run consists only of unsupported sites. The switches now each exceed $125^\circ$. If there are two unsupported sites in this run, the runs span at least $38^\circ$ and $90^\circ$ respectively, again impossible. In the remaining case this run has one site and both sites in the other run are supported. That run contains at least four distinct points. This is immediate if one support is of the second kind. For two of the first kind a shared companion would give equal words on the supported sites along two links. Their distance is $<\sqrt2$ and their pair lies in the second graph, so the cuts or deletion preclude simultaneous retention. Thus the run spans over $3(38^\circ)$, impossible together with the two switches. This proves the claim.

The retained sites all have pairwise distances $<\sqrt2$. By the claim all three pairs lie in the second graph. Thus the three would be a negative triple in a consistent local labeling of $H$, excluded by the original angular proof. No information about the shifts across longer distances is needed.

## Other uses of labels

* A star comparison for feet or gaps uses the center and at most two cut neighbors. The mixed-corner grouping and transfer concern a triangle with two edges of squared length at most $C$, so these two links ensure that the third pair is in the second graph when required. For the fourth-competitor exclusion, add its cut edge to any one of these three vertices. The same proof applies with the four local labels. When the third edge of a mixed triangle is absent and grouping or transfer is unnecessary, only its lower bound on squared length is used, which follows from the two cut edges at the center.
* A negative block with both closer sites in the radius-$D$ test uses only links. Even for the larger angular eligibility test, the endpoints are linked to the center, with the third pair label determined along these two links. The eligibility test itself implies a common point of the open caps in the $D$-disk and hence a direct link between the two endpoints. For the disjointness and payment tests add the link to any compact direction or the two links to another block. All bounds hold in this common local labeling. One can equivalently label all the link neighbors of a center by using that center as origin and the direct differences, so the number of such tests at the center does not accumulate error.
* The short-corner argument and the estimate on a diagonal deletion use the two edges from a site to its two cut neighbors, or the diagonal and a cut edge. When both adjacent lengths are forced close to one they are links. Consequently their excesses enter the global short-edge sum exactly as before.
* Every critical triangle consists entirely of links. For a matched pair the same local chart is available on all six sites, so the [paired estimate](../lead/layers/pair.md) applies, and no global labels enter the payment.
* In the limiting argument for the [companion lemma](../lead/layers/companion.md), one needs only sites $P$ that can cover a small neighborhood of $Z=(0,5/8)$. In the limit $|P-C|\le R+3/8+o(1)<1.2$ for a sufficiently small neighborhood. Such sites are linked to the original apex $C$ in the approximating sequence. Their square and mixed neighbors are also linked to them. Hence, using $C$ as origin and paths of at most two links, all labels needed in this argument coexist. The exclusion of another selected site near $Z$ uses only its bisector with $C$. At seams each sector respects all the cuts from its own star, including those defining both radial endpoints. Thus the seam argument requires no missing long cuts. The complementary triangle produced by the lemma is connected to the original one by actual links for all large indices and is eligible for matching.

All strict comparisons of the near-half-grid proof therefore hold for sufficiently small absolute $e$, and the summed inequalities are unchanged with absolute constants adjusted by the local error bounds. The finite estimate passes to every finite subset since (L) is hereditary. This proves the theorem.

For an example with no common small neighborhood of the half-grid, use projected sites $((1+2t)m,n)$ for integers $m,n$ and small irrational $t>0$. Use shifts $(m+n+tm)e_1$ modulo $D_7$. The vertical unit edges have odd parity, the horizontal edges satisfy $(1+2t)^2+(1-t)^2\ge2$, and all remaining lengths are at least $\sqrt2$. Condition (L) holds with $e=t$, but the first shift coordinate modulo $1/2$ is dense.
