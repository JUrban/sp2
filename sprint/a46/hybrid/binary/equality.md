# Equality and local stability for half-grid D7 layers

Use the [finite planar model](README.md) with its seven-bit words and parity bits. Write $\bar a$ for the bitwise complement of a word. The following two classes of labeled patterns are specified up to Euclidean motions of the plane.

**Double square grids.** Superpose two unit square grids of the same orientation, each with a constant word and checkerboard parity. The two words have Hamming distance six or seven. At distance six the translation between the grids must be $(1/2,1/2)$ modulo the unit grid. At distance seven its distance to the unit grid must be at least $1/2$.

**Parallel rows.** Place sites at all $(j/2,n)$ for $j,n\in\mathbb Z$. On each row $n$ the word at the integer positions is $a_n$ and at the remaining positions is $\bar a_n$. Require
$$
 d_{\mathrm H}(a_n,a_{n+1})\in\{0,4\}.
$$
Along each of the two unit-spaced subrows alternate the parity bits. Between adjacent rows having the same words at integer positions the parity bits must alternate vertically too. There is no further parity constraint.

Each class attains number density one for the full layers. In the first class this follows from the indicated cross-grid separations and checkerboard within each grid. Within a row of the second class successive half-steps join complementary words. Across a change of row word, the vertically aligned pairs have Hamming distance four and square at least one. Pairs offset by a half-step have Hamming distance three and square at least $5/4$. The other comparisons follow immediately from the parity conditions or projected square at least two.

**Classification.** Every periodic packing in the half-grid theorem attaining number density one has one of these two forms. In the rows case take periodic data for a periodic packing. More generally let squares of side $L\to\infty$ contain $2L^2+o(L^2)$ sites, possibly from different labeled configurations. For any fixed distance $M$ and tolerance $\delta>0$, outside a set of area $o(L^2)$ each radius-$M$ patch in the square agrees within $\delta$ with one of the two classes, which may depend on the patch. Agreement means that sites from either pattern in the disk have equal-label matches in the other within planar distance $\delta$, allowing matches just outside the disk.

## Passing to tight limits

Restrict each configuration to the sites of the square and calculate the assigned regions as in the area proof. Let $m$ count the assigned regions covering a point. On the square enlarged by $R$ on each side place atoms $\beta e_p/2$ at the sites with [the slack convention](slack.md), together with the density $2-m$. This nonnegative measure has total mass bounded by
$$
 2(L+2R)^2-\#\{\text{sites of the square}\}=o(L^2).
$$
If the local assertion failed on a positive proportion along a subsequence, for each positive integer $k$ choose a failing center more than $k$ from the boundary and with mass below $1/k$ in its radius-$k$ disk. This is possible on taking a sufficiently large square of the subsequence, since the integral of the disk masses over all centers is bounded by $\pi k^2$ times the total mass.

Translate these centers to zero. Pass to a local limit, extracting positions and labels diagonally. Minimum separation $1/2$ bounds the number in any bounded disk uniformly. One can enumerate in order of distance from zero, pad finite lists at infinity, extract in the one-point compactification, and keep only finite positions. The pairwise label inequalities are closed. Every surviving site has slack tending to zero. By [the individual-star lemma](slack.md) the assigned regions converge locally in area to polygons composed of the stated square and mixed sectors. Another diagonal extraction suffices since only finitely many sites can affect a bounded disk. The limiting polygons cover twice almost everywhere by the vanishing mass condition. Every unit short or $\sqrt{5/4}$ ordinary edge used in a polygon is also a compact direction at its other endpoint, since both squares are strictly below $C$ and selection depends only on the discrete labels. Likewise any selected neighbor strictly below $\sqrt C$ in the limit must occur in the compact list there.

We classify these entire limiting patterns below. The convergence then contradicts failure at the translated centers, proving the local assertion. A periodic labeled configuration at planar density two gives such a limit itself by taking larger and larger squares. Indeed the assignment and slack are local and periodic in the interior, so the mass estimate forces zero slack at every site and double coverage almost everywhere. A periodic full-layer packing has a periodic labeled projection. Its periods project to a spanning subgroup discrete by separation, and multiplying the periods by four kills the shift increments modulo $D_7$ since those increments are half-integral.

## Completion of the sectors

Use $S,O$ as in [the cyclic words](slack.md). Mixed sectors match at all three vertices of a mixed triangle by the group rule. Square sectors complete to actual unit squares. Indeed, if $p$ has a square sector between unit neighbors $s,t$, the sector at $s$ on that side of $sp$ cannot be mixed. Otherwise its apex would be a selected ordinary neighbor of $p$ at distance $\sqrt{5/4}$ strictly between the two given directions. Thus the sector at $s$ is square, with fourth vertex $s+t-p$. The words at all four vertices agree. Repeating the argument shows the other sectors match as well. This argument also applies if there are additional sites outside these sectors, since it only uses edges of square below $C$.

For a mixed triangle the [complementary contact lemma](../../../a53/binary/contacts.md) supplies a site at the midpoint of its short edge, with complementary word. To check applicability, approach the circumcenter through points of double coverage. At most one covering polygon comes from the triangle's own three sites by their selected comparisons. A second covering sector lies in a completed square or mixed triangle. Pass to a subsequence fixing this second tile. The covering site is within $R$ of the circumcenter and is distinct from the original three, so the first part of the contact lemma forces its word to be complementary to that on the short edge. All vertices of the second tile have Hamming distance at most three from this site and so none can be among the first three. This gives the disjoint-vertex hypothesis of the lemma.

Call a unit edge mixed when it is the short side of at least one mixed triangle. Two distinct mixed unit edges at the same site must be opposite. Their midpoints carry the same complementary word, so are at least one apart. Since each midpoint is at distance $1/2$ from the common site, equality and collinearity are forced. This eliminates the cyclic word $SOSOOO$ at once, as its two mixed unit edges are separated on one side by $2\arctan 2<\pi$.

## Without mixed edges

All stars consist of four square sectors. Following compact edges yields a complete unit square grid with one word and checkerboard parity, since matching sides propagate the perpendicular directions. The polygons in this component cover the plane once, so exactly two components occur. Their grid orientations agree by the [reduced unit vector argument](../../../a07/equality.md). Namely in coordinates of the first grid reduce a unit vector of the other modulo $\mathbb Z^2$. If the orientations differ the reduced vector is nonzero and of length strictly less than $1/\sqrt2$, as a unit vector cannot have two half-integral coordinates. It and its quarter turn generate a lattice of covering radius below $1/2$ in the difference group, contradicting minimum separation. Finally the grid displacement has reduced length at most $1/\sqrt2$, forcing the two possible word distances and translations in the first class.

## Propagation when a mixed edge occurs

Take one mixed unit edge horizontal. In each remaining word $SSSS,SSSOO,SOOSOO$, a mixed unit edge has an opposite mixed unit edge. Indeed the only mixed edges in $SSSOO$ are the extreme short directions in the run of three, and in $SOOSOO$ the angle separating the two short directions is $2(\pi/2-u)+2u=\pi$ with $u=\arctan(1/2)$. In each case the continuation has the same kind of sector on each given side of the line. The matching of sectors at both endpoints propagates a full horizontal unit-spaced row with one word. Along this row each side has uniform type, square or mixed.

The midpoint sites of all these edges form the second horizontal row of the complementary word on the same line, displaced horizontally by $1/2$. Consecutive sites in it give unit short edges, hence compact directions. More generally, whenever a horizontal unit-spaced row has constant word, the two opposite horizontal directions at each of its sites imply a uniform type on each side along the row. This follows by the same inspection, including $SSSS$ where both sides are square.

Each of the two rows forces another unit-spaced row at height one above it, and likewise below.

* In the square case the forced positions are directly above the original positions, with unchanged word and opposite parity.
* In the mixed case the forced positions are directly above the midpoints. Each new site sees the two downward ordinary directions as an $OO$ corner. In $SSSOO$ and $SOOSOO$ every such pair is flanked by short directions at angles $\pi/2-u$ to the nearest member of the pair. They are the two horizontal directions, so the new row has a single word, at Hamming distance three from the old word.

The two rows on a given line cannot force unlike types on the same side. The two sets of forced positions would then coincide. In the square continuation the word would be the original one, at Hamming distance seven from the starting word of the mixed continuation, contradicting the required distance three. Thus the next line also consists of two unit-spaced rows offset by a half-step. Their words must again be complementary by the gaps $1/2$. Iterating in both vertical directions gives all the sites of the parallel-rows pattern. At a mixed transition the two words at integer positions differ in four positions because taking a complement changes distance three to four.

No additional site is possible. Any position is within $1/2$ vertically of a line with these rows. Two consecutive half-step points there bracket its horizontal coordinate, so both squared distances are at most $1/2$. This would require its word to be at Hamming distance at least six from each of two complementary words. Their two distances sum to seven, a contradiction. This completes the classification.
