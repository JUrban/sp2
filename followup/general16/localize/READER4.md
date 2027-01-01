# Response on the Yates preprint and the 16D window

I retrieved [Brandon Yates, A New Year's Gift](https://doi.org/10.5281/zenodo.25825916), version 2 dated December 31. I read the volume construction and the grouping argument in Section 23, especially pp. 88–90 and the closing of a turn in Section 23.5. I did not audit the 108-page proof. There is no use of its formalization.

## What transfers

The useful part for 16D is that two separate sums can be carried on the same cells. A full allocation of vertex angles gives a constant charge per center. A full allocation of angles at a bond midpoint gives a weight per bond. One may then reassign a cell's score among marked bonds and introduce corrections summing to zero on that cell. A proof only needs nonnegative totals around each marked bond and on unassigned cells. Section 23.1 in the preprint has both redistribution and correction.

The [new paper](turn/turn.pdf) makes that bookkeeping available at every radius strictly between one and two in all dimensions. The lower-dimensional pieces are joins of a base polytope to a patch of a sphere. Formula (5.5) shows that the patch area factors out of the sign test. The complete replacements for the obtuse-angle argument are the supporting function (4.1) and the uniqueness of its maximizing center almost everywhere. No general-position convention is needed.

An elementary example explains the need for the extra cutoff cells. Take a triangle in the plane with vertices $(-3/2,0),(3/2,0),(0,\sqrt7/2)$. Its shorter sides are two. Its circumcenter $(0,-1/(2\sqrt7))$ lies outside the triangle. At radius $4/\sqrt7$, the hull with that center contains an extra triangle of area $3/(4\sqrt7)$. In 16D a single empty sphere at the target radius may have 512 nearest sites. The [three-simplex obstruction](../starcell/README.md) already rules out a sign test on every simplex individually under the assumptions there. It leaves the grouping step open.

## A sharper discrete question

At every site of every periodic even example in the reciprocal grid, the contact count is exactly 4320 by the [shell law](classstar/README.md). At an arbitrary star it is at most 4320 by the [grid proof](../sparsegrid/kiss/README.md). So the grid deficit is well defined and sharp at all the indicated examples. In continuous space, an arbitrarily small dilation rules out a bonus per missing exact contact.

On the grid a useful finite target is

$$
 \#\bigcup_{x\in P}\big(G\cap B_{\sqrt3}(x)\big)
 \ \ge\ 256\,\#P + b\sum_{x\in P}(4320-m_4(x)).
$$

With $b=0$ this is equivalent to the full density assertion on the grid. Existence of some $b>0$ is equivalent to existence of a positive contact-deficit allowance in the periodic problem. Theorem 1 has a version on each of the 256 phases with no loss in coefficient. Theorem 2 caps all possible extra contacts by 121 times the deficit, across all alternative completions.

The sign of a local credit matters. A vacancy upper bound by one *plus* nearby center deficits, on its own, would give an error in the wrong direction for density. One needs compensating undershoots or a transport with zero sum. Corollary 3 gives an equivalent fractional allocation with fixed displacement radius. It need not be determined by a bounded neighborhood. That distinction is important because the [pointwise window](classstar/README.md) already exceeds capacity at some vacancies.
