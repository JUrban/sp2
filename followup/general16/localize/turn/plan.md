# Reader note 4 and the finite union

Read [B. Yates, A New Year's Gift](https://doi.org/10.5281/zenodo.25825916), version 2 dated December 31, especially Section 23, downloaded from the record January 1. We need the cell construction and the form of the score. No dependence on the claims of the preprint. The 108-page proof has not been audited here.

## A grid reduction

For the grid G with density 16, let B contain all offsets of squared norm <4. Let h at x be 4320 minus the contact count. The pointwise grid result makes h nonnegative. Proposed strong periodic bound $M-256N\ge c \sum h$, M grid points in the period, N occupied.

* For finite P form its union of the neighborhoods $P+B$. Insert widely spaced periodic replicas of P into one of the 256 Barnes–Wall phases, removing just its sites in the neighborhoods (including coincidences). Sum the resulting periodic bounds over the phases. With c=0 this proves that the finite union bound $|P+B|\ge256|P|$ is equivalent to the full density problem on the grid.
* The periodic inequality with c>0 implies the corresponding finite union inequality with a factor $135/256$ on c. A center at x can have at most 121 h(x) different available additional contacts, counted across all alternative completions. A simpler proof gives 136 h(x) by labeling. For 121, count the external alternatives incident at every missing original contact. There are exactly 120 active frames there, with eight positions each. Within each frame all alternatives are simultaneously possible and the projection argument for kissing caps them by the remaining capacity of that missing contact. Summing and adding the internal alternatives gives 121 h. Equality for a single point.
* Conversely take large finite samples. The finite inequality also gives, by fractional Hall, a simultaneous allocation to each center of $256+c h$ from the capacities of its neighbors. This gives a precise averaged replacement for the failed reader window. The sign matters. An upper bound of one plus a contact deficit on a vacancy score is by itself in the wrong direction.
* Every even periodic equality example has 4320 contacts at every site by the earlier shell law. Every vacancy satisfies the pointwise window with equality too. The full density assertion remains a target.

## The continuous cell construction

For finite unit-ball centers S and $1<R<2$, take the convex function
$$
 F(z)=\sup_q \big(2q\cdot z-|q|^2+\min(R^2,\dist(q,S)^2)\big).
$$
Argue by active gradients as in Yates Section 23.1. All cells with radius below R are whole empty-sphere polytopes. At radius R take all nearest sites T, and cone their convex hull to the empty center q. Group by T and treat full-dimensional hulls at radius R explicitly, allowing exterior q. Uniqueness of maximizing q a.e. follows by differentiating convex F along coordinate lines. This replaces the negative inner product observation which fails at square radius three. The grouped volumes are beta integrals. Angular masses partition unity at each vertex and each midpoint of a bond shorter than $2\min(R,\sqrt2)$ by the lifted lower face test. Exact score identity in all dimensions for arbitrary bond weights supported in that range.

The geometric problem left in sixteen dimensions is to pay the whole-cell score by grouping around edges or larger features. A score test on every simplex individually fails by the existing [three-simplex obstruction](../../starcell/README.md). Even the unweighted contact deficit cannot work off the grid because a tiny uniform expansion removes all exact contacts.
