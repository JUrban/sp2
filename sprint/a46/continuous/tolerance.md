# A local geometric criterion for continuous shifts

Use common-frame complete $D_7$ layers in nine dimensions at separation $\sqrt2$. For a pair of sites let $X$ be the squared planar distance. Write $S,Q,m$ for the sum, sum of squares and maximum of the seven absolute coordinate rounding errors of the shift difference. Use
$$
 h=1-(Q-2m)_+.
$$
This continuous function of the shifts modulo $\mathbb Z^7$ belongs to $[1/4,1]$ and is a lower bound on $X$. Indeed squared internal distance is at most $1+Q-2m$, and $Q\le mS$ gives $h\ge1-(S-2)_+/2$.

**Theorem.** There is an absolute $\epsilon_0>0$ with the following property. Take $0<\epsilon\le\epsilon_0$. On pairs with $X<2$ choose types from the following table.

| Type | Requirement |
|---|---|
| I | $S\le\epsilon$ |
| O | $S\le3/2+\epsilon$ and $X\ge5/4-\epsilon$, with $S\ge311/250-\epsilon$ if $X\le36/25$ |
| N | No individual requirement |

Types I and O are called selected. Impose just two triangle rules, on triples having all three squared gaps strictly below two.

1. With an I edge, the other two edges agree on whether they are selected.
2. With three N edges, the sum of the three $h$ values is at least $5/2-\epsilon$.

Then the upper number density is at most one. The choices need only exist for each finite restriction. An N pair is allowed even if its shifts are nearly equal. No absolute origin for the shifts is used.

### Sufficient conditions without graph choices

For instance on projected pairs $X<2$ use I for $S\le\epsilon$, O for $\epsilon<S\le3/2+\epsilon$ and N for larger $S$. To verify the O conditions, a sufficient test is that the nearest rounding can have even sum, or more generally that the actual squared internal distance is at most $Q+\epsilon/2$. Then $Q\le S/2\le3/4+\epsilon/2$ and the small-$S$ bound in [the exact theorem](README.md) applies with its strict margin. For the two triangle rules the following simple sufficient conditions work together.

* All N pairs have $S\ge 2-\epsilon/2$.
* $\epsilon$ is sufficiently small.

Indeed two short-shift-linked sites have rounding sums to any third site differing by at most $\epsilon$. Also on an all-N triple $\sum S\le7$, giving $\sum(S-2)_+\le 1+3\epsilon/2$. The full criterion allows intermediate $S$ whenever the two local rules hold.

These sufficient conditions include a uniform open neighborhood of any configuration satisfying the corresponding even-rounding criterion and the gap $S\notin(3/2,2)$ on all pairs, with shifts perturbed independently and with separation preserved. For clarity, if the sup norm of each perturbation is at most $\eta$, every $S$ changes by at most $14\eta$, and both $Q$ and the squared distance to $D_7$ change by $O(\eta)$ uniformly on the compact shift torus. Choose $\eta$ sufficiently small compared with a fixed admissible $\epsilon$. This includes the half-grid but also continuous families such as the thirds example in [the exact theorem](README.md). The sharp example remains [the four-class packing](../../../local/d7-four-shift-fibers.md).

## Proof strategy

Use the assignment and all constants of [the binary theorem](../hybrid/binary/README.md) with the selected edges from the table. Short means type I and $X<T=5/4$. The other selected directions with $X\le C=36/25$ are ordinary compact. The term *mixed* here means the short edge has type I and both edges to the apex have type O. Use the same critical box $X\le1.02$, $Y,c\le1.28$. A negative triple has three N edges.

We justify the signed angular inequality (3) and limiting-star conclusion of [the perturbation ledger](../../a53/binary/ledger.md). The new points are the continuous triangle estimates, the absence of globally defined labels and the local cutoff $X<2$. The final compensation argument uses [the continuous contact lemma](contact.md). All compactness arguments below pass along sequences $\epsilon\to0$, fixing the finitely many local combinatorial choices and taking limits of the positions and the shifts modulo $D_7$. This is possible in every fixed-radius disk by the minimum projected gap $1/2$. All actual assignments and decisions are made at finite stages, including for gaps tending to $\sqrt2$.

## Local estimates for selected edges

An I pair has either equal or opposite parity after rounding its small displacement. For opposite parity the lower bound is $1+2m-Q\ge1+m$ for small $\epsilon$. Equal parity gives $2-Q$. Thus compact I pairs have opposite parity. On any fixed set of points whose shifts agree modulo $\mathbb Z^7$ in the limit, use a common nearby origin and local integer representatives for these parity comparisons. This is possible by convergence and needs no global choice. Two selected neighbors at any site have mutual square at least $1/2-\epsilon$ since their mutual $S$ is at most $3+2\epsilon$. Hence compact feet are strictly active for small errors.

At an interior corner involving a short side $ps$, all three pairs are strictly below the projected cutoff. The other two edges are selected by rule 1. If both are O, the mixed estimates of the perturbation ledger apply. Their squared lengths are at least $T-\epsilon$, and at most two. The fourth-competitor argument on the boxes requiring grouping or transfer is unchanged. Indeed the circumradius there stays strictly below $R=1/\sqrt2$. A competitor selected from $p$ or $s$ is selected from both. Neither comparison can be I, since the parity at one of $p,s$ would match in the limit. So both comparisons have limiting square at least $T$. A competitor selected only from the apex cannot be linked by I there, by rule 1. All other comparisons used in the fourth-competitor proof have limiting square at least $1/2$ by the selected-neighbor bound.

If one of the two remaining edges is I, all three shifts approach a common class. The limiting triangle must have squares $1,1,2$. Indeed some two parities agree, forcing a diameter of the limiting circumcircle, and the two remaining squares are each at least one. They must both be one by Pythagoras and the radius bound. The two near-unit edges are I by the O lower bound. If their squares are $1+a,1+b$ and the third is $2-d$, then $a,b\ge0$ and $0<d\le7(a+b)^2$ by the parity estimates above. This is exactly the hypothesis of [the two single-label corner estimates](../../a53/binary/ledger.md#interior-corners-of-a-single-binary-label). The diagonal itself may be O or I.

All other charge and transfer inequalities for selected neighbors persist by the same strict estimates as in that ledger. In particular at the apex of a critical mixed triangle both ordinary directions are compact, and every transferred amount has a unique recipient. The possible discontinuity of type O versus I on a long diagonal plays no role in the single-label estimates.

## Multiplicity

Use the two kinds of support in [the continuous angular proof](proof.md). The geometric bounds on their radii, angles and projections hold by the same argument as in the perturbation ledger. At a hypothetical triple of retained sites, all three gaps are strictly below the cutoff and all three are N. Rule 2 gives the closed limit bounds $1/2\le a,b,c\le1$ and $a+b+c\ge5/2$. A first-kind companion is linked by I, so all comparisons across different members of the triple or their companions have at least the same limiting $h$ as for the original pair by continuity. The companions are distinct from the original sites by selection and from one another by rule 1. Thus the first-kind exclusions of [the certificate](certificate.py) apply.

For a second-kind support name the apex $p$, its two companions $s,t$ and the other original sites $q,r$. Neither of the latter is a companion because $p$ is selected with both companions. Comparisons from $q$ or $r$ to $s,t$ are handled as follows.

* An I comparison is impossible by rule 1 applied with $p$. If $q$ has one O comparison, its other comparison is O or has square at least two by rule 1 with $st$. Hence both limiting squares are at least $T$, and the four-site test in `apex` excludes this case. Likewise for $r$. The same test applies if either site has both comparisons of square at least two.
* Otherwise for each of $q,r$ the set of companions with which it has an N edge is nonempty. If these sets meet, use their common companion in the all-N triangle with $q,r$. The two incident limiting $h$ values sum to at least $3/2$. They are also lower bounds at the other companion since its shift differs by I. Thus the five-site test in `apex` applies.
* The remaining case, after relabeling, has $|q-s|^2,|r-t|^2\ge2$. Put the common covered point at zero. From $|q|\le R$ and $|s|\le0.715$ we get $|q|^2+|s|^2\ge1$ and $|q+s|<0.15$. Using $D\le |t|\le0.715$,
$$
 |q-t|^2=2|t|^2+|q|^2+|s|^2-2t\cdot(q+s)-|s-t|^2
 \ge 2D^2+1-2(0.715)(0.15)-1.02>0.48.
$$
The same holds for $|r-s|^2$. Both $|q|,|r|$ exceed $D$ by the distant comparisons, so upper-radius substitutions for the two bounds $0.48$ are valid. The five-point cyclic test with these bounds and $a+b\ge3/2$ is [crossover.py](crossover.py), using eight subintervals just as in `apex`. Run `venv/bin/python -B sprint/a46/continuous/crossover.py` from repository root.

This proves multiplicity at most two. In particular no extension of the hypotheses to gaps at or above the cutoff is needed.
