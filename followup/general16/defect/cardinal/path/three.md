# Some negative entries have no path of length three

29 December, 15:41 UTC. Follow-up to the [first allocation test](README.md). A conflict is a cross edge of length **strictly below two**. Distances within a copy of the lattice are not cross edges.

There are orientations of two copies $X,Y$ of Barnes–Wall, a unit vector $e$ and distinguished sites $0\in X,\ de\in Y$ for which **no path of three conflicts joins these sites**, simultaneously at every
$$
                     4/\sqrt3 \le d\le \sqrt6.
$$
Only the translation of $Y$ varies with $d$. In the half-open interval excluding $\sqrt6$ the [signed interpolation matrix](../cardinal.pdf) has a strictly negative entry at this pair. Thus even a correction using unrestricted steps within the two lattices cannot rely solely on paths of length three in the conflict graph.

## Proof

Use the model $L=H\cup(H+\mathbf1/2)$ from [the finite grid paper, Sections 1 and 2](../../../sparsegrid/torus.pdf). Here $H$ consists of integer vectors on the sixteen positions indexed by $\mathbb F_2^4$ whose odd positions have even cardinality and sum to zero in the index set. We use that $L$ is even with minimum length two. Fix an odd class $h+L$ of the reciprocal lattice modulo $L$ with $|h|^2=3$. The count of 512 vectors of square three in this class follows directly by choosing one of two complementary affine hyperplanes for the half entries, an odd set of minus signs on those eight positions and a sign at the forced outside position. Every vector of this class has odd squared norm at least three, and $2h\in L$.

Let $X=L$ and $e$ be the first coordinate vector. Rotate a copy $L'$ of $L$ so $h$ goes to $\sqrt3 e$, leaving the transverse rotation free. Take $Y=de-L'$. A three-edge path would give $s\in L$ and $t\in L'$ with
$$
 |s-de|<2,\qquad |de-t|<2,\qquad |s+t-de|<2 .
$$
We now constrain the two step projections $a=s\cdot e$ and $b=t\cdot e$.

* Write $s=2e+w$. The first inequality gives $|w|<2+(d-2)\le\sqrt6$, so $w$ is zero or a contact. For a contact, $w\cdot e>0$, thus $a\ge 5/2$. Exactly 1024 contacts have $a=5/2$ after this translation. They are the vectors of half signs with first sign positive and the two binary checks. Indeed the four-bit sum and parity checks have joint rank five even on the remaining fifteen positions. All other nonzero possibilities have $a\ge3$.
* Write $m=|t|^2$ and $k=\sqrt3 b$, an integer. The minimum in the odd class implies $2k\le m$. We have $m\ne0$, and $m=4$ is impossible since then $|de-t|^2\ge d^2+4-4d/\sqrt3\ge4$. For $m\ge6$ the second inequality gives $2k/\sqrt3>d+(m-4)/d$. In particular $k\ge3$ and for $m\ge8$ we have $k\ge4$. The case $k=3$ thus requires $m=6$, $b=\sqrt3$ and $t-\sqrt3 e$ is one of the vectors of square three in the odd class, perpendicular to $e$. These possibilities occur in opposite transverse pairs, at most 256 such pairs.

If $w=0$ then $|s+t-de|\ge\sqrt6-(d-2)\ge2$. With $w\ne0$, either $a\ge3$ or $k\ge4$ implies $a+b-d>2$. It remains to rule out $a=5/2$ and $b=\sqrt3$. The transverse parts then have lengths $\sqrt{15}/2$ and $\sqrt3$. For the last distance to be below two the cosine between these parts must be smaller than
$$
 -\frac{(5/2+\sqrt3-\sqrt6)^2+11/4}{\sqrt{45}}<-\frac{22}{25}.
$$
Choose the remaining rotation uniformly on the transverse fifteen-dimensional space. By sign symmetry of the list of 1024 transverse parts it suffices to test a single representative of each of the at most 256 pairs on the other side. The probability of any violating pair, for any of the indicated distances, is bounded above by
$$
   1024\cdot256\,
   \frac{\int_{22/25}^1(1-u^2)^6\,du}
        {\int_{-1}^1(1-u^2)^6\,du}<0.92.
$$
This is the union bound using the cosine distribution on $S^{14}$. Both strict comparisons are [small rational computations](cap.py), reproducible with `python3 -ISB cap.py`. Thus a single transverse rotation avoids all the paths. This proves the claim.

## Implication

For each phase the sum of all positive interpolation coefficients in a row is one plus the total negative mass in that row. The same holds for columns. One might distribute each negative entry against **all** the positive coefficients in that row and column in proportion to their size. The resulting total expenditure at any positive entry is easy to control, but one still needs to pair the distributions along paths. The example makes this impossible at length three even with no expenditure limit. The calculation does not rule out a matching, a longer correction or a contraction in squared norm.
