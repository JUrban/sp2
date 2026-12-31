# Opposite pairs and a binary plane

[Nine-page proof](pairs.pdf) · [TeX](pairs.tex) · [Development notes](plan.md) · [Earlier reduction](../README.md)

Consider two-separated sites in dimension sixteen. All squared distances are half-integral (integers allowed), and $\sin(\pi |x-y|^2/2)$ has one weak sign throughout. On the difference lattice $M$ use $q(x)=2|x|^2\bmod 2$ with polar form $4x\cdot y\bmod2$. Suppose the polar rank is two and $q$ is zero on its radical.

**Theorem 1.** The upper uniform packing density is strictly below $3199/3200$ times the Barnes–Wall density. There are no period assumptions. This treats both types of nonsingular binary plane. At polar rank two there is one more type where $q$ is nonzero on the radical. That case is still open in this draft.

## What changes in the proof

* Section 2 works without rationality. Along root steps where exterior sites rotate the quadratic phase by a quarter turn, the mass of those sites times the mass of opposite pairs is at most two. The lemma gives a weighted version for arbitrary rotations.
* The split plane partitions the sites into four classes with only two incompatible pairs. The phase estimate and two counts on halves of an even lattice force all three large classes onto a common half lattice. In particular every point of the smaller incompatible pair on the selected integer side was rejected by the selection of an even part.
* For an odd-neighbor character supported on one $E_8$ factor, count on that factor as well as on both. This excludes the character as soon as the even part has mass above $40/3$.
* Sections 7 and 8 count on the kernel of all the odd-neighbor characters together. The weighted roots of an even unimodular extension have a nonnegative binary Fourier transform. This bounds a signed count in a whole coset by the corresponding count in the kernel. A vacancy count on one half of the kernel then rules out even a single site from the other incompatible class in this regime.

## Checks

From this directory, using standard Python only, run

~~~sh
python -ISB pairs.py | diff -u pairs.log -
python -ISB cross.py | diff -u cross.log -
~~~

[First check](pairs.py) · [Output](pairs.log) · [Independent check](cross.py) · [Output](cross.log). The first uses exact rationals with endpoint comparisons by concavity. The second grows all price lists using integers, retaining fewer of the restrictions and hence 24 additional lists, checks the first pair of slice inequalities on 8500 intervals with outward rounding, and enumerates possible root systems of both projections. Neither checks the geometric implications in the paper. These are mathematical research drafts for review.

The [plan](plan.md) records the search at the sharp target sixteen. For the strict gap the proof enlarges the outside allowance from $0.02$ to $0.025$, including $0.005$ as density loss. Both scripts check this stronger version.
