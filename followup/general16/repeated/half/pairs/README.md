# Opposite pairs and a binary plane

[Ten-page proof](pairs.pdf) · [TeX](pairs.tex) · [Development notes](plan.md) · [Earlier reduction](../README.md)

Consider two-separated sites in dimension sixteen. All squared distances are half-integral (integers allowed), and $\sin(\pi |x-y|^2/2)$ has one weak sign throughout. On the difference lattice $M$ use $q(x)=2|x|^2\bmod 2$ with polar form $4x\cdot y\bmod2$.

**Theorem 1.** At polar rank two the upper uniform packing density is strictly below $3199/3200$ times the Barnes–Wall density. There are no period assumptions. This includes a nonzero quadratic form on the radical.

Here is the test in every positive rank. Group sites by the list of all sites to which their squared distance is nonintegral. If there are no three sites with three distinct lists and their three mutual squared distances integral, the same strict gap holds. In particular it applies when the quotient form is nonsingular and nonsplit in rank four. In Section 3 it even suffices for the first selection to accept at most two classes with some tie breaking.

## What changes in the proof

* Section 2 works without rationality. Along root steps where exterior sites rotate the quadratic phase by a quarter turn, the mass of those sites times the mass of opposite pairs is at most two. The lemma gives a weighted version for arbitrary rotations.
* The mass of a class times the **total** mass incompatible with it is at most a quarter on the two grids. Group all the exterior classes having the same incompatible side on a large integer subset, then choose the intermediate lattice so they give the same character for the phase test. Two vacancy counts force the important classes into a common half lattice.
* For an odd-neighbor character supported on one $E_8$ factor, count on that factor as well as on both. This excludes the character as soon as the even part has mass above $40/3$. A related count on one $D_4$ component is used in the last step.
* Sections 7 and 8 count on the kernel of all the odd-neighbor characters together. The weighted roots of an even unimodular extension have a nonnegative binary Fourier transform. This bounds a signed count in a whole coset by the corresponding count in the kernel. A vacancy count on one half of the kernel then rules out even a single site from the other incompatible side in this regime.

## Checks

From this directory, using standard Python only, run

~~~sh
python -ISB pairs.py | diff -u pairs.log -
python -ISB cross.py | diff -u cross.log -
~~~

[First check](pairs.py) · [Output](pairs.log) · [Independent check](cross.py) · [Output](cross.log). The first uses exact rationals with endpoint comparisons by concavity. The second grows all price lists using integers, retaining fewer of the restrictions and hence 24 additional lists, checks the first pair of slice inequalities on 8500 intervals with outward rounding, and enumerates possible root systems of both projections. Neither checks the geometric implications in the paper. These are mathematical research drafts for review.

The [plan](plan.md) records the first, split-plane argument at the sharp target sixteen. For the strict gap the proof enlarges the outside allowance from $0.02$ to $0.025$, including $0.005$ as density loss. Both scripts check the stronger version with no lower bound for the mass of the second accepted class.
