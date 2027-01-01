# One rational lattice for the entire packing

**[Proof draft](onegrid.pdf) · [LaTeX](onegrid.tex) · [Earlier one-shift theorem](../quarter/README.md) · [Circle input](../../../anchor/phase/circle/README.md)**

Let $P$ be any packing in $\mathbb R^{16}$ with all distinct squared distances in

$$\{4\}\cup[6,8]\cup[10,12]\cup[14,16]\cup\cdots.$$

If 256 times its upper uniform number density is at least 15.998, it lies in a single translate of a rational lattice. This covers **all** sites, even a lone exception to a high-density part. The Gram denominator is absolutely bounded. Up to rigid motions this leaves a computably bounded finite list of ambient lattices, with unrestricted subsets subject to the separation and band conditions.

The threshold is 99.9875% of Barnes–Wall density. The bound on the denominator is enormous. This proves neither optimality under the complementary bands nor general optimality. A proof for rational periodic packings **without** the band condition would already settle the whole problem by approximation. Here the exact band condition drives the argument.

## Proof outline

* In a hypothetical residual shift from [the earlier construction](../quarter/single.pdf), mass above 15.982 lies on the main grid. One exterior point caps every period class there at 0.50001 occupancy. Scale the actual class weights to total 31.96. An even part of weight 28.96 would give actual even mass at least 14.48 and contradict the [large order test](../../../anchor/phase/circle/circle.pdf).
* An anchor and disjoint orthogonal pairs allow copies by even multiples of one displacement per pair. This decreases the effective norms on the common even neighbors. Nine degree comparisons and the residue-only part of the [integer bound](../../../odd/integer/integer.pdf) yield even weight 10.25.
* Bound weight on every even lattice by descending determinant. Inside the dual remove nonorthogonal singular classes at a cost set by a minimum sine degree. Outside the dual, group by character and combine Parseval with rank-one rectangles for disjoint phase arcs. Nine rounds increase the even weight to at least 27.96.
* A count on coordinate blocks limits the weight at determinants four and sixteen to 25.6. In the remaining even unimodular lattice only binary characters of small defect can exceed a particular budget. Their affine rank and their prefix sums of weighted squared defects together give a contradiction.

## Reproduction

Run `bash check.sh` here, with Python 3.9 or later and the dependencies of [the preceding checks](../quarter/check.sh). The new calculations and the circle comparison use only the standard library. The four local outputs are

* [seed.log](seed.log) from [seed.py](seed.py) for the nine degree choices,
* [descent.log](descent.log) from [descent.py](descent.py) for the descending determinant bounds,
* [audit.log](audit.log) from [audit.py](audit.py), which takes the proposed numbers as input and verifies all 12,168 claims independently of how those numbers were found, then checks the root lists,
* [finish.log](finish.log) from [finish.py](finish.py) for the last four intervals and the optional stronger coordinate result.

The checks concern the numerical inequalities. The structural proof and its inputs are research drafts awaiting human review. See also [the working plan](plan.md) for discarded intermediate ideas and [experiments](experiments/) for the numerical search. The paper supersedes the earlier estimates there.
