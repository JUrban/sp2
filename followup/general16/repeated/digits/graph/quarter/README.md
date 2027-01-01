# One additional shift and five translates

[Eighteen-page proof](single.pdf) · [LaTeX](single.tex) · [Development and earlier thresholds](plan.md) · [Replay](check.sh)

## For real packings

In dimension sixteen let all squared distances between distinct centers be four or belong to $[6,8],[10,12],[14,16],\ldots$. Let mass equal 256 times upper uniform number density. At mass at least 15.998, after an overall translation **every center** belongs to

$$M+\{0,av,-av,bv,-bv\}$$

for a single vector $v$, coprime odd positive integers $a,b$ with $ab\le657$, and a lattice $M$ with an absolutely bounded common denominator for its Gram matrix. At mass 16 or above, the sites on $M$ have mass greater than 15.904. The large denominator cutoff from the [finite exceptions theorem](../finite/README.md) is unchanged. The rational dimension spanned by the differences is at most seventeen.

The result includes isolated exceptional sites. The translates can have arbitrary subsets filled. In particular this is a cover by five translates, with no bound here on the number of sites in a period cell. A single rational grid is still an open case. The results are conditional on the distance bands, and unrestricted optimality remains open.

## Why this improves the earlier reduction

In the [two-shift theorem](../triple/README.md), three independent exterior points were impossible because they restricted each class of the main grid to an eighth of capacity. This paper rules out even two such phases. Fill all occupied classes of a sublattice chosen to preserve distance phases. At one quarter of capacity a packing of mass above 15.9 would give a periodic set of mass above 63.5 with one sine sign, allowing shorter distances.

* Theorem 2 gives a structure theorem at this new mass. Deleting mass at most $7/6$ in whole classes leaves even squared distances or a subset of half an even unimodular lattice. Section 10 gives a mass-68 example requiring loss two if only the even outcome is allowed.
* A choice of three successive non-even pairs with even distances between pairs would force a large index on their common neighborhood. This supplies an even subset of mass at least 32. Searching the layers of the characters induced by other sites enlarges the guaranteed mass first to 53 and then to 58. At the remaining small determinants one needs the binary pairing to separate the two odd directions in the determinant-36 case.
* Back in the packing the price is at most $0.25039\cdot7/6$, leaving mass above 15.6. The [even subset theorem](../../../anchor/README.md) or [half-grid test](../../../mixed/twice/finish/README.md) applies. Thus outside these cases some occupied class is more than one quarter full. Intersections of semicircles then bound all the surviving shift parameters.

## Checking

Run `bash check.sh` with Python 3, SymPy and NumPy to compare 87 logs, including earlier results. The three checks in this directory need only Python 3 with the standard library.

* [Generating calculation](layers.py) and [output](layers.log) use upper square roots and round masses down.
* [Separate audit](audit.py) and [output](audit.log) take the printed table as input and compare by squaring. All 1,568 comparisons include checks at the cutoff that cover the infinite tails.
* [Construction](example.py) and [output](example.log) check all 65,536 residues in the example on the product of two copies of $E_8$.

These programs do not check the analytic reductions. Proofs remain drafts for independent review.
