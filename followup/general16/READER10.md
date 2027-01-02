# On the tenth reader note · January 2

## Two numbers, two scopes

* **All packings.** Our [upper bound](tapered/README.md) is $0.022327639050894$, or $1.518044$ times Barnes–Wall to six decimal places. It is the strongest upper bound I located for unrestricted packings in dimension sixteen. This is a research draft. Independent review, especially of the weighted neighbor argument and its transfer to density, would be valuable.
* **On the reciprocal grid.** The [factor 1.029653](sparsegrid/marked/README.md) holds on the entire grid, even within distance $W<(2-\sqrt3)/2$ of it, in any placement. No restriction on the number of phases or the periods. This already beats $512/497$, the [limit of the additive tests at squared radius three](sparsegrid/marked/marked.pdf). The grid problem itself is open.

The closest external comparison found on January 2 is Alexey Kravatskiy's
[December 31 table](https://github.com/alexlegeartis/SpherePackings/blob/4381bb43ddf369515080a88ab8d54dd74f3d6a91/records/UPPER.md#16d), which lists $0.0224267588047227$ from the
[December 29 calculation](https://github.com/alexlegeartis/SpherePackings/blob/556d89dffee2a1f686795932f75504204311aa33/research/deep_poles_20261229/results.json). The same history includes an earlier bound from this branch. The current draft improves on $0.0224267588047227$ by $0.442\%$. Against $0.024995$ in [Cohn, de Laat and Salmon, Table 1.1](https://arxiv.org/abs/2206.15373), the change is $10.67\%$. These comparisons use ordinary ball density. A search can miss work and inclusion in a table gives no mathematical review.

## Which hierarchy?

* On the [256-label example](uniqueness/torus/README.md), the marked tests give 16, 16, 12, 12, 10 and 9 labels at orders two through seven. Nine is the genuine maximum. The corresponding lower bounds on the **methods**, relative to the Barnes–Wall density, exceed one through order six.
* The four-point test that also allows squares of arbitrary quadratic counts gives $(7+\sqrt{145})/2=9.520797\ldots$ labels. This still exceeds nine. It beats the threshold $65536/6561$ needed to obstruct Barnes–Wall. [A Euclidean calculation](uniqueness/torus/product/wave/README.md) gives this same maximum under two support assumptions. The [union of these supports and the target's](uniqueness/torus/mixture/swap/README.md) gives exactly the target with the stronger four-point test.
* Each fixed finite graph becomes exact at high enough order. Different graphs are allowed at different orders. Even at fixed order four, failure on Euclidean space could be witnessed by a different finite periodic graph. The [five-page argument](uniqueness/torus/mesh/README.md) shows that restricting, rounding and repeating turn **any strict excess** at fixed order into such a witness with arbitrarily small loss. This also applies to the stronger tests. For the marked tests this gives equality of the stationary optimum and the infimum in Definition 2.2 in the same units. Every fixed order admits arbitrarily precise two-sided estimates on finite graphs. The dimension-sixteen size bound for 1% accuracy is prohibitive.

## Numerical priority

Try a truncation of the fourth-order problem with unmarked quadratic squares. Calibrate on the target and the six-point obstruction. A restriction on the allowed supports and a restriction on the tests go in opposite directions. A single computed optimum with both restrictions need not bound the full optimum in either direction. A plateau at low degree alone would leave sharpness open.

The [kissing proxy](angular/four/circle/README.md) already has an all-degree four-point obstruction at 5000 directions. The [polynomial computations](angular/four/range/README.md) give 8270 through degree 16 in the specified formulation. Those tests concern one sphere. A meaningful new experiment should couple several neighborhoods, or allow genuine Euclidean motion, and include squares with the two pairs disjoint.

## What the experiment found

The [small numerical run](uniqueness/torus/axes/README.md) couples arbitrary disjoint contacts, retaining direction and displacement. It uses no global support hypothesis. With a fixed mean contact count and the highest degrees tried, its sampled gain over the matching two-point bound was under 0.00001 times Barnes–Wall. An exact analysis of what the known example hides was more informative.

The [degree-ten result](uniqueness/torus/axes/tenth/README.md) obstructs a **whole class of truncations in Euclidean space**. Even arbitrary dependence on the first endpoint and radial distance, angular dependence through degree nine in each pair count and the full six-site marked conditions together cannot be sharp. At ten, a harmonic with weights 1 and −220 on squared lengths 5 and 3 in the example's units gives exactly the previously missing positive square. This tells us which direction to include in a new search. It does not show that the full hierarchy is sharp.

The [second calibration](uniqueness/torus/axes/halfway/README.md) covers the joint numerical family itself, along with arbitrary extensions in radial dependence. The fixed ten-label example fails. Its rotation average passes the degree-two midpoint squares and the six-point marked tests. Exactness for this method is therefore ruled out even beyond the numerical range. The full four-point squares problem remains open.
